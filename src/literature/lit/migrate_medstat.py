"""Fold the medstat-reference evidence into the clinical library (SPEC3.md).

freeze: copy reference.sqlite and harvest.sqlite with SQLite's online backup API into a snapshot directory that
already holds the four JSON inputs taken from the medstat-reference git repo (repo/seed/catalog.json,
repo/journals.json, repo/discovery_profiles.json, repo/method_map.json), then write manifest.json (path,
sha256, repo commit).

migrate: reads only that snapshot.  Module hooks for every method_map module; papers for the reviewed
supplements, the seed catalog and the screened harvest candidates (Europe PMC open access through
lit.epmc / lit.store); one "did" atom per concordant supplement setting; one watch per discovery profile.
Idempotent and resumable; one runs row (job "migrate_medstat"); report.json in the snapshot."""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import sqlite3
from collections import Counter
from contextlib import closing
from pathlib import Path

from . import config as settings
from . import db, epmc, ids, store
from .gate import WatchFilters

ORIGIN = "migrated:medstat-reference"
JOB = "migrate_medstat"
GROUP = "medstat"   # watch_id prefix, journal whitelist name and watch group in config/clinical.json
REPO_FILES = ("seed/catalog.json", "journals.json", "discovery_profiles.json", "method_map.json")
DATABASES = ("reference.sqlite", "harvest.sqlite")
CANDIDATE_STATES = ("screened", "candidate_review_required")
SOURCE_PREFIX = "migrated:reviewed_supplement:"


def _sha256(path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _write_json(path, value):
    Path(path).write_bytes((json.dumps(value, ensure_ascii=False, indent=1, sort_keys=True) + "\n").encode("utf-8"))


def freeze(data_dir, snapshot, *, repo: str, commit: str) -> dict:
    """Back up the two old databases into snapshot/ and write snapshot/manifest.json (once)."""
    data_dir, snapshot = Path(data_dir).expanduser(), Path(snapshot).expanduser()
    manifest_path = snapshot / "manifest.json"
    if manifest_path.exists():
        raise FileExistsError(f"{manifest_path} exists: a snapshot is frozen once")
    missing = [name for name in REPO_FILES if not (snapshot / "repo" / name).is_file()]
    if missing:
        raise FileNotFoundError(f"copy these repo files into {snapshot / 'repo'} first: {missing}")
    files = []
    for name in DATABASES:
        source, target = data_dir / name, snapshot / name
        with closing(sqlite3.connect(db._ro_uri(source), uri=True)) as src, closing(sqlite3.connect(target)) as dst:
            src.backup(dst)
        files.append({"path": name, "source": str(source), "sha256": _sha256(target)})
    for name in REPO_FILES:
        files.append({"path": f"repo/{name}", "source": f"{repo} @ {commit}: {name}",
                      "sha256": _sha256(snapshot / "repo" / name)})
    manifest = {"created_at": db.now_iso(), "repo": {"path": repo, "commit": commit}, "files": files}
    _write_json(manifest_path, manifest)
    return manifest


def _read_snapshot(snapshot):
    manifest = json.loads((snapshot / "manifest.json").read_bytes())
    changed = [entry["path"] for entry in manifest["files"] if _sha256(snapshot / entry["path"]) != entry["sha256"]]
    if changed:
        raise ValueError(f"snapshot files differ from manifest.json: {changed}")
    repo = {name: json.loads((snapshot / "repo" / name).read_bytes()) for name in REPO_FILES}
    with closing(sqlite3.connect(db._ro_uri(snapshot / "reference.sqlite"), uri=True)) as ref:
        supplements = ref.execute(
            "SELECT supplement_id, candidate_json, review_v21_json FROM reviewed_supplement"
            " WHERE status='active' ORDER BY supplement_id").fetchall()
    with closing(sqlite3.connect(db._ro_uri(snapshot / "harvest.sqlite"), uri=True)) as harvest:
        candidates = harvest.execute(
            f"SELECT candidate_id, record_json FROM candidates WHERE status IN ({','.join('?' * len(CANDIDATE_STATES))})"
            " ORDER BY candidate_id", CANDIDATE_STATES).fetchall()
    return manifest, repo, supplements, candidates


def _paper_ref(entry_id, fields):
    wanted = {"doi": ids.normalize_doi(fields.get("doi")), "pmid": ids.normalize_pmid(fields.get("pmid")),
              "pmcid": ids.normalize_pmcid(fields.get("pmcid"))}
    return {"id": entry_id, "ids": wanted, "title": fields.get("title"), "journal": fields.get("journal"),
            "year": fields.get("year")}


class _CountingClient:
    """The library's Europe PMC client, counting the calls this import makes."""

    def __init__(self, client):
        self.client = client
        self.calls = Counter()

    def __getattr__(self, name):
        method = getattr(self.client, name)

        def call(*args, **kwargs):
            self.calls[name] += 1
            return method(*args, **kwargs)

        return call


class _Papers:
    def __init__(self, con, root, client):
        self.con = con
        self.root = root
        self.client = client
        self.at_start = {row[0] for row in con.execute("SELECT paper_key FROM papers")}
        self.skipped = {}   # identifier -> reason, so a paper listed twice is judged once
        self.unique = {}    # paper_key or identifier -> outcome of its first listing

    def _skip_key(self, ref):
        return next((f"{kind}:{value}" for kind, value in ref["ids"].items() if value), None)

    def _record(self, unique_key, outcome):
        self.unique.setdefault(unique_key, outcome)
        return outcome

    def _present(self, key):
        if key in self.at_start:
            origin = self.con.execute("SELECT origin FROM papers WHERE paper_key=?", (key,)).fetchone()[0]
            return self._record(key, "present:this_import" if origin == ORIGIN else "present:earlier")
        return self._record(key, "listed_earlier_in_this_run")

    def _metadata_row(self, ref, rec):
        meta = epmc.record_meta(rec) if rec else {}
        license_text = epmc.record_license(rec)[0] if rec else None
        rid = {**ref["ids"], **{key: value for key, value in (epmc.record_ids(rec) if rec else {}).items() if value}}
        with self.con:
            key, _ = db.upsert_paper(self.con, origin=ORIGIN, **rid, title=meta.get("title") or ref["title"],
                                     journal=meta.get("journal") or ref["journal"],
                                     year=meta.get("year") or ref["year"], pub_date=meta.get("pub_date"),
                                     license_url=license_text)
        return key

    def _detail(self, rec):
        source_ids = list(store._source_ids(epmc.record_ids(rec)))
        row = self.con.execute(
            f"SELECT outcome, detail FROM crawl_seen WHERE source_id IN ({','.join('?' * len(source_ids))})"
            " ORDER BY at DESC LIMIT 1", source_ids).fetchone() if source_ids else None
        return f"{row[0]}:{row[1]}" if row and row[1] else (row[0] if row else "unknown")

    def run(self, refs, *, need_row):
        """Outcome per ref: present:*, listed_earlier_in_this_run, stored, metadata_only or skipped:<reason>.
        need_row: a paper row is made even without storable full text (supplement papers)."""
        outcomes, pending = {}, []
        for ref in refs:
            skip_key = self._skip_key(ref)
            if skip_key is None:
                outcomes[ref["id"]] = self._record(f"no_identifier:{ref['id']}", "skipped:no_identifier")
            elif skip_key in self.skipped and not need_row:
                outcomes[ref["id"]] = self.skipped[skip_key]
            elif (key := db.find_paper(self.con, **ref["ids"])) is not None:
                outcomes[ref["id"]] = self._present(key)
            else:
                pending.append(ref)

        records = {}
        pmids = list(dict.fromkeys(ref["ids"]["pmid"] for ref in pending if ref["ids"]["pmid"]))
        for start in range(0, len(pmids), 50):
            try:
                batch = self.client.lookup_many_med(pmids[start:start + 50]) or []
            except epmc.EpmcError:
                batch = []   # each paper of the batch is looked up on its own below
            for rec in batch:
                if pmid := ids.normalize_pmid(rec.get("pmid")):
                    records[pmid] = rec
        for ref in pending:
            if (earlier := self.skipped.get(self._skip_key(ref))) is not None and not need_row:
                outcomes[ref["id"]] = earlier
                continue
            rec = records.get(ref["ids"]["pmid"])
            if rec is None:
                identifier = ref["ids"]["pmcid"] or ref["ids"]["doi"] or ref["ids"]["pmid"]
                try:
                    rec = self.client.lookup(identifier)
                except epmc.EpmcError:
                    if need_row:   # a supplement paper must not lose its text to a network error: stop, rerun later
                        raise
                    outcomes[ref["id"]] = self._one(ref, None, need_row=need_row, reason="lookup_error")
                    continue
            outcomes[ref["id"]] = self._one(ref, rec, need_row=need_row)
        return outcomes

    def _one(self, ref, rec, *, need_row, reason="not_found"):
        skip_key = self._skip_key(ref)
        if rec is None:
            if need_row:
                return self._record(self._metadata_row(ref, None), "metadata_only")
            self.skipped[skip_key] = f"skipped:{reason}"
            return self._record(skip_key, f"skipped:{reason}")
        if (key := db.find_paper(self.con, **epmc.record_ids(rec))) is not None:
            return self._present(key)
        out = store.store_record(self.con, rec, library="clinical", root=self.root, client=self.client,
                                 origin=ORIGIN, check_seen=False, require_storable=not need_row)
        if out["outcome"] == "stored":
            return self._record(out["paper_key"], "stored" if out["text_stored"] else "metadata_only")
        if out["outcome"] == "duplicate":
            return self._present(out["paper_key"])
        if need_row:
            return self._record(self._metadata_row(ref, rec), "metadata_only")
        reason = f"skipped:{self._detail(rec)}"
        self.skipped[skip_key] = reason
        return self._record(skip_key, reason)


def _norm_heading(text):
    return " ".join(str(text or "").casefold().split())


def _locate(sections, section_path, quote):
    preferred = [section for section in sections if _norm_heading(section["heading"]) == _norm_heading(section_path)]
    for section in [*preferred, *(section for section in sections if section not in preferred)]:
        span = ids.find_quote(section["text"], quote)
        if span is not None:
            return section, *span
    return None


def _import_settings(con, supplements, paper_keys, counts):
    """One did atom per concordant setting of each active supplement.  counts: verified / legacy / skipped:*.
    The parameter name stays in the atom (relation, statement) as the source wrote it: no parameter hook,
    no vocabulary (SPEC3 section 8)."""
    for supplement_id, _, review_json in supplements:
        review = json.loads(review_json) if review_json else {}
        paper_key = paper_keys.get(supplement_id)
        sections = [dict(row) for row in con.execute(
            "SELECT section_id, heading, text FROM sections WHERE paper_key=? AND text IS NOT NULL ORDER BY ord",
            (paper_key,))] if paper_key else []
        strata = review.get("derived_strata") or {}
        with con:
            for index, setting in enumerate(review.get("settings") or []):
                module, parameter = str(setting.get("module") or "").strip(), setting.get("parameter")
                named = ids.slug(module) and ids.slug(str(parameter or ""))
                if paper_key is None or not named:
                    counts["skipped:no_paper" if paper_key is None else "skipped:incomplete_setting"] += 1
                    continue
                value, quote = setting.get("value"), setting.get("quote") or None
                source = f"{SOURCE_PREFIX}{supplement_id}#{index}"
                context = dict(strata)
                if setting.get("author_rationale_quote"):
                    context["author_rationale"] = setting["author_rationale_quote"]
                location = _locate(sections, setting.get("section_path"), quote) if quote else None
                fields = dict(paper_key=paper_key, kind="did", statement=f"{module}: {parameter} = {value}",
                              source=source, subject=module, relation=parameter, value=value,
                              context=context or None)
                if location is not None:
                    section, start, end = location
                    end = min(end, start + db.quote_limit(con, paper_key))
                    atom_id, created = db.insert_atom(
                        con, **fields, status="verified", quote=section["text"][start:end],
                        section_id=section["section_id"], quote_start=start, quote_end=end,
                        section_path=section["heading"])
                else:
                    atom_id, created = db.insert_atom(con, **fields, status="legacy", quote=quote,
                                                      section_path=setting.get("section_path"))
                if not created:
                    earlier = con.execute("SELECT source FROM atoms WHERE atom_id=?", (atom_id,)).fetchone()[0]
                    counts["skipped:present" if earlier == source else "skipped:duplicate"] += 1
                    continue
                counts["verified" if location is not None else "legacy"] += 1
                db.link_hook(con, atom_id, "module", module, role="subject")


def _sync_watches(con, profiles, config, now):
    group = config["watch_groups"][GROUP]
    result = {"created": 0, "updated": 0, "present": 0, "enabled": [], "disabled": []}
    with con:
        for profile in profiles["profiles"]:
            module = profile["module"]
            spec = {"query": profile["epmc_query"], "manual": True, "filter": "meta" if profile.get("meta") else "common",
                    "require_regex": profile["signal_regex"], "exclude_regex": profile.get("exclude_regex"),
                    "journals": GROUP}
            if profile.get("signal_require_regex"):
                spec["require_also_regex"] = profile["signal_require_regex"]
            status = profile.get("profile_status", "ok")
            reason = None if status == "ok" else f"profile_status:{status}"
            try:
                WatchFilters(spec, config)
            except (re.error, KeyError) as exc:
                reason = f"invalid_spec:{type(exc).__name__}"
            enabled = int(reason is None)
            row = (f"{GROUP}:{module}", json.dumps(spec, ensure_ascii=False, sort_keys=True), group["daily_cap"], enabled)
            existing = con.execute("SELECT spec_json, daily_cap, enabled FROM watch WHERE watch_id=?", (row[0],)).fetchone()
            if existing is None:
                con.execute("INSERT INTO watch(watch_id, kind, spec_json, daily_cap, enabled, created_at)"
                            " VALUES (?, 'query', ?, ?, ?, ?)", (*row, now))
                result["created"] += 1
            elif tuple(existing) != row[1:]:
                con.execute("UPDATE watch SET spec_json=?, daily_cap=?, enabled=? WHERE watch_id=?", (*row[1:], row[0]))
                result["updated"] += 1
            else:
                result["present"] += 1
            if enabled:
                result["enabled"].append(module)
            else:
                result["disabled"].append({"module": module, "reason": reason})
    return result


def _grouped(counter):
    """{"stored": n, ..., "skipped": {reason: n}, "present": {"earlier": n, ...}} from 'kind:detail' outcome counts."""
    out = {}
    for outcome, n in sorted(counter.items()):
        kind, _, detail = outcome.partition(":")
        if detail:
            out.setdefault(kind, {})[detail] = n
        else:
            out[kind] = n
    return out


def _library_summary(con, modules):
    per_module = {}
    for module in modules:
        key = db.hook_key("module", module)
        per_module[module] = {
            "imported_atoms": con.execute(
                "SELECT count(*) FROM atoms a JOIN atom_hooks ah ON ah.atom_id=a.atom_id"
                " WHERE ah.hook_key=? AND a.source LIKE ?", (key, SOURCE_PREFIX + "%")).fetchone()[0],
            "all_atoms": con.execute("SELECT count(*) FROM atom_hooks WHERE hook_key=?", (key,)).fetchone()[0],
            "papers": con.execute("SELECT count(DISTINCT a.paper_key) FROM atoms a JOIN atom_hooks ah"
                                  " ON ah.atom_id=a.atom_id WHERE ah.hook_key=?", (key,)).fetchone()[0],
        }
    return per_module


def migrate(root, snapshot, *, client=None, config=None, now=None) -> dict:
    root, snapshot = Path(root).expanduser(), Path(snapshot).expanduser()
    manifest, repo, supplements, candidates = _read_snapshot(snapshot)
    config = config or settings.load(root, "clinical")
    now = now or db.now_iso()
    client = _CountingClient(client or epmc.EpmcClient())
    modules = [entry["module"] for entry in repo["method_map.json"]["modules"]]
    report = {"snapshot": str(snapshot), "repo_commit": manifest["repo"]["commit"], "started_at": db.now_iso()}

    with closing(db.open_library(root / "libs" / "clinical.sqlite", "clinical")) as con:
        run = db.start_run(con, JOB, note=str(snapshot))
        try:
            hooks_before = con.execute("SELECT count(*) FROM hooks").fetchone()[0]
            with con:
                created = 0
                for module in modules:
                    key = db.hook_key("module", module)
                    created += con.execute("SELECT 1 FROM hooks WHERE hook_key=?", (key,)).fetchone() is None
                    db.ensure_hook(con, key, module)
            report["module_hooks"] = {"modules": len(modules), "created": created}

            papers = _Papers(con, root, client)
            supplement_refs = [_paper_ref(row[0], json.loads(row[1])) for row in supplements]
            catalog_refs = [_paper_ref(entry.get("paper_id"), entry) for entry in repo["seed/catalog.json"]["papers"]]
            candidate_refs = [_paper_ref(row[0], json.loads(row[1])) for row in candidates]
            by_list = {}
            for name, refs, need_row in (("supplements", supplement_refs, True), ("catalog", catalog_refs, False),
                                         ("candidates", candidate_refs, False)):
                outcomes = papers.run(refs, need_row=need_row)
                by_list[name] = {"entries": len(refs), **_grouped(Counter(outcomes.values()))}
            paper_keys = {ref["id"]: db.find_paper(con, **ref["ids"]) for ref in supplement_refs}
            report["papers"] = {"by_list": by_list, "unique": _grouped(Counter(papers.unique.values())),
                                "unique_total": len(papers.unique)}

            setting_counts = Counter()
            _import_settings(con, supplements, paper_keys, setting_counts)
            total = sum(len((json.loads(row[2]) if row[2] else {}).get("settings") or []) for row in supplements)
            imported = setting_counts["verified"] + setting_counts["legacy"]
            skipped = {key.partition(":")[2]: n for key, n in sorted(setting_counts.items()) if key.startswith("skipped:")}
            report["settings"] = {"total": total, "imported": {"verified": setting_counts["verified"],
                                                               "legacy": setting_counts["legacy"]},
                                  "skipped": skipped, "reconciles": total == imported + sum(skipped.values())}

            report["watches"] = _sync_watches(con, repo["discovery_profiles.json"], config, now)
            whitelist = {issn.upper() for journal in repo["journals.json"]["journals"] for issn in journal["issn"]}
            configured = {issn.upper() for journal in config["journals"][GROUP] for issn in journal["issns"]}
            report["config_journals_match_snapshot"] = whitelist == configured
            report["hooks_created"] = con.execute("SELECT count(*) FROM hooks").fetchone()[0] - hooks_before
            report["atoms_per_module"] = _library_summary(con, modules)
            report["epmc_calls"] = dict(client.calls)
        except Exception as exc:
            con.rollback()
            db.finish_run(con, run, "failed", {"epmc_calls": dict(client.calls)}, note=str(exc)[:500])
            raise
        report["finished_at"] = db.now_iso()
        report["run_id"] = run
        db.finish_run(con, run, "ok", {
            "papers": report["papers"]["unique"], "settings": report["settings"],
            "hooks_created": report["hooks_created"],
            "watches": {key: value for key, value in report["watches"].items() if key in ("created", "updated", "present")},
            "epmc_calls": report["epmc_calls"]})
    path = snapshot / "report.json"
    if path.exists():
        path = snapshot / f"report.run{run}.json"
    _write_json(path, report)
    report["report_path"] = str(path)
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    frozen = commands.add_parser("freeze")
    frozen.add_argument("--data", type=Path, required=True, help="the old service's data directory")
    frozen.add_argument("--snapshot", type=Path, required=True)
    frozen.add_argument("--repo", required=True, help="where the repo files came from")
    frozen.add_argument("--commit", required=True, help="the repo commit they were taken at")
    imported = commands.add_parser("migrate")
    imported.add_argument("--root", type=Path, required=True)
    imported.add_argument("--snapshot", type=Path, required=True)
    args = parser.parse_args(argv)
    if args.command == "freeze":
        result = freeze(args.data, args.snapshot, repo=args.repo, commit=args.commit)
    else:
        result = migrate(args.root, args.snapshot)
    print(json.dumps(result, ensure_ascii=False))


if __name__ == "__main__":
    main()
