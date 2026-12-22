"""Run the library watches and store new Europe PMC records."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import time
from contextlib import closing
from datetime import date, datetime, timedelta, timezone
from pathlib import Path

from . import config as settings
from . import db, embed, epmc, ids, migrate_clinical, store
from .gate import Gate, GateUnavailable, WatchFilters


def watch_query(spec: dict, config: dict, today: date) -> str:
    """The Europe PMC query of a query watch: its "query", AND the filter config["filters"][spec["filter"]]
    ({today} = the crawl's day), AND an ISSN clause of the whitelist config["journals"][spec["journals"]].
    A spec naming neither is its query unchanged."""
    parts = [spec["query"]]
    if spec.get("filter"):
        parts.append(config["filters"][spec["filter"]].replace("{today}", today.isoformat()))
    if spec.get("journals"):
        parts.append(" OR ".join(f'ISSN:"{issn}"' for journal in config["journals"][spec["journals"]]
                                 for issn in journal["issns"]))
    return parts[0] if len(parts) == 1 else " AND ".join(f"({part})" for part in parts)


def _sync_watches(con, kind, wanted, now, *, derived_only=False):
    existing = {row["watch_id"]: row["expires_at"] for row in con.execute("SELECT watch_id, expires_at FROM watch")}
    with con:
        con.executemany(
            "INSERT INTO watch(watch_id, kind, spec_json, daily_cap, enabled, created_at, expires_at)"
            " VALUES (?,?,?,?,1,?,?) ON CONFLICT(watch_id) DO UPDATE SET"
            " spec_json=excluded.spec_json, daily_cap=excluded.daily_cap, enabled=1, expires_at=excluded.expires_at",
            ((watch_id, kind, json.dumps(spec, ensure_ascii=False), cap, now,
              existing.get(watch_id) if derived_only else expires)
             for watch_id, (spec, cap, expires) in wanted.items()),
        )
        if derived_only:
            rows = con.execute("SELECT watch_id FROM watch WHERE enabled=1 AND json_type(spec_json, '$.derived')='true'")
        else:
            rows = con.execute("SELECT watch_id FROM watch WHERE enabled=1 AND kind=?", (kind,))
        dropped = [(watch_id,) for (watch_id,) in rows if watch_id not in wanted]
        con.executemany("UPDATE watch SET enabled=0 WHERE watch_id=?", dropped)
    return {"enabled": len(wanted), "added": len(wanted.keys() - existing.keys()), "disabled": len(dropped)}


def sync_tool_watches(con, config, *, now=None) -> dict:
    now = now or db.now_iso()
    options = config["tool_watches"]
    total = con.execute("SELECT count(*) FROM papers").fetchone()[0]
    rows = con.execute(
        "SELECT ah.hook_key, h.label, count(DISTINCT a.paper_key) AS n"
        " FROM atom_hooks ah JOIN atoms a ON a.atom_id=ah.atom_id JOIN hooks h ON h.hook_key=ah.hook_key"
        " WHERE ah.hook_key LIKE 'tool:%' GROUP BY ah.hook_key ORDER BY n DESC, ah.hook_key"
    )
    selected = [(key, label, n) for key, label, n in rows
                if options["min_papers"] <= n <= options["max_share"] * total
                and len(re.findall(r"[A-Za-z0-9]", label)) >= 3]
    wanted = {}
    for key, label, n in selected[:options["top"]]:
        clean_label = label.replace('"', "").replace("\\", "")
        spec = {"query": f'{options["field"]}:"{clean_label}"', "hook_key": key, "derived": True, "n_papers": n}
        wanted[key] = (spec, math.ceil(config["daily_cap"] / options["top"]), None)
    return _sync_watches(con, "query", wanted, now, derived_only=True)


def ensure_citation_watch(con, config, *, now=None):
    with con:
        con.execute(
            "INSERT INTO watch(watch_id, kind, spec_json, daily_cap, enabled, created_at) VALUES (?,?,?,?,1,?)"
            " ON CONFLICT(watch_id) DO UPDATE SET daily_cap=excluded.daily_cap",
            ("citations", "citations", json.dumps({"seed": "library"}), config["daily_cap"], now or db.now_iso()),
        )


def _query_entries(query_log, library, earliest, now):
    try:
        handle = Path(query_log).open(encoding="utf-8", errors="replace")
    except FileNotFoundError:
        return
    with handle:
        for line in handle:
            try:
                entry = json.loads(line)
                if (not isinstance(entry, dict) or entry.get("tool") != "reference_search"
                        or "library" not in entry or entry["library"] not in (library, None, "all")
                        or type(entry.get("n_match")) is not int or not isinstance(entry.get("query"), str)):
                    continue
                normalized = " ".join(entry["query"].lower().split())
                ts = datetime.fromisoformat(entry["ts"])
                if normalized and earliest <= ts <= now:
                    yield normalized, ts, entry
            except (KeyError, TypeError, ValueError):
                continue


def sync_auto_watches(con, library, config, *, query_log, now=None) -> dict:
    now = now or db.now_iso()
    instant = datetime.fromisoformat(now)
    options = config["auto_watches"]
    earliest = instant - timedelta(days=options["log_days"])
    groups = {}
    for query, ts, entry in _query_entries(query_log, library, earliest, instant):
        if query in groups:
            latest_ts, latest, asks = groups[query]
            if ts <= latest_ts:
                ts, entry = latest_ts, latest
            groups[query] = (ts, entry, asks + 1)
        else:
            groups[query] = (ts, entry, 1)

    candidates = []
    for query, (ts, latest, asks) in groups.items():
        words = ids.content_words(query)
        if latest["n_match"] < options["min_papers"] and words:
            candidates.append((query, ts, latest["query"], asks, words))
    candidates.sort(key=lambda item: item[0])
    candidates.sort(key=lambda item: item[1], reverse=True)

    wanted = {}
    for query, ts, asked, asks, words in candidates[:options["max_enabled"]]:
        watch_id = "auto:" + hashlib.sha1(query.encode("utf-8")).hexdigest()[:12]
        expires = (ts + timedelta(days=options["ttl_days"])).astimezone(timezone.utc)
        spec = {"query": " AND ".join(f'"{word}"' for word in words), "asked": asked, "asks": asks}
        wanted[watch_id] = (spec, options["daily_cap"], expires.isoformat().replace("+00:00", "Z"))
    return _sync_watches(con, "auto", wanted, now)


class _Deadline(Exception):
    pass


class _Crawl:
    def __init__(self, con, db_path, root, library, config, client, gate_factory, today, clock, counts):
        self.con = con
        self.db_path = db_path
        self.root = root
        self.library = library
        self.config = config
        self.client = client
        self.gate_factory = gate_factory
        self.today = today
        self.clock = clock
        self.deadline = clock() + config["max_minutes"] * 60
        self.counts = counts
        self.gate = None
        self.filters = None   # the WatchFilters of the watch being run; such a watch skips the vector gate
        self.resolves = 0

    def check(self, title):
        if self.gate is None:
            self.gate = self.gate_factory(self.con, self.db_path)
        return self.gate.check(title)

    def _check_deadline(self):
        if self.clock() >= self.deadline:
            raise _Deadline

    def _request(self, method, *args, **kwargs):
        self._check_deadline()
        self.counts["requests"] += 1
        return method(*args, **kwargs)

    def _judge(self, rec, watch_id, tally):
        result = store.store_record(self.con, rec, library=self.library, root=self.root, client=self.client,
                                    origin=f"watch:{watch_id}", watch_id=watch_id,
                                    gate=None if self.filters else self, filters=self.filters)
        outcome = result["outcome"]
        self.counts[outcome] += 1
        self.counts["fetched"] += result["fetched"]
        tally["judged"] += 1
        tally["stored"] += outcome == "stored"
        self._check_deadline()

    def _pages(self, query, marks, key, watch_id, tally, cap):
        while marks.get(key) != "done":
            page = self._request(self.client.search_page, query, cursor=marks.get(key, "*"),
                                 page_size=self.config["page_size"])
            if not page or not page["results"]:
                marks[key] = "done"
                break
            for rec in page["results"]:
                self._judge(rec, watch_id, tally)
                if tally["stored"] >= cap:
                    return
            marks[key] = page["next_cursor"] or "done"

    def query(self, query, state, watch_id, tally, cap):
        window = [(self.today - timedelta(days=offset)).isoformat()
                  for offset in range(1, self.config["lookback_days"] + 1)]
        days = {day: mark for day, mark in state.get("days", {}).items() if day in window}
        state["days"] = days
        for day in window:
            self._pages(f"({query}) AND OPEN_ACCESS:Y AND FIRST_IDATE:[{day} TO {day}]",
                        days, day, watch_id, tally, cap)
            if tally["stored"] >= cap:
                break

    def auto(self, query, state, watch_id, tally, cap):
        self._pages(f"({query}) AND OPEN_ACCESS:Y", state, "mark", watch_id, tally, cap)

    def _resolve(self, seed):
        self.resolves += 1
        record = self._request(self.client.lookup, seed["doi"])
        if record:
            rid = epmc.record_ids(record)
            rid["doi"] = rid["doi"] or seed["doi"]
            meta = epmc.record_meta(record)
            with self.con:
                db.upsert_paper(self.con, origin=seed["origin"], **rid, title=meta["title"],
                                journal=meta["journal"], year=meta["year"], pub_date=meta["pub_date"])
            return self.con.execute("SELECT pmid, pmcid FROM papers WHERE paper_key=?",
                                    (seed["paper_key"],)).fetchone()
        return None, None

    def _citing_pmids(self, response, since_year):
        pmids = {}
        for cite in response["citations"]:
            if cite.get("source") != "MED" or not (pmid := ids.normalize_pmid(cite.get("id"))):
                continue
            try:
                year = int(cite.get("pubYear") or 0)
            except (TypeError, ValueError):
                continue
            if year >= since_year and not store.seen(self.con, {"pmid": pmid}) and not db.find_paper(self.con, pmid=pmid):
                pmids[pmid] = None
        return list(pmids)

    def citations(self, state, watch_id, tally, cap):
        options = self.config["citation_watch"]
        checked = state.setdefault("seeds", {})
        seeds = list(self.con.execute("SELECT paper_key, pmid, pmcid, doi, origin FROM papers"))
        seeds.sort(key=lambda seed: (checked.get(seed["paper_key"], ""), seed["paper_key"]))
        today = self.today.isoformat()
        recheck = (self.today - timedelta(days=options["recheck_days"])).isoformat()
        for seed in seeds:
            key, pmid, pmcid, doi, _ = seed
            if checked.get(key, "") > recheck:
                continue
            if not (pmid or pmcid) and doi:
                if self.resolves >= options["max_resolves"]:
                    continue
                pmid, pmcid = self._resolve(seed)
            if pmid or pmcid:
                source, ext_id = ("MED", pmid) if pmid else ("PMC", pmcid)
                response = self._request(self.client.citations, source, ext_id)
                if response:
                    pmids = self._citing_pmids(response, options["since_year"])
                    for start in range(0, len(pmids), 50):
                        batch = pmids[start:start + 50]
                        records = self._request(self.client.lookup_many_med, batch) or []
                        for rec in records:
                            self._judge(rec, watch_id, tally)
                            if tally["stored"] >= cap:
                                return
                        returned = {epmc.record_ids(rec)["pmid"] for rec in records}
                        with self.con:
                            for pmid in batch:
                                if pmid not in returned:
                                    store.mark_seen(self.con, {"pmid": pmid}, "no_fulltext",
                                                    watch_id=watch_id, detail="not_found")
            checked[key] = today


def _active_watches(con, now):
    groups = ([], [], [])
    instant = datetime.fromisoformat(now)
    for row in con.execute("SELECT * FROM watch WHERE enabled=1 ORDER BY last_run_at, watch_id"):
        if row["expires_at"] and datetime.fromisoformat(row["expires_at"]) <= instant:
            continue
        spec = json.loads(row["spec_json"])
        kind = row["kind"]
        if kind == "query" and spec.get("manual") is True:
            groups[0].append((row, spec))
        elif kind == "citations" or (kind == "query" and spec.get("derived") is True):
            groups[1].append((row, spec))
        elif kind == "auto":
            groups[2].append((row, spec))
    return groups


def _run_watch(crawl, row, spec, cap, now):
    watch_id, kind = row["watch_id"], row["kind"]
    tally = {"stored": 0, "judged": 0}
    crawl.counts["watches"][watch_id] = tally
    state = json.loads(row["cursor"]) if row["cursor"] else {}
    stop = None
    crawl.filters = WatchFilters.from_spec(spec, crawl.config)
    try:
        if kind == "query":
            crawl.query(watch_query(spec, crawl.config, crawl.today), state, watch_id, tally, cap)
        elif kind == "auto":
            crawl.auto(spec["query"], state, watch_id, tally, cap)
        else:
            crawl.citations(state, watch_id, tally, cap)
    except _Deadline:
        stop = "deadline"
    except GateUnavailable as exc:
        stop = f"gate unavailable: {exc}"
    finally:
        crawl.filters = None

    since = row["since_date"]
    if kind == "query":
        since = max((day for day, mark in state["days"].items() if mark == "done"), default=since)
    with crawl.con:
        crawl.con.execute("UPDATE watch SET last_run_at=?, last_added=?, cursor=?, since_date=? WHERE watch_id=?",
                          (now, tally["stored"], json.dumps(state), since, watch_id))
    return tally["stored"], stop


def _import_clinical(config, db_path):
    try:
        sources = [path for source in config["import_sources"] if (path := Path(source).expanduser()).exists()]
        return migrate_clinical.migrate(sources, db_path) if sources else {"skipped": "no_source"}
    except Exception as exc:
        return {"error": str(exc)}


def crawl_library(root, library, *, config, client, gate_factory, query_log=None, today=None,
                  clock=time.monotonic, now=None) -> dict:
    root = Path(root)
    db_path = root / "libs" / f"{library}.sqlite"
    counts = dict.fromkeys((*store.OUTCOMES, "fetched", "requests"), 0)
    counts["watches"] = {}
    if library == "clinical":
        counts["import"] = _import_clinical(config, db_path)
    now = now or db.now_iso()
    today = today or datetime.now(timezone.utc).date()
    query_log = query_log if query_log is not None else root / "logs" / "queries.jsonl"

    with closing(db.open_library(db_path, library)) as con:
        run = db.start_run(con, "crawl")
        try:
            if library == "omics":
                counts["tool_watches"] = sync_tool_watches(con, config, now=now)
            if library == "vaccine":
                ensure_citation_watch(con, config, now=now)
            counts["auto_watches"] = sync_auto_watches(con, library, config, query_log=query_log, now=now)
            crawl = _Crawl(con, db_path, root, library, config, client, gate_factory, today, clock, counts)
            note = None
            budgets = (None, config["daily_cap"], config["auto_watches"]["daily_total"])
            # A watch group (config "watch_groups", keyed by the watch_id prefix before ":") shares one nightly
            # total and caps each member; members skipped once it is spent keep last_run_at and go first next night.
            group_left = {name: group["daily_total"] for name, group in config.get("watch_groups", {}).items()}
            for watches, remaining in zip(_active_watches(con, now), budgets):
                for row, spec in watches:
                    cap = row["daily_cap"] if remaining is None else min(row["daily_cap"], remaining)
                    group = row["watch_id"].partition(":")[0] if ":" in row["watch_id"] else None
                    if group in group_left:
                        cap = min(cap, config["watch_groups"][group]["daily_cap"], group_left[group])
                    if cap <= 0:
                        continue
                    stored, note = _run_watch(crawl, row, spec, cap, now)
                    if remaining is not None:
                        remaining -= stored
                    if group in group_left:
                        group_left[group] -= stored
                    if note is not None:
                        break
                if note is not None:
                    break
        except Exception as exc:
            con.rollback()
            db.finish_run(con, run, "failed", counts, note=str(exc))
            raise
        status = "partial" if note is not None else "ok"
        db.finish_run(con, run, status, counts, note=note)
    return {**counts, "status": status}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--library", choices=("all", *db.LIBRARIES), default="all")
    parser.add_argument("--today", type=date.fromisoformat)
    args = parser.parse_args(argv)
    libraries = db.LIBRARIES if args.library == "all" else (args.library,)
    status = 0
    for library in libraries:
        try:
            config = settings.load(args.root, library)
            client = epmc.EpmcClient()
            embedder = embed.get_embedder()

            def gate_factory(con, path):
                if embedder is None:
                    raise GateUnavailable("embedder off")
                return Gate(con, path, embedder, **config["gate"])

            counts = crawl_library(args.root, library, config=config, client=client,
                                   gate_factory=gate_factory, today=args.today)
            print(json.dumps({"library": library, **counts}, ensure_ascii=False))
        except Exception as exc:
            print(json.dumps({"library": library, "error": str(exc)}, ensure_ascii=False))
            status = 1
    return status


if __name__ == "__main__":
    raise SystemExit(main())
