"""Summarize how papers set a module's parameters."""

import json
from collections import defaultdict

from . import db, ids
from .search import log_query, table_exists


_CONTEXT_KEYS = ("modality", "organism", "species", "design", "study_design", "tissue", "platform")
_CAVEATS = (
    "Published values are study-specific observations.",
    "A value used by many papers is a convention, not a validated optimum.",
    "Confirm any choice against the module contract and your study design.",
)


def _parameter_atoms(con, hook_keys):
    placeholders = ",".join("?" for _ in hook_keys)
    return list(con.execute(
        f"""SELECT a.*, p.pmcid, p.year,
            (SELECT group_concat(h.label, char(31)) FROM atom_hooks ah
             JOIN hooks h USING (hook_key)
             WHERE ah.atom_id=a.atom_id AND ah.hook_key LIKE 'stage:%') AS stage_labels
        FROM atoms a JOIN papers p USING (paper_key)
        WHERE a.kind = 'did' AND a.relation != 'uses' AND a.atom_id IN (
            SELECT atom_id FROM atom_hooks WHERE hook_key IN ({placeholders})
        ) ORDER BY a.atom_id""", hook_keys))


def _pooled_atoms(candidates, hook_keys):
    """Parameter atoms carrying one of hook_keys from every library in candidates, as one pool; each atom
    keeps the name of its library as provenance."""
    return [dict(atom, library=name) for name, con in candidates.items()
            for atom in _parameter_atoms(con, hook_keys)]


def _field_values(value):
    if isinstance(value, dict):
        value = value.values()
    elif not isinstance(value, list):
        if value is not None:
            yield str(value).casefold()
        return
    for field in value:
        yield from _field_values(field)


def _paper_count(atoms):
    return len({atom["paper_key"] for atom in atoms})


def _example(atom):
    pointer = {"pmcid": atom["pmcid"]} if atom["pmcid"] else {"paper_key": atom["paper_key"]}
    quote = atom["quote"]
    return dict(**pointer, year=atom["year"], quote=quote[:300] if quote else None, status=atom["status"],
                library=atom["library"])


def _value_key(atom):
    """What an atom counts under: its value; with no value, its object; with neither, "(not stated)"."""
    value = atom["value"] if atom["value"] is not None else atom["object"]
    if value is None:
        return "(not stated)"
    return ids.normalize_for_match(str(value)).lower()


def _distribution(atoms, examples):
    parameters = defaultdict(list)
    for atom in atoms:
        parameters[atom["relation"]].append(atom)
    result = {}
    for name, param_atoms in sorted(parameters.items()):
        values = defaultdict(list)
        for atom in param_atoms:
            values[_value_key(atom)].append(atom)
        entries = []
        for value, evidence in values.items():
            evidence.sort(key=lambda atom: (atom["status"] != "verified", -(atom["year"] or 0), atom["atom_id"]))
            entries.append(dict(value=value, n_papers=_paper_count(evidence),
                                examples=[_example(atom) for atom in evidence[:examples]]))
        entries.sort(key=lambda entry: (-entry["n_papers"], entry["value"]))
        result[name] = dict(n_papers=_paper_count(param_atoms), values=entries)
    return result


def _same_stage_tools(candidates, atoms):
    stages = set()
    for atom in atoms:
        if atom["stage_labels"]:
            stages.update(atom["stage_labels"].split("\x1f"))
        elif atom["subject"]:
            stages.add(atom["subject"].split(":", 1)[0])
    if not stages:
        return []
    placeholders = ",".join("?" for _ in stages)
    papers = defaultdict(set)
    for con in candidates.values():
        for tool, paper_key in con.execute(
                f"SELECT DISTINCT object, paper_key FROM atoms WHERE relation='uses' AND subject IN ({placeholders}) "
                "AND object IS NOT NULL AND object != ''", tuple(stages)):
            papers[tool].add(paper_key)
    ranked = sorted(papers.items(), key=lambda item: (-len(item[1]), item[0]))
    return [dict(tool=tool, n_papers=len(keys)) for tool, keys in ranked[:10]]


def _canonical(con, module):
    if not table_exists(con, "canonical_pipelines"):
        return []
    return [dict(canon_id=row["canon_id"], paper_count=row["paper_count"],
                 params=json.loads(row["param_consensus_json"] or "{}").get(module))
            for row in con.execute(
                "SELECT canon_id, paper_count, param_consensus_json FROM canonical_pipelines c "
                "WHERE EXISTS (SELECT 1 FROM json_tree(c.omicstat_module_chain_json) "
                "WHERE (type='text' AND value=?) OR key=?) ORDER BY canon_id", (module, module))]


def advise(libs, module, study_contract, *, library="omics", examples=3):
    """library None or "all": the atoms of every library are pooled into one distribution (the module hook,
    else the tool / method hook, decided on the pool); papers are counted once across libraries and each
    example names its library as provenance.  An explicit library filters to that library."""
    n_atoms, papers = 0, []
    if library is None:
        library = "all"
    try:
        try:
            candidates = libs.select(library)
        except ValueError as exc:
            return {"error": str(exc)}
        atoms = _pooled_atoms(candidates, (db.hook_key("module", module),))
        if not atoms:
            atoms = _pooled_atoms(candidates, (db.hook_key("tool", module), db.hook_key("method", module)))
        if not atoms:
            return dict(module=module, library=library, status="no_evidence", suggest="reference_search")

        filters = {key: study_contract[key] for key in _CONTEXT_KEYS
                   if isinstance(study_contract.get(key), str) and study_contract[key].strip()}
        context_filter = filters
        if filters:
            needles = [value.casefold() for value in filters.values()]
            filtered = []
            for atom in atoms:
                values = list(_field_values(json.loads(atom["context_json"] or "{}")))
                if all(any(needle in field for field in values) for needle in needles):
                    filtered.append(atom)
            if _paper_count(filtered) >= 3:
                atoms = filtered
            else:
                context_filter = "too_few_matches"

        n_atoms = len(atoms)
        papers = [atom["paper_key"] for atom in atoms]
        return dict(module=module, library=library, n_papers=_paper_count(atoms), n_atoms=n_atoms,
                    context_filter=context_filter, parameters=_distribution(atoms, max(0, examples)),
                    tools_for_same_stage=_same_stage_tools(candidates, atoms),
                    canonical=[entry for con in candidates.values() for entry in _canonical(con, module)],
                    caveats=list(_CAVEATS))
    finally:
        log_query("reference_advise", module, library, module, n_atoms, papers)
