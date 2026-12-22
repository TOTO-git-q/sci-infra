"""bio_seq.py — deterministic sequence checks that write their findings as evidence.json.

One file, no dependencies.  Put it next to an analysis script, or run it as a command.  It does arithmetic on
sequences and structures that can be checked by hand; it designs nothing and predicts nothing.

As a library:

    import bio_seq as bs
    cds = bs.genbank_cds("NM_205281.2.gb")              # {"start", "end", "dna", "cds", "protein", "version"}
    bs.check(bs.translate(cds["cds"]) == precursor + "*", "RefSeq CDS encodes the UniProt precursor")
    chain = bs.pdb_seqres("1VFB.pdb", "C")
    contacts = bs.pdb_contacts("1VFB.pdb", "C", "AB", cutoff=4.0)       # residue numbers of chain C near chains A, B
    mrna = bs.mrna_from_template(cds["dna"], cds["end"], tail=80)
    bs.put("hel.mature_length_aa", len(mature), label="mature chicken lysozyme C")
    bs.text("hel.mature_sequence", mature)
    bs.save("evidence.json")                                           # then: record(file="evidence.json")

As a command (the pinned hen-egg-lysozyme reference case, kept as a self-test of this file):

    python bio_seq.py hel --reference kit/reference/hel --out evidence.json
    python bio_seq.py cds --genbank X.gb --protein P.fasta [--out evidence.json]

Every input file is hashed (SHA-256) into the origin; `pins` compares the hashes with a sha256.json next to them.
"""
from __future__ import annotations

import datetime as _dt
import hashlib
import json
import math
import os
import re
import socket
import sys
import time
from pathlib import Path

AA3 = dict(zip("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),
               "ARNDCQEGHILKMFPSTWYV"))
CODON = dict(zip((a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"),
                 "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))

_values: dict[str, dict] = {}
_inputs: list[dict] = []
_checks: list[dict] = []
_started = time.time()


class CheckFailed(ValueError):
    pass


# ---------------------------------------------------------------- recording (the evidence.json contract of ev.py)
def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def uses(path) -> Path:
    p = Path(path)
    _inputs.append({"path": str(p.resolve()), "sha": sha256(p)[:16], "bytes": p.stat().st_size})
    return p


def put(name: str, value, unit: str = "", label: str = "", **extra) -> None:
    if not isinstance(value, (int, float)) or isinstance(value, bool) or not math.isfinite(value):
        raise ValueError(f"put({name!r}): value must be a finite number")
    item = {"name": name, "value": value}
    if unit:
        item["unit"] = unit
    if label:
        item["label"] = label
    item.update({k: v for k, v in extra.items() if isinstance(v, (int, float, str))})
    _values[name] = item


def text(name: str, value: str, label: str = "") -> None:
    _values[name] = {"name": name, "text": str(value), **({"label": label} if label else {})}


def check(ok: bool, what: str) -> None:
    """A condition that must hold.  It is recorded when it does and stops the run when it does not."""
    _checks.append({"check": what, "ok": bool(ok)})
    if not ok:
        raise CheckFailed(what)


def save(path="evidence.json") -> str:
    origin = {"host": socket.gethostname(), "tool": "bio_seq.py", "tool_sha": sha256(__file__)[:12],
              "started": _dt.datetime.fromtimestamp(_started, _dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
              "seconds": round(time.time() - _started, 2), "inputs": _inputs,
              "how": "deterministic sequence checks: " + "; ".join(c["check"] for c in _checks)}
    script = os.path.abspath(sys.argv[0]) if sys.argv and sys.argv[0] and os.path.isfile(sys.argv[0]) else ""
    if script:
        origin.update(script=script, script_sha=sha256(script)[:12], argv=sys.argv[1:])
    data = json.dumps({"labev": 1, "origin": origin, "values": list(_values.values())}, ensure_ascii=False, indent=1)
    path = str(path)
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    tmp = f"{path}.{os.getpid()}.tmp"
    with open(tmp, "w", encoding="utf-8", newline="\n") as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())
    os.replace(tmp, path)
    return os.path.abspath(path)


# ---------------------------------------------------------------- sequences
def clean_dna(s: str) -> str:
    return re.sub(r"[^ACGTUNacgtun]", "", s).upper().replace("U", "T")


def translate(cds: str) -> str:
    """Standard genetic code; the whole string, stop codons as '*'.  The length must be a multiple of three."""
    d = clean_dna(cds)
    if len(d) % 3:
        raise ValueError(f"coding sequence length {len(d)} is not a multiple of 3")
    return "".join(CODON.get(d[i:i + 3], "X") for i in range(0, len(d), 3))


def read_fasta(path) -> dict[str, str]:
    out: dict[str, str] = {}
    name = None
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                out[name] = ""
            elif name is not None:
                out[name] += line
    return out


def write_fasta(path, records: dict[str, str], width: int = 60) -> str:
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        for name, seq in records.items():
            f.write(f">{name}\n")
            for i in range(0, len(seq), width):
                f.write(seq[i:i + width] + "\n")
    return str(path)


def genbank_cds(path) -> dict:
    """The single CDS of a GenBank nucleotide record: 1-based closed range, the full sequence, the CDS, its translation."""
    gb = Path(path).read_text(encoding="utf-8")
    m = re.search(r"^     CDS +(?:join\()?(\d+)\.\.(\d+)\)?$", gb, re.M)
    if not m:
        raise ValueError(f"{Path(path).name}: no simple CDS feature found")
    start, end = int(m.group(1)), int(m.group(2))
    dna = "".join(re.findall("[acgtn]+", gb.split("\nORIGIN", 1)[1].split("//")[0])).upper()
    version = (re.search(r"^VERSION\s+(\S+)", gb, re.M) or [None, ""])[1]
    cds = dna[start - 1:end]
    return {"start": start, "end": end, "dna": dna, "cds": cds, "protein": translate(cds), "version": version}


def uniprot_sequence(path) -> dict:
    """Sequence and disulfide positions from a UniProt REST JSON entry."""
    u = json.loads(Path(path).read_text(encoding="utf-8"))
    feats = u.get("features") or []
    signal = next(((f["location"]["start"]["value"], f["location"]["end"]["value"]) for f in feats if f.get("type") == "Signal"), None)
    return {"accession": u.get("primaryAccession"), "sequence": u["sequence"]["value"], "signal": signal,
            "disulfides": [[f["location"]["start"]["value"], f["location"]["end"]["value"]] for f in feats
                           if f.get("type") == "Disulfide bond"]}


def pdb_seqres(path, chain: str) -> str:
    """One-letter sequence of a chain from the SEQRES records of a PDB file."""
    out = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("SEQRES") and line[11] == chain:
                out += [AA3.get(x, "X") for x in line[19:].split()]
    return "".join(out)


def pdb_contacts(path, chain: str, partners: str, cutoff: float = 4.0) -> list[int]:
    """Residue numbers of `chain` with a heavy atom within `cutoff` Å of a heavy atom of any partner chain
    (first alternate location only, hydrogens ignored).  Water-mediated contacts are therefore not included."""
    mine: list[tuple[int, tuple[float, float, float]]] = []
    theirs: list[tuple[float, float, float]] = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            if not line.startswith("ATOM  ") or line[16] not in " A" or line[76:78].strip() in {"H", "D"}:
                continue
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            if line[21] == chain:
                mine.append((int(line[22:26]), xyz))
            elif line[21] in partners:
                theirs.append(xyz)
    hit: set[int] = set()
    for res, xyz in mine:
        if res not in hit and any(math.dist(xyz, o) <= cutoff for o in theirs):
            hit.add(res)
    return sorted(hit)


def mrna_from_template(dna: str, cds_end: int, tail: int = 80) -> str:
    """The transcript as RNA with its terminal run of A replaced by exactly `tail` A.  Raises when the run of A that
    would be removed reaches into the coding sequence."""
    body = clean_dna(dna).rstrip("A")
    if len(body) < cds_end:
        raise ValueError("the terminal A run overlaps the annotated CDS")
    return body.replace("T", "U") + "A" * tail


def pins(folder, names: list[str] | None = None) -> dict[str, str]:
    """Compare the files of `folder` with its sha256.json.  -> {name: sha256}.  A changed file stops the run."""
    folder = Path(folder)
    want = json.loads((folder / "sha256.json").read_text(encoding="utf-8"))
    for name in names or list(want):
        check(sha256(uses(folder / name)) == want[name], f"{name} is the pinned release")
    return want


# ---------------------------------------------------------------- commands
def cmd_cds(a) -> int:
    cds = genbank_cds(uses(a.genbank))
    prot = next(iter(read_fasta(uses(a.protein)).values())) if not str(a.protein).endswith(".json") \
        else uniprot_sequence(uses(a.protein))["sequence"]
    check(cds["protein"].rstrip("*") == prot.rstrip("*") and cds["protein"].endswith("*"),
          f"the CDS of {cds['version'] or Path(a.genbank).name} encodes the given protein and ends in a stop codon")
    stem = a.prefix or re.sub(r"\W+", "_", cds["version"] or Path(a.genbank).stem).strip("_").lower()
    put(f"{stem}.cds_start", cds["start"], label="first base of the CDS, 1-based")
    put(f"{stem}.cds_end", cds["end"], label="last base of the CDS, 1-based")
    put(f"{stem}.cds_length_nt", len(cds["cds"]), unit="nt")
    put(f"{stem}.protein_length_aa", len(prot.rstrip("*")), unit="aa")
    print(save(a.out))
    return 0


def cmd_hel(a) -> int:
    """Hen egg lysozyme C: UniProt P00698, RefSeq NM_205281.2, PDB 1IAK (I-Ak peptide) and 1VFB (Fv complex)."""
    ref = Path(a.reference)
    pins(ref)
    u = uniprot_sequence(ref / "P00698.json")
    gb = genbank_cds(ref / "NM_205281.2.gb")
    check(u["accession"] == "P00698" and gb["version"] == "NM_205281.2", "the reference identities are P00698 and NM_205281.2")
    precursor = u["sequence"]
    check(gb["protein"] == precursor + "*", "the RefSeq CDS encodes the UniProt precursor")
    signal_end = u["signal"][1] if u["signal"] else 18
    mature = precursor[signal_end:]
    check(pdb_seqres(ref / "1IAK.pdb", "P") == mature[49:62], "1IAK chain P is mature residues 50-62")
    check(pdb_seqres(ref / "1VFB.pdb", "C") == mature, "1VFB chain C is the mature protein")
    contacts = pdb_contacts(ref / "1VFB.pdb", "C", "AB", 4.0)
    check(len(contacts) >= 2 and max(contacts) - min(contacts) + 1 != len(contacts),
          "the antibody footprint on 1VFB chain C is discontinuous")
    mrna = mrna_from_template(gb["dna"], gb["end"], tail=80)
    native_tail = len(gb["dna"]) - len(gb["dna"].rstrip("A"))
    put("hel.precursor_length_aa", len(precursor), unit="aa", label="chicken lysozyme C precursor, UniProt P00698")
    put("hel.signal_peptide_aa", signal_end, unit="aa", label="signal peptide length")
    put("hel.mature_length_aa", len(mature), unit="aa", label="mature chicken lysozyme C (residues 19-147)")
    put("hel.cds_start", gb["start"], label="CDS first base in NM_205281.2, 1-based")
    put("hel.cds_end", gb["end"], label="CDS last base in NM_205281.2, 1-based")
    put("hel.disulfides", len(u["disulfides"]), label="disulfide bonds annotated in P00698")
    put("hel.epitope.tcell_start", 50, label="I-Ak presented peptide, first mature residue (PDB 1IAK chain P)")
    put("hel.epitope.tcell_end", 62, label="I-Ak presented peptide, last mature residue (PDB 1IAK chain P)")
    put("hel.epitope.bcell_contacts", len(contacts), label="mature residues within 4 A of the D1.3 Fv (PDB 1VFB)", cutoff_angstrom=4.0)
    put("hel.mrna.length_nt", len(mrna), unit="nt", label="NM_205281.2 transcript with an 80-A tail")
    put("hel.mrna.native_tail_a", native_tail, unit="nt", label="terminal A run of the RefSeq record that was replaced")
    text("hel.mature_sequence", mature, "mature chicken lysozyme C")
    text("hel.epitope.bcell_residues", ",".join(map(str, contacts)), "mature residue numbers contacting the D1.3 Fv")
    text("hel.disulfide_pairs_mature", ";".join(f"{s - signal_end}-{e - signal_end}" for s, e in u["disulfides"]),
         "disulfide pairs in mature numbering")
    if a.fasta_dir:
        os.makedirs(a.fasta_dir, exist_ok=True)
        write_fasta(Path(a.fasta_dir) / "HEL-protein.faa", {"HEL_mature_P00698_19-147": mature})
        write_fasta(Path(a.fasta_dir) / "HEL-mRNA.fna", {"HEL_mRNA_NM_205281.2_tail80": mrna})
    print(save(a.out))
    return 0


def main(argv=None) -> int:
    import argparse

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("cds", help="a GenBank CDS against a protein (FASTA or UniProt JSON)")
    c.add_argument("--genbank", required=True)
    c.add_argument("--protein", required=True)
    c.add_argument("--prefix", default="")
    c.add_argument("--out", default="evidence.json")
    h = sub.add_parser("hel", help="the pinned hen-egg-lysozyme reference case")
    h.add_argument("--reference", default=str(Path(__file__).resolve().parent / "reference" / "hel"))
    h.add_argument("--out", default="evidence.json")
    h.add_argument("--fasta-dir", default="")
    a = ap.parse_args(argv)
    try:
        return cmd_cds(a) if a.cmd == "cds" else cmd_hel(a)
    except CheckFailed as exc:
        print(f"check failed: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
