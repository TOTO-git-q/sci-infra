"""M09 shared fail-closed checks of reader artifacts, never statistical fitting.

Producer evidence identifies source cells, model levels and plot layers. This
module independently rereads the actual display/source files, hashes, vector
PDF text geometry and numeric formats. Missing evidence is a blocked result.
"""
from __future__ import annotations
import csv
import hashlib
import json
import math
import re
from pathlib import Path

import module_output

VERSION = "medstat.content-gate.v1"
EVIDENCE_VERSION = "medstat.content-evidence.v1"
MODULES = frozenset(('agreement', 'assoc-workflow', 'baseline-table', 'causal-mediation', 'competing-risks', 'corr-structure', 'cpm-pipeline', 'descriptive-distribution', 'diagnostic-accuracy', 'did-analysis', 'dose-response-meta', 'dta-meta', 'hierarchical-endpoints', 'interaction-analysis', 'interval-censored-survival', 'its-analysis', 'latent-class', 'longitudinal-change', 'mendelian-randomization', 'meta-engine', 'missing-data', 'network-meta', 'ordinal-regression', 'propensity-score', 'quantile-regression', 'rcs-analysis', 'recurrent-events', 'sample-size', 'self-controlled', 'survey-design', 'survival-nonph', 'target-trial', 'time-dependent-exposure', 'trend-analysis'))
TABLE_RULES = tuple(f"FT-T{i:02d}" for i in range(1, 10))
FIGURE_RULES = tuple(f"FT-F{i:02d}" for i in range(1, 8))
INTERNAL = re.compile(r"\b[A-Za-z][A-Za-z0-9]*_[A-Za-z0-9_]+\b|(?:\.csv|\.json|\.R|\.yaml)\b|--[a-z][a-z-]+|\b(?:P[0-9]-|sec\.?\s+\d|same_fixed_adjustment_set|rcs_point_contrast)", re.I)
MISSING = {"", "NA", "NaN", "null", "None", "--"}
_RULES = json.loads((Path(__file__).resolve().parents[1] / "skills/_shared/publication/content_rules_v1.json").read_text())
CI_REQUIRED_TYPES = frozenset(_RULES['confidence_interval_required_figure_types'])
CI_EXEMPT_TYPES = frozenset(_RULES['confidence_interval_exempt_figure_types'])



def confined(root, relative):
    if not isinstance(relative, str) or not relative or "\\" in relative:
        raise ValueError("invalid relative path")
    p = Path(relative)
    if p.is_absolute() or ".." in p.parts or ":" in relative:
        raise ValueError("path escapes run")
    base = Path(root).resolve(); target = base / p
    if any((base / Path(*p.parts[:i])).is_symlink() for i in range(1, len(p.parts) + 1)):
        raise ValueError("symlink evidence forbidden")
    target.resolve().relative_to(base)
    if not target.is_file() or target.stat().st_size > 32 * 1024 * 1024:
        raise ValueError("missing or oversized evidence file")
    return target


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def normalize_var_meta(value):
    if not isinstance(value, dict):
        raise ValueError("var-meta must be an object")
    result = {}
    for key, row in value.items():
        if not isinstance(key, str) or not key or not isinstance(row, dict) or set(row) != {"label", "unit", "scale"}:
            raise ValueError("unknown var-meta field")
        if not isinstance(row.get("label"), str) or not row["label"].strip():
            raise ValueError("var-meta label required")
        unit = row.get("unit", ""); scale = row.get("scale", 1)
        if not isinstance(unit, str) or type(scale) not in (int, float) or not math.isfinite(scale) or scale <= 0:
            raise ValueError("invalid unit/scale")
        if scale != 1 and not unit.strip():
            raise ValueError("scaled variable requires original unit")
        result[key] = {"label": row["label"].strip(), "unit": unit.strip(), "scale": scale}
    return result


def typography(text):
    return re.sub(r"\s+", " ", text.replace("−", "-").replace("–", "-").replace("‑", "-")).strip()


def readable(text):
    return isinstance(text, str) and bool(text.strip()) and not INTERNAL.search(text)


def markdown_table(text):
    lines = text.splitlines()
    indices = [i for i, line in enumerate(lines) if line.strip().startswith("|")]
    if len(indices) < 2:
        raise ValueError("missing pipe table")
    grid = [[x.strip().replace("\\|", "|") for x in re.split(r"(?<!\\)\|", lines[i].strip().strip("|"))] for i in indices]
    if not all(re.fullmatch(r":?-+:?", x.replace(" ", "")) for x in grid[1]):
        raise ValueError("missing table separator")
    headers, rows = grid[0], grid[2:]
    if not headers or not rows or any(len(r) != len(headers) for r in rows):
        raise ValueError("ragged or empty display table")
    foot = "\n".join(lines[indices[-1] + 1:]).strip()
    return lines[0].strip() if lines else "", headers, rows, foot


def source_value(root, pointer, hashes):
    if not isinstance(pointer, dict) or set(pointer) != {"path", "row", "column"}:
        raise ValueError("invalid cell source pointer")
    path = confined(root, pointer["path"])
    if hashes.get(pointer["path"]) != digest(path):
        raise ValueError("source hash mismatch")
    if type(pointer["row"]) is not int or pointer["row"] < 1:
        raise ValueError("invalid source row")
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    return rows[pointer["row"] - 1][pointer["column"]]


def numeric(value):
    if value is None or str(value) in MISSING:
        return None
    x = float(value)
    if not math.isfinite(x):
        raise ValueError("nonfinite value")
    return x


def reporting_state(root, pointers, hashes):
    """Read source reporting decisions, independent of the producer cell format."""
    state = None
    markers = {"nr", "ne", "not reported", "not estimable", "withheld", "suppressed", "suppression"}
    identity = {"analysis_id", "analysis", "term", "level", "variable", "category", "group", "stratum", "study_id", "model"}
    for pointer in pointers:
        source_value(root, pointer, hashes)  # validates path, hash and exact pointer
        with confined(root, pointer["path"]).open(newline="", encoding="utf-8-sig") as stream:
            record = list(csv.DictReader(stream))[pointer["row"]-1]
        def token(value): return str(value).strip().lower().replace("_", " ").replace("-", " ")
        withheld = token(record.get("status", "")) in markers
        for key, blocked in (("reported", False), ("report", False), ("estimable", False),
                             ("withheld", True), ("suppressed", True)):
            if key not in record or record[key] in MISSING: continue
            flag = token(record[key])
            if flag not in {"true", "false", "1", "0", "yes", "no"}:
                raise ValueError("unrecognized source reporting flag: " + key)
            withheld |= (flag in {"true", "1", "yes"}) == blocked
        column = pointer["column"]
        # Meta-analysis retains computed prediction bounds for audit even when
        # its small-study gate withholds the PI. Do not resurrect those bounds.
        if column in {"pi_lo","pi_hi","pi_low","pi_high","pi_lower","pi_upper"} and "pi_reported" in record:
            flag=token(record["pi_reported"])
            if flag not in {"true","false","1","0","yes","no"}:
                raise ValueError("unrecognized prediction-interval reporting flag")
            if flag in {"false","0","no"}: return "not_reported"
        if column in identity: continue
        value = record[column]
        try: is_number = numeric(value) is not None
        except (TypeError, ValueError): is_number = False
        if withheld and is_number: return "not_reported"
        if token(value) in markers: return "not_reported"
        if token(record.get("ci_status", "")) in markers | {"not requested"} and column in {"ci_low", "ci_high", "ci_lower", "ci_upper", "lower", "upper"}:
            state = "interval_not_reported"
    return state


def format_cell(cell, root, hashes, meta):
    if not isinstance(cell, dict):
        raise ValueError("cell lineage required")
    kind = cell.get("format")
    pointers = cell.get("sources", [])
    policy = reporting_state(root, pointers, hashes) if pointers else None
    if policy == "not_reported": return "NR"
    # Keep reported point estimates on the normal, unit-bound formatting path.
    # Withholding the interval does not waive multiplier or precision validation.
    if policy == "interval_not_reported" and kind not in {"effect_ci", "summary_ci"}:
        return "NR"
    if kind == "template":
        template=cell.get("template","")
        static=re.sub(r"\{\d+\}","",template)
        if not isinstance(template,str) or re.search(r"[0-9{}]",static) or INTERNAL.search(static):
            raise ValueError("numeric or internal template literals are forbidden")
        parts=cell.get("parts",[])
        if not isinstance(parts,list) or not parts:raise ValueError("template source parts required")
        return template.format(*(format_cell(c,root,hashes,meta)for c in parts))
    if kind == "p_labeled":
        value=format_cell(dict(cell,format="p"),root,hashes,meta)
        return value if value in {"--", "NR"} else "P "+value if value.startswith("<") else "P = "+value
    if kind == "literal":
        value = cell.get("value", "")
        if not readable(value) or re.search(r"\d", value):
            raise ValueError("numeric literals cannot bypass source lineage")
        return value
    if kind == "label":
        return meta[cell["variable"]]["label"]
    values = [source_value(root, p, hashes) for p in cell.get("sources", [])]
    if not values:
        raise ValueError("source cells required")
    if kind == "model_effect":
        if len(values) not in (4,5): raise ValueError("model-effect source arity")
        level_path = cell["model_levels_path"]
        path = confined(root, level_path)
        if hashes.get(level_path) != digest(path): raise ValueError("model levels hash mismatch")
        levels = json.loads(path.read_text())[cell["variable"]]
        if not levels or values[3] not in levels: raise ValueError("unknown fitted level")
        if values[3] == levels[0]:
            nulls = {"OR":1,"HR":1,"RR":1,"IRR":1,"beta":0}
            effect = values[4] if len(values)==5 else "OR"
            if effect not in nulls: raise ValueError("unknown reference effect type")
            if numeric(values[0]) != nulls[effect] or any(v not in MISSING for v in values[1:3]):
                raise ValueError("invalid reference effect")
            return "Reference"
        return format_cell(dict(cell, format="effect_ci", sources=pointers[:3]), root, hashes, meta)
    if kind == "reference_effect":
        if len(values)!=4:raise ValueError("reference-effect source arity")
        estimate=numeric(values[0]);reference=values[3]
        if reference not in ("TRUE","FALSE","True","False"):raise ValueError("reference flag required")
        if reference in ("TRUE","True"):
            if estimate is None:raise ValueError("reference estimate missing")
            return f"{estimate:.2f} [Reference]"
        return format_cell(dict(cell,format="effect_ci",sources=cell['sources'][:3]),root,hashes,meta)
    if kind == "table1_p":
        if len(values) != 2: raise ValueError("Table 1 P source arity")
        if values[0] in MISSING:
            if values[1] == "NC": return "NC"
            if values[1] not in MISSING: raise ValueError("invalid missing Table 1 P decision")
            return ""
        return format_cell(dict(cell, format="p", sources=pointers[:1]), root, hashes, meta)
    if kind == "table1_smd":
        if len(values) != 2 or values[1] not in {"label", "level", "missing"}:
            raise ValueError("invalid Table 1 row type")
        if values[1] != "label" or values[0] in MISSING: return ""
        return format_cell(dict(cell, format="number", sources=pointers[:1]), root, hashes, meta)
    if kind == "text":
        if len(values) != 1: raise ValueError("text source arity")
        return "--" if values[0] in MISSING else values[0].strip()
    if kind == "factor_level":
        from content_producer import label
        value=values[0]
        for variable in sorted(meta,key=len,reverse=True):
            if value.startswith(variable+"="): return label(value[len(variable)+1:],meta)
        return "--"
    if kind == "source_level":
        value = values[0]
        mapping = cell.get("level_labels", {})
        if not isinstance(mapping, dict) or not all(isinstance(k, str) and isinstance(v, str) and v.strip() for k, v in mapping.items()):
            raise ValueError("invalid level labels")
        from content_producer import label
        return mapping.get(value, label(value, meta))
    if kind == "source_label":
        value = values[0]
        from content_producer import label
        result=label(value, meta)
        if cell.get("with_units"):
            for variable in sorted(meta,key=len,reverse=True):
                if value==variable or value.startswith(variable+"="):
                    m=meta[variable]
                    if m['unit']:
                        unit=(f"per {m['scale']:g} " if cell.get('contrast') and m['scale']!=1 else '')+m['unit']
                        result+=' ('+unit+')'
                    break
        return result
    if kind == "aggregate_summary":
        value = values[0]
        if value in MISSING: return "--"
        stat = cell.get("summary_stat")
        scale = meta.get(cell.get("variable"), {}).get("scale", 1)
        if stat in {"n_pct", "n_count"}:
            # Missing rows contain only N; suppression must retain its bound.
            count = r"(?:[0-9]+|[1-9][0-9]{0,2}(?:,[0-9]{3})+)"
            match = re.fullmatch(r"(<)?\s*("+count+r")(?:\s*\(([0-9]+(?:\.[0-9]+)?)%?\))?", value.strip())
            if not match: raise ValueError("invalid count/percentage summary")
            n = int(match[2].replace(',', ''))
            if match[1] and n == 0: raise ValueError("invalid suppressed count bound")
            result = ('<' if match[1] else '') + f"{n:,}"
            if match[3] is not None:
                if stat == "n_count": raise ValueError("missing-row summary must be a count")
                pct = float(match[3])
                if not 0 <= pct <= 100: raise ValueError("percentage outside [0,100]")
                result += f" ({pct:.1f}%)"
            return result
        if stat in {"mean_sd", "median_iqr", "median_range"}:
            return re.sub(r"-?\d+(?:\.\d+)?", lambda m: f"{float(m[0])*scale:.2f}", value)
        raise ValueError("unsupported aggregate summary format")
    if kind == "p_preformatted":
        if len(values)!=1:raise ValueError("P source arity")
        value=str(values[0]).strip()
        if value in MISSING:return "--"
        match=re.fullmatch(r"(?:P\s*=\s*)?(<)?(0?\.\d+|[01](?:\.0+)?)",value)
        if not match:raise ValueError("invalid preformatted P value")
        x=float(match[2])
        if not 0<=x<=1:raise ValueError("P outside [0,1]")
        if match[1]:
            if x==0:raise ValueError("invalid P upper bound")
            return "<"+match[2]
        # Preserve existing source precision: formatting a published rounded P
        # must never assert additional significant digits.
        return match[2]
    # Withheld bounds may legitimately be infinite. Point estimates still pass
    # numeric, precision and unit-conversion validation below.
    if policy == "interval_not_reported" and kind in {"effect_ci", "summary_ci"}:
        if len(values) != 3: raise ValueError("interval source arity")
        nums = [numeric(values[0]), None, None]
    else:
        nums = [numeric(v) for v in values]
    digits = cell.get("digits", 2)
    if type(digits) is not int or not 0 <= digits <= 8: raise ValueError("invalid precision")
    mult = cell.get("multiplier", 1)
    if type(mult) not in (int, float) or not math.isfinite(mult): raise ValueError("invalid multiplier")
    if mult != 1 and (cell.get("scale_role") != "to_original" or mult != meta[cell["variable"]]["scale"]):
        raise ValueError("unbound unit conversion")
    nums = [None if v is None else v * mult for v in nums]
    if kind in {"effect_ci", "summary_ci"}:
        if len(nums) != 3 or (kind == "effect_ci" and mult != 1): raise ValueError("effect estimate must remain on fitted scale")
        e, lo, hi = nums
        if e is None: return "--"
        if policy == "interval_not_reported": return f"{e:.{digits}f} (NR)"
        if lo is None or hi is None: return f"{e:.{digits}f}"
        return f"{e:.{digits}f} ({lo:.{digits}f}, {hi:.{digits}f})"
    if len(nums) != 1: raise ValueError("numeric source arity")
    x = nums[0]
    if x is None: return "--"
    if kind == "count":
        if x < 0 or not x.is_integer(): raise ValueError("count must be a nonnegative integer")
        return f"{int(x):,}"
    if kind == "p":
        if not 0 <= x <= 1: raise ValueError("P outside [0,1]")
        style = cell.get("style", "generic")
        if style not in {"generic", "ama", "jama", "nejm", "lancet"}: raise ValueError("unknown thin P formatter")
        if style == "lancet":
            if x < .0001: return "<0.0001"
            rounded = float(f"{x:.2g}")
            return f"{rounded:.{max(0, 1-math.floor(math.log10(abs(rounded))))}f}"
        value = "<0.001" if x < .001 else f"{x:.3f}" if x < .01 else f"{x:.2f}"
        return value.replace("<0.", "<.").removeprefix("0") if style in {"ama", "jama", "nejm"} else value
    if kind == "percent":
        if not 0 <= x <= 1: raise ValueError("percent source must be a fraction")
        return f"{100*x:.{digits}f}%"
    if kind == "number": return f"{x:.{digits}f}"
    raise ValueError("unsupported cell formatter")


def png_preview(path):
    """Validate the complete PNG container and actually decode its pixel data."""
    import struct
    import zlib
    raw = Path(path).read_bytes()
    if raw[:8] != b"\x89PNG\r\n\x1a\n": raise ValueError("PNG signature missing")
    offset = 8; chunks = []; dimensions = None; image_bytes = 0; compressed = []; scan_bytes = None
    while offset < len(raw):
        if offset + 12 > len(raw): raise ValueError("truncated PNG chunk")
        size = struct.unpack(">I", raw[offset:offset+4])[0]
        end = offset + 12 + size
        if end > len(raw): raise ValueError("truncated PNG payload")
        kind = raw[offset+4:offset+8]; data = raw[offset+8:offset+8+size]
        expected = struct.unpack(">I", raw[offset+8+size:end])[0]
        if zlib.crc32(kind + data) & 0xffffffff != expected: raise ValueError("PNG CRC mismatch")
        if not chunks and (kind != b"IHDR" or size != 13): raise ValueError("PNG IHDR required first")
        if kind == b"IHDR":
            if dimensions is not None: raise ValueError("duplicate PNG header")
            dimensions = struct.unpack(">II", data[:8])
            if min(dimensions) <= 0 or dimensions[0] * dimensions[1] > 40000000:
                raise ValueError("PNG dimensions empty or exceed bounded preview")
            depth, color, compression, filtering, interlace = data[8:]
            channels = {0:1, 2:3, 3:1, 4:2, 6:4}.get(color)
            valid_depths = {0:{1,2,4,8,16}, 2:{8,16}, 3:{1,2,4,8}, 4:{8,16}, 6:{8,16}}
            if channels is None or depth not in valid_depths[color] or compression or filtering or interlace not in {0,1}:
                raise ValueError("invalid PNG image encoding")
            width, height = dimensions
            passes = [(0,0,1,1)] if not interlace else [(0,0,8,8),(4,0,8,8),(0,4,4,8),(2,0,4,4),(0,2,2,4),(1,0,2,2),(0,1,1,2)]
            scan_bytes = 0
            for x,y,dx,dy in passes:
                w = max(0, (width-x+dx-1)//dx); h = max(0, (height-y+dy-1)//dy)
                if w and h: scan_bytes += h * (1 + (w*channels*depth+7)//8)
            if scan_bytes > 256*1024*1024: raise ValueError("decoded PNG exceeds bounded preview")
        if kind == b"IDAT":
            image_bytes += size; compressed.append(data)
        chunks.append(kind);offset=end
        if kind == b"IEND":
            if size or offset != len(raw): raise ValueError("invalid PNG end")
            break
    if not chunks or chunks[-1] != b"IEND" or not image_bytes: raise ValueError("complete PNG image data required")
    decoder = zlib.decompressobj()
    try:
        samples = decoder.decompress(b"".join(compressed), scan_bytes+1)
    except zlib.error as exc:
        raise ValueError("PNG compressed image decode failed") from exc
    if len(samples) != scan_bytes or not decoder.eof or decoder.unused_data or decoder.unconsumed_tail:
        raise ValueError("incomplete or oversized PNG compressed image")
    try:
        import fitz
        pixels = fitz.Pixmap(raw)
        if (pixels.width, pixels.height) != dimensions or pixels.n < 1 or len(pixels.samples) != pixels.stride * pixels.height:
            raise ValueError("PNG decoded dimensions/data disagree")
    except Exception as exc:
        raise ValueError("PNG full decode failed: " + type(exc).__name__) from exc
    return {"width": pixels.width, "height": pixels.height, "decoded": True}


def figure_source_labels(root, context):
    """Independently recover row/legend labels from hash-bound aggregate sources.

    Arbitrary prose/notes and caller-provided allowed_titles are never labels.
    The same canonical CSVs already referenced by reader tables provide the
    limited study/category identity fields below; no participant data is read.
    """
    from content_producer import label
    columns = {"study", "study_id", "author", "authors", "term", "level", "group",
               "stratum", "stratum_label", "treatment", "intervention", "comparison",
               "design", "label", "window_label", "analysis_label", "strategy_label",
               "state_label", "variable_label"}
    labels = set(); seen = set(); meta = context.get("var_meta", {})
    for artifact in context.get("artifacts", []):
        if artifact.get("kind") not in {"table", "figure"}: continue
        for rel, sha in artifact.get("source_hashes", {}).items():
            if rel in seen or not rel.startswith("tables/") or not rel.endswith(".csv") or rel.endswith(".display.csv"): continue
            seen.add(rel); path = confined(root, rel)
            if digest(path) != sha: raise ValueError("figure label source hash mismatch")
            with path.open(encoding="utf-8-sig", newline="") as stream:
                reader = csv.DictReader(stream)
                for header in reader.fieldnames or []:
                    match = re.fullmatch(r"Events/Total, (.+)", header)
                    if match: labels.add(typography(match[1]).lower())
                for row in reader:
                    row = {key.lower(): value for key,value in row.items()}
                    for key in columns & row.keys():
                        value = row[key]
                        if not value or value in MISSING: continue
                        variable = row.get("stratum_var") or row.get("group") or row.get("term")
                        mapping = (context.get("level_labels") or {}).get(variable, {})
                        for text in (value, label(value, meta), mapping.get(value, value)):
                            labels.add(typography(text).lower())
                            if key in {"study", "study_id", "author", "authors"}:
                                labels.add(typography("Omitting " + text).lower())
                                if row.get("year"):
                                    labels.add(typography(text+" ("+row["year"]+")").lower())
                                    labels.add(typography(text+" "+row["year"]).lower())
    return labels



def figure_role_labels(root, artifact, context):
    """Bind only reviewed label templates to the engine's resolved input record.

    This is not an allowed-title list: module, exact figure suffix, schema,
    source hash and input keys must agree. Event/group codes also have to exist
    in the original aggregate CIF support table. No participant rows are read.
    """
    rel = artifact.get("figure_role_inputs_path")
    if not rel: return set()
    if not rel.startswith("provenance/") or not rel.endswith("_figure_role_inputs.json"):
        raise ValueError("invalid figure role input path")
    path = confined(root, rel)
    if artifact.get("source_hashes", {}).get(rel) != digest(path):
        raise ValueError("figure role input hash mismatch")
    source = json.loads(path.read_text(encoding="utf-8"))
    module = context.get("module")
    if (source.get("schema_version") != "medstat.figure-role-inputs.v1" or
        source.get("module") != module): raise ValueError("figure role input schema/module mismatch")
    inputs = source.get("inputs", {}); stem = Path(artifact.get("pdf", "")).stem
    result = set()
    def value(key):
        text = inputs.get(key)
        if not isinstance(text,str) or not text.strip() or "\n" in text or "\r" in text:
            raise ValueError("invalid resolved figure identity")
        return text
    if module == "its-analysis" and stem.endswith("_counterfactual"):
        if set(inputs) != {"intervention_label","intervention_time"}:
            raise ValueError("invalid intervention role fields")
        date = value("intervention_time")
        if not re.fullmatch(r"[0-9]{4}(?:-[0-9]{2}(?:-[0-9]{2})?)?|[0-9]+(?:\.[0-9]+)?",date):
            raise ValueError("intervention period is not a recognized date/index")
        result.add(value("intervention_label")+" ("+date+")")
    elif module == "self-controlled" and stem.endswith("_design_schematic"):
        if set(inputs) != {"exposure_variable","exposure_label"} or value("exposure_variable") not in context.get("var_meta", {}):
            raise ValueError("unbound exposure role variable")
        label = value("exposure_label")
        result.update((label,"Start of "+label,"Start of subsequent "+label))
    elif module == "competing-risks" and stem.endswith("_cif_curves"):
        if set(inputs) != {"event_labels","strata_labels"}:
            raise ValueError("invalid CIF role fields")
        events=inputs["event_labels"]; strata=inputs["strata_labels"]
        if not isinstance(events,dict) or not isinstance(strata,dict):
            raise ValueError("invalid CIF role mappings")
        for table,sha in artifact.get("source_hashes", {}).items():
            if not table.startswith("tables/") or not table.endswith("_cif_plot_support.csv"):continue
            p=confined(root,table)
            if digest(p)!=sha:raise ValueError("CIF role support hash mismatch")
            with p.open(encoding="utf-8-sig",newline="") as stream:
                for row in csv.DictReader(stream):
                    event=events.get(row.get("outcome")); group=strata.get(row.get("strata"))
                    if all(isinstance(x,str) and x.strip() and "\n" not in x for x in (event,group)):
                        result.add(event+" ("+group+")")
    return {typography(text).lower() for text in result}


def statistical_annotation(text):
    """Finite renderer annotation grammar; trailing prose never qualifies."""
    return re.fullmatch(
        r"(?:[0-9.]+\s*[<>]\s*)?p(?:-(?:overall|nonlinear)| for (?:interaction|trend))?"
        r"\s*[<>=]\s*[0-9.]+(?:\s*\((?:egger|begg-mazumdar|thompson-sharp)\))?",
        text.lower()) is not None


def pdf_title_caption_audit(path, meta, caption, bound_labels=()):
    """Inspect actual PDF text and layout, independently of empty title fields.

    Text anywhere on the page must have a recognized structural role. Unknown
    prose blocks rather than being silently accepted inside a drawing envelope. Axis
    vocabulary is suite-owned; the evidence sidecar cannot whitelist prose.
    This is a conservative text/layout gate, not a claim of semantic OCR.
    """
    import fitz
    policy = json.loads((Path(__file__).resolve().parents[1] /
        "skills/_shared/publication/figure_text_roles_v1.json").read_text())
    known = {typography(x).lower() for key in ('axes','legends','flow_nodes') for x in policy.get(key,[])}
    headers = {typography(x).lower() for x in policy['column_headers']}
    variables = set()
    for row in meta.values():
        label = typography(row['label']);unit = typography(row['unit'])
        variables.add(label.lower())
        if unit: variables.add((label+' ('+unit+')').lower())
    # Exact identity labels, not arbitrary sidecar text, may form a comparison.
    identities = variables | set(bound_labels)
    category_words = {"male", "female", "never", "former", "current", "white", "black", "hispanic"}
    forbidden = []; inspected = 0
    with fitz.open(str(path)) as doc:
        for page in doc:
            lines = []
            for block in page.get_text('dict')['blocks']:
                for line in block.get('lines', []):
                    text = typography(''.join(x['text'] for x in line.get('spans', [])))
                    if text: lines.append((fitz.Rect(line['bbox']),text,line.get('dir',(1,0))))
            # Full-page background rectangles are not the plotting region.
            drawings = [x['rect'] for x in page.get_drawings()
                if not (x['rect'].width >= page.rect.width*.97 and
                        x['rect'].height >= page.rect.height*.97)]
            if not lines: continue # a text-free page cannot contain PDF text titles
            if not drawings:
                raise ValueError('PDF plot geometry is unavailable for title inspection')
            top = min(x.y0 for x in drawings); bottom = max(x.y1 for x in drawings)
            page_text = typography(' '.join(text for _,text,_ in lines)).lower()
            for value in caption.values():
                phrase = typography(str(value)).rstrip('.').lower()
                if len(phrase)>12 and phrase in page_text:
                    forbidden.append(typography(str(value)))
            # Recover spatially contiguous text blocks, including centered or
            # right-aligned wraps. PDF extraction order can interleave separate
            # labels, so adjacency is geometric, not simply the next line.
            horizontal_lines = sorted([(i,box,text) for i,(box,text,direction) in enumerate(lines)
                if abs(direction[0])>.9 and abs(direction[1])<.1],
                key=lambda x:(x[1].y0,x[1].x0))
            neighbours = {i:set() for i,_,_ in horizontal_lines}
            def wraps(a,z):
                gap = z.y0-a.y1
                aligned = min(abs(a.x0-z.x0), abs(a.x1-z.x1),
                              abs((a.x0+a.x1-z.x0-z.x1)/2)) < 2
                return (0<=gap<min(a.height,z.height)*.8 and aligned and
                        max(a.height,z.height)<=1.35*min(a.height,z.height))
            for position,(i,a,_) in enumerate(horizontal_lines):
                for j,z,_ in horizontal_lines[position+1:]:
                    if z.y0 >= a.y1+a.height*.8: break
                    # Numeric ticks are independent axis elements, even
                    # when centered directly above a nearby axis title.
                    if (wraps(a,z) and re.search('[A-Za-z]',lines[i][1])
                            and re.search('[A-Za-z]',lines[j][1])):
                        neighbours[i].add(j); neighbours[j].add(i)
            def structural_cell(text):
                lower = text.lower()
                return (statistical_annotation(text) or lower in known|headers|identities or
                        not re.search('[A-Za-z]',text) or
                        re.fullmatch(r"\(?n\s*=\s*[0-9,]+\)?",lower) is not None)
            visited = set(); wrapped_identities = set()
            for i,_,_ in horizontal_lines:
                if i in visited: continue
                pending = [i]; component = set()
                while pending:
                    j = pending.pop()
                    if j in component: continue
                    component.add(j); pending.extend(neighbours[j]-component)
                visited.update(component)
                cluster = sorted(component, key=lambda j:(lines[j][0].y0,lines[j][0].x0))
                if len(cluster)<2: continue
                phrase = ' '.join(lines[j][1] for j in cluster)
                # Only the complete contiguous block may resolve to a source-
                # bound identity. A prefix, changed word, extra prose, or a
                # disconnected matching word must not whitelist a fragment.
                contiguous = all(wraps(lines[a][0],lines[z][0]) for a,z in zip(cluster,cluster[1:]))
                if contiguous and phrase.lower() in identities|known|headers:
                    wrapped_identities.update(cluster)
                elif (contiguous and len(phrase)>12
                      and phrase.lower() not in known|headers|identities
                      and not all(structural_cell(lines[j][1]) for j in cluster)):
                    forbidden.append(phrase)
            for line_index,(box,text,direction) in enumerate(lines):
                inspected += 1; lower = text.lower()
                if re.search(r'\b(?:figure|fig\.)\s*\d|^(?:caption|notes?|source)\s*:',text,re.I):
                    forbidden.append(text);continue
                # The actual embedded caption cannot be rescued by empty
                # plot_caption metadata. Compare complete substantive text.
                if any(len(typography(str(value)))>12 and
                       typography(str(value)).rstrip('.').lower() in lower.rstrip('.')
                       for value in caption.values()):
                    forbidden.append(text);continue
                horizontal = abs(direction[0])>.9 and abs(direction[1])<.1
                upper = box.y1 < top+2
                lower_margin = box.y0 > bottom-2
                if not re.search('[A-Za-z]',text):continue
                if len(text)<=12 and (re.fullmatch(r"(?:\(?[A-Z]\)?|Panel [A-Za-z]|[A-Za-z-]+)",text)):continue
                if lower in bound_labels or line_index in wrapped_identities:continue
                if re.fullmatch(r"(?:model [1-9]|rs[0-9]+|site [a-z] only)",lower):continue
                if re.fullmatch(r"(?:n\s*=\s*[0-9,]+|\(n\s*=\s*[0-9,]+\)|weight = [0-9.]+|null rr = [0-9.]+)",lower):continue
                if re.fullmatch(r"\(n = [0-9,]+, contributing [0-9,]+ event records\)",lower):continue
                if re.fullmatch(r"(?:a|b|c') = [-+0-9.]+",lower):continue
                pieces = re.split(r"\s+vs\s+|:|;",lower)
                if len(pieces)>1 and all(x.strip() in identities for x in pieces):continue
                if any(lower in {'favours '+name,'favours ['+name+']'} for name in identities):continue
                if any(lower == name+' ('+level+')' for name in identities for level in ('high','low')):continue
                # Forest data marks consist only of numeric notation and a
                # finite measure token, never free-form scientific prose.
                if re.fullmatch(r"(?:(?:rr|or|hr|md|smd)\s+)?[-+0-9.,/%()[\] <>]+(?:to[-+0-9.,/%()[\] <>]+)?",lower):continue
                if statistical_annotation(text):continue
                if re.fullmatch(r"null effect: beta = [-+0-9.]+",lower):continue
                if re.fullmatch(r"[0-9]+ knots \(two-stage\)",lower):continue
                if re.fullmatch(r"(?:complete case|multiple imputation|condition present|condition absent|imputed studies) \(n = [0-9,]+\)",lower):continue
                if re.fullmatch(r"prespecified cut-off \([-+0-9. ]+\)",lower):continue
                if re.fullmatch(r"(?:truncation at the [0-9./]+ percentiles|after [0-9/]+ percentile truncation)",lower):continue
                # Exact original variable labels/units are structural labels.
                if lower in variables:continue
                if lower in known:continue
                if lower in headers:continue
                if lower in policy['reference_annotations']:continue
                # Categorical axis/facet labels remain bound to an original
                # variable label; arbitrary prose is not an accepted suffix.
                if any(re.fullmatch(re.escape(variable)+r'\s*(?:=|:)\s*[-+]?\d+(?:\.\d+)?(?:\s+vs\s+[-+]?\d+(?:\.\d+)?)?',lower)
                       for variable in variables):continue
                if any(lower == ('periods relative to the first '+a+' '+b+' (reference: -1)')
                                        for a in variables for b in variables):continue
                # These are finite axis constructions used by reviewed suite
                # renderers; the substituted variables still come from var-meta.
                structural = False
                for variable in variables:
                    if re.fullmatch(re.escape(variable)+r'\s*(?::\s*[^;.!?]+|\(day [0-9.]+\))',lower):
                        suffix = lower.split(':',1)[-1].strip()
                        if suffix in identities | category_words or re.search(r'\(day [0-9.]+\)$',lower):structural=True
                    if re.fullmatch(r'[0-9,]+ (?:with|without) '+re.escape(variable),lower):structural=True
                    if lower == 'start of subsequent '+variable:structural=True
                    if re.fullmatch(r'difference vs '+re.escape(variable)+r' [-+0-9.]+ \(95% ci\)',lower):structural=True
                    for template in policy['variable_axis_templates']:
                        if lower == template.format(variable=variable).lower():structural=True
                if structural:continue
                forbidden.append(text)
    if not inspected:raise ValueError('PDF contains no inspectable text')
    return {'ok':not forbidden,'unexpected_margin_or_caption_text':list(dict.fromkeys(forbidden)),
            'inspected_text_lines':inspected}


def pdf_geometry(path):
    """Measure actual rendered vector text, not a producer's all-clear flag."""
    try:
        import fitz
    except ImportError:
        return {"ok": False, "reason": "PyMuPDF required for rendered geometry", "text": "", "vector": False}
    try:
        fitz.TOOLS.set_small_glyph_heights(True)
        doc = fitz.open(str(path)); boxes = []; text = []; overlaps = []; overflow = []
        vector = bool(len(doc)) and all(bool(page.get_drawings()) for page in doc)
        for n, page in enumerate(doc):
            for block in page.get_text("dict")["blocks"]:
                for line in block.get("lines", []):
                    label = "".join(s["text"] for s in line.get("spans", []))
                    if not label.strip(): continue
                    box = fitz.Rect(line["bbox"]); text.append(label)
                    if box.x0 < -1 or box.y0 < -1 or box.x1 > page.rect.width + 1 or box.y1 > page.rect.height + 1:
                        overflow.append(label)
                    for page_no, other, previous in boxes:
                        if page_no != n: continue
                        cross = box & other
                        if not cross.is_empty and cross.get_area() > .12 * min(box.get_area(), other.get_area()):
                            overlaps.append((previous, label))
                    boxes.append((n, box, label))
        doc.close()
        return {"ok": bool(boxes) and not overflow and not overlaps, "overflow": overflow,
                "overlaps": overlaps, "text": "\n".join(text), "vector": vector, "boxes": len(boxes)}
    except Exception as exc:
        return {"ok": False, "reason": type(exc).__name__, "text": "", "vector": False}


def decision_interval_footnote(record):
    """Describe the existing NI/TOST algorithm; never manufacture an interval."""
    def number(key):
        value = float(record[key])
        if not math.isfinite(value): raise ValueError("non-finite decision metadata")
        return value
    alpha, level, margin = number("alpha"), number("ci_level"), number("margin")
    if not 0 < alpha < .5 or not math.isclose(level, 1-2*alpha, abs_tol=1e-12):
        raise ValueError("decision interval must equal 1 - 2 alpha")
    if not re.fullmatch(r"one-sided Wald [tz] test(?: \(df = [0-9.]+\))?", record.get("test", "")):
        raise ValueError("unrecognized original decision test")
    framing = record.get("framing")
    if framing == "equivalence":
        lower = number("margin_lower")
        p = [number(k) for k in ("p_lower_bound", "p_upper_bound", "p_tost")]
        if lower >= margin or not all(0 <= v <= 1 for v in p) or not math.isclose(p[2], max(p[:2]), abs_tol=1e-12):
            raise ValueError("invalid declared TOST bounds or P metadata")
        return (f"Equivalence (TOST): two one-sided tests at alpha = {alpha:g}; "
                f"lower margin = {lower:g}; upper margin = {margin:g}. "
                f"The {level*100:g}% CI is the declared 1 - 2 alpha decision interval.")
    if framing == "non-inferiority":
        direction = record.get("direction")
        p = number("p_noninferiority")
        if direction not in {"higher-is-worse", "lower-is-worse"} or not 0 <= p <= 1 or record.get("p_tost", "") not in MISSING:
            raise ValueError("invalid declared one-sided NI metadata")
        return (f"Non-inferiority: one-sided Wald test at alpha = {alpha:g}; "
                f"margin = {margin:g}; harm direction = {direction}. "
                f"The corresponding two-sided {level*100:g}% CI is the declared "
                "1 - 2 alpha decision interval; only one one-sided test is performed.")
    raise ValueError("decision-interval exception is limited to NI margin and TOST")


def validate_decision_interval(root, row, context, headers, foot):
    """1104Z narrow 90% exception, independently bound to every original row."""
    proof = row.get("decision_interval")
    if context.get("module") != "assoc-workflow" or not isinstance(proof, dict):
        raise ValueError("source confidence level is not 95 percent")
    if set(proof) != {"source", "rows", "test_names"}:
        raise ValueError("closed decision-interval declaration required")
    source = proof["source"]
    if not isinstance(source, str) or not source.endswith("_ni.csv"):
        raise ValueError("original NI/TOST source required")
    path = confined(root, source)
    if row.get("source_hashes", {}).get(source) != digest(path):
        raise ValueError("decision source hash mismatch")
    with path.open(newline="", encoding="utf-8") as stream:
        data = list(csv.DictReader(stream))
    if not data or not isinstance(proof["rows"], list) or any(type(i) is not int for i in proof["rows"]) or proof["rows"] != list(range(1, len(data)+1)) or not isinstance(proof["test_names"], list) or len(proof["test_names"]) != len(data):
        raise ValueError("every source decision row must be declared")
    inventory = row.get("cells", [])
    if not isinstance(inventory, list) or any(not isinstance(cells, list) or any(not isinstance(c, dict) for c in cells) for cells in inventory):
        raise ValueError("complete cell lineage required")
    effect_cells = [c for cells in inventory for c in cells if c.get("format") == "effect_ci"]
    represented = set()
    for cell in effect_cells:
        pointers = cell.get("sources", [])
        if not isinstance(pointers, list) or not pointers or any(not isinstance(p, dict) or p.get("path") != source for p in pointers):
            raise ValueError("exception cannot cover other effect-table sources")
        represented.add(pointers[0].get("row"))
    if represented != set(proof["rows"]) or not any("90% CI" in h for h in headers) or any("95% CI" in h for h in headers):
        raise ValueError("decision rows and actual 90% CI header must agree")
    if row.get("confidence_levels") != [.9]:
        raise ValueError("exception permits only the declared 90% interval")
    for record, name in zip(data, proof["test_names"]):
        expected_name = {"equivalence":"TOST", "non-inferiority":"NI margin"}.get(record.get("framing"))
        if name != expected_name or name is None or float(record.get("alpha", "nan")) != .05 or float(record.get("ci_level", "nan")) != .9:
            raise ValueError("90% exception requires NI/TOST at alpha = 0.05")
        if typography(decision_interval_footnote(record)) not in typography(foot):
            raise ValueError("actual test, alpha, interval and margins must appear in the footnote")


def evaluate_artifact(root, row, context):
    kind = row.get("kind"); rules = TABLE_RULES if kind == "table" else FIGURE_RULES
    checks = {rule: {"status": "pass", "detail": ""} for rule in rules}
    def fail(rule, detail, warning=False):
        checks[rule] = {"status": "warning" if warning else "blocked", "detail": str(detail)}
    try:
        path = confined(root, row["path"])
        if row.get("sha256") != digest(path): raise ValueError("reader artifact hash mismatch")
    except (ValueError, OSError, KeyError) as exc:
        for rule in rules: fail(rule, exc)
        return artifact_result(row, checks)
    try: meta = normalize_var_meta(context.get("var_meta", {}))
    except ValueError as exc: meta = {}; fail("FT-T03" if kind == "table" else "FT-F02", exc)
    variables = row.get("variables", [])
    if not isinstance(variables, list) or any(not isinstance(v, str) for v in variables): variables = []
    missing = sorted(v for v in variables if v not in meta or not readable(meta[v]["label"]))
    label_rule = "FT-T02" if kind == "table" else "FT-F02"
    if not context.get("labels_supplied") or missing:
        fail(label_rule, "missing labels: " + ", ".join(missing or variables or ["producer variable inventory"]))
    structural = kind == "figure" and row.get("figure_type") == "flow_diagram" and row.get("axis_variables_verified") is True and variables == []
    if structural:
        required=context.get("required_variables",[])
        absent=[v for v in required if v not in meta]
        if not required or absent:fail(label_rule,"structural diagram requires caller metadata: "+", ".join(absent))
    elif not isinstance(variables, list) or not variables:
        fail(label_rule, "producer variable inventory required")
    if kind == "table":
        try: title, headers, rows, foot = markdown_table(path.read_text(encoding="utf-8-sig"))
        except (OSError, ValueError) as exc:
            for rule in TABLE_RULES: fail(rule, exc)
            return artifact_result(row, checks)
        all_text = "\n".join([title, *headers, *(x for r in rows for x in r), foot])
        if not re.fullmatch(r"\*\*[^*]+\*\*", title) or re.match(r"\*\*\s*Table\s*\d", title, re.I):
            fail("FT-T01", "first line must be a descriptive bold title without a table number")
        if row.get("unmapped_headers"): fail("FT-T02", "unmapped reader headers: " + ", ".join(row["unmapped_headers"]))
        if INTERNAL.search(all_text): fail("FT-T02", "raw variable or internal engineering marker in reader table")
        for variable in variables:
            m = meta.get(variable)
            if not m: fail("FT-T03", "missing original-unit metadata: " + variable); continue
            if m["unit"] and m["unit"] not in all_text: fail("FT-T03", "missing original unit: " + variable)
            if m["scale"] != 1:
                modes = row.get("scale_roles", {})
                mode = modes.get(variable)
                if mode == "per_original_units":
                    contrast = f"per {m['scale']:g} {m['unit']}"
                    if contrast not in all_text: fail("FT-T03", "scaled coefficient lacks original-unit contrast")
                elif mode != "to_original": fail("FT-T03", "scaled variable lacks a defined display conversion")
        if row.get("model_level_inventory_pending"):
            fail("FT-T04", "fitted categorical-level inventory has not been bound by this producer adapter")
        if row.get("unresolved_units"):
            fail("FT-T03", "missing original-unit metadata: "+", ".join(row["unresolved_units"]))
        categories = row.get("categories")
        if not isinstance(categories, list): fail("FT-T04", "model-level inventory required (empty for noncategorical tables)")
        else:
            for cat in categories:
                try:
                    p = confined(root, cat["model_levels_path"])
                    if row.get("source_hashes", {}).get(cat["model_levels_path"]) != digest(p): raise ValueError("model levels hash mismatch")
                    levels = json.loads(p.read_text())[cat["variable"]]
                    shown = cat["display_levels"]
                    if "display_rows" in cat or "display_headers" in cat:
                        from content_producer import label
                        prefix=cat.get("label_prefix","")
                        if prefix and prefix!=meta[cat["variable"]]['label']+" = ":raise ValueError("unbound category prefix")
                        rendered = [headers[i] for i in cat["display_headers"]] if "display_headers" in cat else [rows[i][cat["display_column"]] for i in cat["display_rows"]]
                        if rendered != [prefix+cat.get("level_labels", {}).get(v, label(v, meta)) for v in shown]:
                            raise ValueError("categorical display rows disagree with model-level inventory")
                    if not levels or set(levels) != set(shown) or cat["reference"] not in shown:
                        raise ValueError("categorical level/reference mismatch")
                    if not any("Reference" in r for r in rows) and "Reference:" not in foot: raise ValueError("reference row not displayed")
                except (KeyError, TypeError, ValueError, OSError) as exc: fail("FT-T04", exc)
        if any(level != .95 for level in row.get("confidence_levels",[.95])):
            try: validate_decision_interval(root, row, context, headers, foot)
            except (KeyError, TypeError, ValueError, OSError) as exc:
                fail("FT-T05", str(exc) + "; no interval was recalculated")
        empty = [h for i, h in enumerate(headers) if all(r[i] in MISSING for r in rows)]
        if empty: fail("FT-T04", "all-empty columns must be removed with an explanatory footnote")
        omitted = row.get("omitted_columns", [])
        if omitted and not all(h in foot for h in omitted): fail("FT-T04", "omitted column footnote missing")
        cells = row.get("cells", []); hashes = row.get("source_hashes", {})
        if len(cells) != len(rows) or any(len(c) != len(headers) for c in cells):
            fail("FT-T07", "complete cell lineage required")
        else:
            for i, source_row in enumerate(cells):
                for j, cell in enumerate(source_row):
                    try:
                        expected = format_cell(cell, root, hashes, meta)
                        if expected != rows[i][j]: fail("FT-T07", f"source/display mismatch at row {i+1}, column {j+1}")
                        fmt = cell.get("format")
                        if fmt in {"effect_ci", "count", "p", "percent", "number"} and expected != rows[i][j]:
                            fail("FT-T05", "display does not use the declared shared thin formatter")
                    except (ValueError, KeyError, TypeError, IndexError, OSError) as exc: fail("FT-T07", exc)
            if len({c.get("digits", 2) for r in cells for c in r if c.get("format") == "percent"}) > 1:
                fail("FT-T05", "inconsistent percentage precision")
        for binding in row.get("footnote_bindings",[]):
            try:
                if format_cell(binding,root,hashes,meta) not in foot:raise ValueError("footnote/source mismatch")
            except (ValueError,KeyError,TypeError,IndexError,OSError) as exc:fail("FT-T07",exc)
        if row.get("display_csv"):
            try:
                with confined(root, row["display_csv"]).open(newline="", encoding="utf-8-sig") as f: csv_grid = list(csv.reader(f))
                if csv_grid != [headers] + rows: fail("FT-T07", "display CSV and Markdown disagree")
            except (ValueError, OSError) as exc: fail("FT-T07", exc)
        else: fail("FT-T07", "corresponding display CSV required")
        definitions = row.get("abbreviations", {})
        abbreviations = set(re.findall(r"\b(?:CI|OR|HR|RR|SD|SE|IQR|AUC|ROC|DCA|BMI)\b", all_text))
        if any(a not in definitions or not readable(definitions[a]) or definitions[a] not in foot for a in abbreviations):
            fail("FT-T06", "undefined abbreviation")
        methods = row.get("test_methods", []); adjustments = row.get("adjustment_variables", [])
        if not methods or any(not readable(m) or m not in foot for m in methods): fail("FT-T06", "readable test method footnote required")
        if any(v not in meta or meta[v]["label"] not in foot for v in adjustments): fail("FT-T06", "readable adjustment set missing")
        sentences = [s.strip().lower() for s in foot.split("\n") if s.strip()]
        if not foot or INTERNAL.search(foot) or len(sentences) != len(set(sentences)): fail("FT-T06", "missing, duplicated or internal footnote")
        width = sum(max(len(headers[i]), *(len(r[i]) for r in rows)) for i in range(len(headers)))
        if len(headers) > 8 or width > 120: fail("FT-T08", "display width needs downstream layout review", warning=True)
        if not readable(row.get("summary", "")): fail("FT-T09", "one-sentence results-outline summary required")
    else:
        try:
            pdf = confined(root, row["pdf"]); png = confined(root, row["png"])
            geometry = pdf_geometry(pdf)
            png_preview(png)
            if not geometry.get("vector"):
                fail("FT-F07", "vector PDF plus PNG preview required")
            if row.get("source_hashes", {}).get(row["pdf"]) != digest(pdf) or row.get("source_hashes", {}).get(row["png"]) != digest(png):
                fail("FT-F07", "figure pair digest mismatch")
        except (OSError, ValueError, KeyError) as exc:
            geometry = {"ok": False, "text": ""}; fail("FT-F07", exc)
        title = row.get("plot_title"); caption = row.get("plot_caption")
        if title is None or caption is None or caption or (title and (len(title) > 12 or re.search(r"Figure\s*\d", title, re.I))) or re.search(r"Figure\s*\d", geometry.get("text", ""), re.I):
            fail("FT-F01", "embedded title/caption must be empty or a short panel label")
        try:
            text_audit = pdf_title_caption_audit(confined(root,row["pdf"]),meta,row.get("caption",{}),
                figure_source_labels(root, context) | figure_role_labels(root,row,context))
            if not text_audit["ok"]:
                fail("FT-F01", "rendered PDF contains title/caption or unclassified text: " +
                     "; ".join(text_audit["unexpected_margin_or_caption_text"]))
        except (OSError, ValueError, KeyError, ImportError, TypeError) as exc:
            fail("FT-F01", "rendered PDF title/caption inspection failed: " + str(exc))
        if row.get("scaled_variable_display_pending"):
            fail("FT-F02", "original-unit conversion is not bound by this figure adapter")
        if INTERNAL.search(geometry.get("text", "")): fail("FT-F02", "raw/internal plot text")
        for v in variables:
            m = meta.get(v)
            if m and (typography(m["label"]) not in typography(geometry.get("text", "")) or (m["unit"] and typography(m["unit"]) not in typography(geometry.get("text", "")))):
                fail("FT-F02", "required axis/legend label or original unit is absent: " + v)
        if not geometry.get("ok"): fail("FT-F03", "rendered text boundary/overlap check failed: " + str(geometry.get("reason", geometry.get("overlaps", geometry.get("overflow", [])))))
        caption_doc = row.get("caption", {})
        if not isinstance(caption_doc, dict): caption_doc = {}
        family = row.get("figure_type")
        panels = row.get("panels") if family == "composite" else [row]
        if not isinstance(panels, list) or not panels or any(not isinstance(p, dict) for p in panels):
            fail("FT-F04", "composite requires explicit per-panel family and interval evidence")
            panels = []
        for panel in panels:
            panel_family = panel.get("figure_type")
            requires_ci = panel_family in CI_REQUIRED_TYPES
            if panel_family == "scatter":
                if type(panel.get("estimate_line_drawn")) is not bool:
                    fail("FT-F04", "scatter must declare whether an estimate line is drawn")
                requires_ci = panel.get("estimate_line_drawn") is True
                if requires_ci and not set(panel.get("interval_geoms", [])) & {"GeomRibbon", "GeomSmooth", "native_confidence_band"}:
                    fail("FT-F04", "scatter estimate line needs its confidence band, not point error bars")
            elif panel_family not in CI_REQUIRED_TYPES | CI_EXEMPT_TYPES:
                fail("FT-F04", "interval applicability for this panel family is not declared")
            if requires_ci and panel.get("panel_intervals_covered") is not None and (not panel["panel_intervals_covered"] or not all(x is True for x in panel["panel_intervals_covered"])):
                fail("FT-F04", "each estimated panel requires its own drawn confidence intervals")
            if requires_ci and panel.get("estimate_drawn") is True:
                if not set(panel.get("interval_geoms", [])) & {"GeomRibbon", "GeomSmooth", "GeomErrorbar", "GeomErrorbarh", "GeomLinerange", "forest_interval", "base_confidence_interval", "native_grid_interval", "native_confidence_band", "GeomPointrange", "GeomSegmentConfidenceInterval"} or not panel.get("interval_source"):
                    fail("FT-F04", "estimate requires drawn confidence interval and source binding")
                else:
                    try:
                        bounds = [(numeric(source_value(root, pair["low"], row.get("source_hashes", {}))),
                                   numeric(source_value(root, pair["high"], row.get("source_hashes", {}))))
                                  for pair in panel["interval_source"]]
                        if not bounds or any(lo is None or hi is None or lo > hi for lo, hi in bounds):
                            raise ValueError("invalid confidence interval source")
                        extent = panel.get("interval_extent", {})
                        if extent != {"count": len(bounds), "low": min(lo for lo, _ in bounds), "high": max(hi for _, hi in bounds)}:
                            raise ValueError("drawn interval extent/source mismatch")
                    except (TypeError, KeyError, ValueError, IndexError, OSError) as exc: fail("FT-F04", exc)
            elif requires_ci:
                fail("FT-F04", "this effect-estimate family requires drawn intervals; it cannot opt out")
        if not readable(caption_doc.get("reference", "")): fail("FT-F04", "reference value/line must be explained in caption")
        if not isinstance(caption_doc, dict): caption_doc = {}
        if not all(readable(caption_doc.get(k, "")) for k in ("what", "model", "reference", "n")) or not re.search(r"\bN\s*=\s*[\d,]+", caption_doc.get("n", "")):
            fail("FT-F05", "caption must describe what, model, reference and N")
        try:
            draft = confined(root, row["caption_path"]).read_text(encoding="utf-8")
            if not all(str(caption_doc.get(k, "")) in draft for k in ("what", "model", "reference", "n", "details")):
                fail("FT-F05", "caption draft missing required content")
        except (KeyError, ValueError, OSError) as exc: fail("FT-F05", exc)
        if row.get("figure_type") not in module_output.D4_ALLOWED_TYPES: fail("FT-F06", "unsupported publication figure type")
    return artifact_result(row, checks)


def artifact_result(row, checks):
    statuses = [r["status"] for r in checks.values()]
    status = "blocked" if "blocked" in statuses else "warning" if "warning" in statuses else "pass"
    return {"path": row.get("path"), "publication_status": status,
            "ft_rules": [k for k, v in checks.items() if v["status"] != "pass"], "checks": checks,
            "summary": row.get("summary"), "caption": row.get("caption"), "display_csv": row.get("display_csv")}


def evaluate_run(root, module, files=None):
    root = Path(root); records = files if files is not None else [(p.relative_to(root).as_posix(), str(p)) for p in root.rglob("*") if p.is_file()]
    enabled = module in MODULES
    documents = []
    for rel, _ in records:
        if re.fullmatch(r"qc/[^/]*content_evidence\.json", rel):
            try:
                doc = json.loads(confined(root, rel).read_text())
                if doc.get("schema_version") != EVIDENCE_VERSION or doc.get("module") != module: raise ValueError("bad evidence version/module")
                if not isinstance(doc.get("artifacts"), list) or any(not isinstance(r, dict) for r in doc["artifacts"]): raise ValueError("bad artifact evidence")
                if not isinstance(doc.get("required_variables", []), list) or any(not isinstance(v,str) for v in doc.get("required_variables", [])): raise ValueError("bad variable inventory")
                normalize_var_meta(doc.get("var_meta",{}))
                documents.append(doc)
            except (OSError, ValueError, TypeError, AttributeError): documents.append({})
    if not enabled and not documents: return {"schema_version": VERSION, "module": module, "status": "not_applicable", "artifacts": []}
    context = documents[0] if len(documents) == 1 else {}
    evidence = {}
    for row in context.get("artifacts", []):
        if not isinstance(row.get("path"),str): continue
        if row.get("path") in evidence: evidence[row["path"]] = None
        else: evidence[row.get("path")] = row
    results = []
    for rel, full in records:
        meta = module_output.declared_metadata(rel, module) or {}
        kind = meta.get("kind")
        reader = kind == "figure" or (kind == "table" and rel.endswith(".md"))
        if not reader: continue
        # Only an explicit suite-owned declaration may exclude an artifact.
        # Sidecar or arbitrary producer scope never grants an exclusion.
        if kind == "figure" and meta.get("submission_scope") in ("diagnostic_only", "non_submission"):
            reason = meta.get("exclusion_reason")
            if module == "cpm-pipeline" and meta.get("figure_type") == "rug":
                reason = "Legacy calibration rug contains individual predictions; submission uses calibration_binned."
            if isinstance(reason, str) and reason.strip():
                results.append({"path":rel,"publication_status":"not_applicable","ft_rules":[],"checks":{},
                    "submission_scope":meta["submission_scope"],"submission_eligible":False,
                    "exclusion_reason":reason,"summary":None,"caption":None,"display_csv":None})
                continue
        row = evidence.get(rel)
        if not isinstance(row, dict) or row.get("kind") != kind:
            rules = TABLE_RULES if kind == "table" else FIGURE_RULES
            checks = {r: {"status": "blocked", "detail": "missing or ambiguous producer content evidence"} for r in rules}
            checks["FT-T02" if kind == "table" else "FT-F02"]["detail"] = "missing labels: " + ", ".join(context.get("required_variables", []) or ["producer variable inventory"])
            results.append(artifact_result({"path": rel}, checks))
        else:
            try:
                result=evaluate_artifact(root, row, context)
                if kind == "figure":
                    declared=module_output.resolve_figure_metadata(rel,meta,records)
                    if row.get("figure_type") != declared.get("figure_type"):
                        result["checks"]["FT-F06"]={"status":"blocked","detail":"figure type disagrees with M04 declaration/evidence"}
                        result=artifact_result(row,result["checks"])
                if kind == "figure":
                    result.update(submission_scope=declared.get("submission_scope", "main"),
                        submission_eligible=result['publication_status'] in ('pass','warning'))
                results.append(result)
                if kind == "table" and row.get("display_csv"):
                    confined(root,row["display_csv"])
                    linked=dict(result,path=row["display_csv"],linked_from=rel,summary=None,caption=None)
                    results.append(linked)
            except (ValueError, TypeError, KeyError, IndexError, AttributeError, OSError) as exc:
                rules = TABLE_RULES if kind == "table" else FIGURE_RULES
                results.append(artifact_result({"path":rel},{r:{"status":"blocked","detail":"malformed content evidence: "+type(exc).__name__} for r in rules}))
    linked={r["path"] for r in results}
    for rel, _ in records:
        metadata=module_output.declared_metadata(rel,module) or {}
        if metadata.get("role")=="display_table" and rel.endswith(".csv") and rel not in linked:
            results.append(artifact_result({"path":rel},{r:{"status":"blocked","detail":"display CSV has no checked Markdown counterpart"} for r in TABLE_RULES}))
    status = "blocked" if any(r["publication_status"] == "blocked" for r in results) else "warning" if any(r["publication_status"] == "warning" for r in results) else "pass"
    if not results:
        audit_only = module == "survey-design" and len(documents)==1 and bool(context) and any(
            rel.endswith("_design_audit.json") and (module_output.declared_metadata(rel,module) or {}).get("role")=="design_audit"
            for rel,_ in records)
        status = "not_applicable" if audit_only else "blocked"
    return {"schema_version": VERSION, "module": module, "status": status, "artifacts": results,
        "submission_figures":[r["path"] for r in results if r.get("submission_eligible")],
        "diagnostic_attachments":[r["path"] for r in results if r.get("submission_scope")=="diagnostic_only"],
        "non_submission_figures":[{"path":r["path"],"reason":r["exclusion_reason"]} for r in results if r.get("submission_scope")=="non_submission"]}
