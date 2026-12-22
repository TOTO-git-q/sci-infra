"""Settings under <root>/config/ (values chosen by the lead; code only reads them)."""
from __future__ import annotations

import json
from pathlib import Path


def load(root, name: str) -> dict:
    """<root>/config/<name>.json: name is a library ("omics", "vaccine", "clinical") or "extract"."""
    return json.loads((Path(root) / "config" / f"{name}.json").read_text(encoding="utf-8"))
