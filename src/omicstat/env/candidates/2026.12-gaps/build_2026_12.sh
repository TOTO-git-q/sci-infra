#!/usr/bin/env bash
# Build the 2026.12 gap images next to the sealed ones. Nothing is overwritten and no repository file is written.
#   bash env/candidates/2026.12-gaps/build_2026_12.sh [all|r|py]
# Needs docker and internet. Reads every pin from env/r-env.json, env/py/py-env.json and the lock files in this folder.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../../.." && pwd)"
WHAT="${1:-all}"
case "$WHAT" in all|r|py) ;; *) echo "usage: build_2026_12.sh [all|r|py]" >&2; exit 2 ;; esac

R_BASE="omicstat-r:2026.10.4"
PY_BASE="omicstat-py:2026.09.1"
R_TAG="omicstat-r:2026.12-gaps"
PY_TAG="omicstat-py:2026.12-gaps"

py_cfg() { python3 -c "import json,sys; print(json.load(open('$ROOT/env/py/py-env.json'))[sys.argv[1]])" "$1"; }

need_base() { # <tag> <expected-id-file>
  local id want
  id="$(docker image inspect "$1" --format '{{.Id}}')" || { echo "OS_ENV_BASE_MISSING: $1 is not present locally" >&2; exit 1; }
  want="$(tr -d '[:space:]' < "$2")"
  if [ "$id" != "$want" ]; then
    echo "OS_ENV_BASE_MISMATCH: $1 is $id, $2 records $want" >&2
    exit 1
  fi
}
refuse_existing() { # <tag>
  if docker image inspect "$1" >/dev/null 2>&1; then
    echo "OS_ENV_TAG_EXISTS: refusing to overwrite $1" >&2
    exit 1
  fi
}

if [ "$WHAT" = all ] || [ "$WHAT" = r ]; then
  need_base "$R_BASE" "$ROOT/env/image_id.txt"
  refuse_existing "$R_TAG"
  docker build -f "$HERE/Dockerfile.r-2026.12" \
    --build-arg BASE_IMAGE="$R_BASE" \
    -t "$R_TAG" "$ROOT"
  echo "built $R_TAG ($(docker image inspect "$R_TAG" --format '{{.Id}}'))"
fi

if [ "$WHAT" = all ] || [ "$WHAT" = py ]; then
  need_base "$PY_BASE" "$ROOT/env/py/image_id.txt"
  refuse_existing "$PY_TAG"
  docker build -f "$HERE/Dockerfile.py-2026.12" \
    --build-arg BASE_IMAGE="$PY_BASE" \
    --build-arg PYPI_INDEX="$(py_cfg pypi_index)" \
    -t "$PY_TAG" "$ROOT"
  echo "built $PY_TAG ($(docker image inspect "$PY_TAG" --format '{{.Id}}'))"
fi

echo "next: bash env/candidates/2026.12-gaps/verify_2026_12.sh $WHAT"
