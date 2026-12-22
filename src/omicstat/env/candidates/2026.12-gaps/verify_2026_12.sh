#!/usr/bin/env bash
# Verify the 2026.12 gap images after build_2026_12.sh. Read-only: runs containers, writes nothing to the repository.
#   bash env/candidates/2026.12-gaps/verify_2026_12.sh [all|r|py] [--smoke]
# Without --smoke: lock comparison, package loading, compiler absence. With --smoke the four module smoke tests
# also run inside the R image (the checkout is mounted read-only).
set -uo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../../.." && pwd)"
WHAT="${1:-all}"
SMOKE=0
for arg in "$@"; do [ "$arg" = "--smoke" ] && SMOKE=1; done
case "$WHAT" in all|r|py|--smoke) ;; *) echo "usage: verify_2026_12.sh [all|r|py] [--smoke]" >&2; exit 2 ;; esac
[ "$WHAT" = "--smoke" ] && WHAT=all

R_TAG="omicstat-r:2026.12-gaps"
PY_TAG="omicstat-py:2026.12-gaps"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
FAILED=0
step() { # <label> <command...>
  local label="$1"; shift
  if "$@"; then echo "PASS $label"; else echo "FAIL $label"; FAILED=1; fi
}

if [ "$WHAT" = all ] || [ "$WHAT" = r ]; then
  docker run --rm "$R_TAG" cat /opt/omicstat/pkg_lock.csv > "$TMP/r_lock.csv"
  step "R lock: sealed packages unchanged, additions equal r_addons_lock.csv" \
    python3 "$HERE/compare_locks.py" r "$ROOT/env/pkg_lock.csv" "$TMP/r_lock.csv" "$HERE/r_addons_lock.csv"
  step "R packages load" docker run --rm "$R_TAG" Rscript -e \
    'for (p in c("scDblFinder","celda","SoupX","ChIPseeker","DiffBind","Signac","TxDb.Hsapiens.UCSC.hg38.knownGene","TxDb.Mmusculus.UCSC.mm10.knownGene","spacexr","xgboost","GenomeInfoDb")) suppressMessages(library(p, character.only = TRUE)); cat("loaded 11 roots\n")'
  if [ "$SMOKE" = 1 ]; then
    for m in scdblfinder-doublets decontx-ambient chipseeker-chromatin spatial-deconv; do
      step "smoke $m" docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$ROOT":/omicstat:ro -w /omicstat \
        "$R_TAG" Rscript "skills/$m/tests/run_smoke_test.R"
    done
  fi
fi

if [ "$WHAT" = all ] || [ "$WHAT" = py ]; then
  docker run --rm "$PY_TAG" cat /opt/omicstat/py_installed.csv > "$TMP/py_installed.csv"
  step "py lock: sealed distributions unchanged, additions equal py_addons_lock.txt" \
    python3 "$HERE/compare_locks.py" py "$ROOT/env/py/py_installed.csv" "$TMP/py_installed.csv" "$ROOT/env/py_lock.txt" "$HERE/py_addons_lock.txt"
  step "py pip check" docker run --rm "$PY_TAG" python -m pip check
  step "py target versions" docker run --rm "$PY_TAG" python -c \
    'import importlib.metadata as m; want={"scrublet":"0.2.3","macs3":"3.0.4","deeptools":"4.0.0","squidpy":"1.8.3","celltypist":"1.7.1","decoupler":"2.2.0","liana":"1.8.0"}; bad={k:m.version(k) for k,v in want.items() if m.version(k)!=v}; assert not bad, bad'
  step "py compiled packages import" docker run --rm "$PY_TAG" python -c \
    'import annoy, cykhash, deeptoolsintervals, MACS3, pims, scrublet, celltypist, decoupler'
  step "py image has no compiler" docker run --rm "$PY_TAG" sh -c '! command -v gcc && ! command -v cc && ! command -v g++'
fi

if [ "$FAILED" = 0 ]; then echo "ALL CHECKS PASSED"; else echo "SOME CHECKS FAILED"; fi
exit "$FAILED"
