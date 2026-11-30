#!/usr/bin/env bash
# Re-verify every claimed state and invariant.  Usage:
#   ./run_all.sh            fast default suite (about 15 min on 4 cores)
#   ./run_all.sh --full     full suite (all dense checks, all regenerations; hours)
# Options (environment): PYTHON (default: python3 on PATH, e.g. an activated venv),
#   MP_WORKERS (default 4), MP_NO_FETCH=1 (do not try to download Kitamura's Data.lean).
# Results: results/<check>.json (fast) or results/<check>_full.json, and results/summary[_full].json.
set -u
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
FULL=""
CHECKS="integrity certificates reproduce dense_ame lu_invariants tangent_screen families dense_families free_edges"
for arg in "$@"; do
  case "$arg" in
    --full) FULL="--full" ;;
    --only=*) CHECKS="${arg#--only=}"; CHECKS="${CHECKS//,/ }" ;;
    -h|--help) sed -n '2,7p' "$0"; exit 0 ;;
    *) echo "unknown option $arg" >&2; exit 2 ;;
  esac
done
export PYTHONPATH="$PWD/code${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export MP_WORKERS=${MP_WORKERS:-4}

if [ ! -f data/reference/kitamura/Data.lean ] && [ "${MP_NO_FETCH:-0}" != "1" ]; then
  echo "== fetching Kitamura's Data.lean (comparisons report NOT RUN if this fails)"
  "$PY" data/reference/fetch_kitamura.py || echo "   fetch failed: Kitamura comparisons will be NOT RUN"
fi

status=0
start=$(date +%s)
for c in $CHECKS; do
  echo "== $c ${FULL}"
  t0=$(date +%s)
  "$PY" -m "mixed_phase.checks.$c" $FULL || status=1
  echo "   wall time $(( $(date +%s) - t0 )) s"
done
"$PY" -m mixed_phase.checks.summary $FULL --wall $(( $(date +%s) - start )) || status=1
exit $status
