#!/bin/bash
# muse_voids pipeline (RULES.md frozen 2026-12-12 before any density map).
# Run gated: 1-min load <27 checked before EACH worker (this task brief), cap 1 worker,
# nice -n 19 ionice -c3, single-threaded env set before numpy import. Use run_all_gated.sh.
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PY=.venv/bin/python
for prog in 1049 1062 1084; do $PY code/muse_voids/01_census.py $prog; done
for prog in 1049 1062 1084; do $PY code/muse_voids/02_controls.py $prog; done
$PY code/muse_voids/03_figs.py
$PY code/muse_voids/04_pixel.py
$PY code/muse_voids/05_checks.py
$PY code/muse_voids/06_summary.py
$PY code/muse_voids/07_draft.py
