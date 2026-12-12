#!/bin/bash
# muse_bluecompact pipeline (see work/muse_bluecompact/RULES.md, frozen 2026-12-12 17:26 UTC)
# Run from project root. Max 2 computing workers; gate: launch only while load<26
# (re-checked before each launch below).
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PY=".venv/bin/python"
gate() { L=$(cut -d' ' -f1 /proc/loadavg); echo "load $L before $1"; }
for p in 1062 1084 1049; do
  gate build_$p
  nice -n 19 ionice -c3 $PY -u code/muse_bluecompact/01_build.py $p
done
gate select
nice -n 19 ionice -c3 $PY -u code/muse_bluecompact/02_select.py
# pixel verification (04) on ALL primary-tier passers, then epochs (05),
# then known-object checks (03, SIMBAD/NED TAP with must-return controls;
# Skydex via code/skydex/match.py; DESI PFAC on-disk list via 03b_desi.py if present):
gate pixel
nice -n 19 ionice -c3 $PY -u code/muse_bluecompact/04_pixel.py
nice -n 19 ionice -c3 $PY -u code/muse_bluecompact/05_epochs.py
nice -n 19 ionice -c3 $PY -u code/muse_bluecompact/03_known.py
nice -n 19 ionice -c3 $PY -u code/muse_bluecompact/03b_desi_skydex.py
nice -n 19 ionice -c3 $PY -u code/muse_bluecompact/06_bundle.py
nice -n 19 ionice -c3 $PY -u code/muse_bluecompact/07_figures.py
nice -n 19 ionice -c3 $PY -u code/muse_bluecompact/08_make_entry.py
