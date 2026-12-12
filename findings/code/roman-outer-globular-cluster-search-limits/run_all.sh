#!/bin/sh
# muse_gc_outer pipeline, in order. Run from the project root.
# RULES.md (work/muse_gc_outer/) was frozen 2026-12-12 before outer counts.
# Reads cached L3 sky-cell L4 catalogues in work/highz/cat/<prog>/ and the
# parent muse_gc injection summary (read-only); rebuilds extended matched
# samples (450-kpc build radius) into work/muse_gc_outer/sample/.
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PY=.venv/bin/python
nice -n 19 ionice -c3 $PY code/muse_gc_outer/01_build_outer.py
nice -n 19 ionice -c3 $PY code/muse_gc_outer/02_analyse_outer.py
nice -n 19 ionice -c3 $PY code/muse_gc_outer/03_limits_fig.py
nice -n 19 ionice -c3 $PY code/muse_gc_outer/04_make_draft.py
