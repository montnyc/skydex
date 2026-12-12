#!/bin/sh
# muse_wdvar pipeline, run from the project root. Every step: 1 worker, load<26 gate
# is the caller's responsibility (see RULES.md); thread vars are set inside each script.
set -e
nice -n 19 ionice -c3 .venv/bin/python code/muse_wdvar/01_build_lc.py
nice -n 19 ionice -c3 .venv/bin/python code/muse_wdvar/02_stats.py
nice -n 19 ionice -c3 .venv/bin/python code/muse_wdvar/03_vet_inject.py
nice -n 19 ionice -c3 .venv/bin/python code/muse_wdvar/04_pixel.py cosmos
nice -n 19 ionice -c3 .venv/bin/python code/muse_wdvar/04_pixel.py kepler
nice -n 19 ionice -c3 .venv/bin/python code/muse_wdvar/05_summary.py
echo "pipeline finished (entry text is written by hand from results/summary.txt; see skydex/muse_wdvar/)"
