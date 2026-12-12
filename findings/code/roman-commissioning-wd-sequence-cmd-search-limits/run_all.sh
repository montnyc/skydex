#!/bin/sh
# muse_wdseq pipeline, run from the project root. Every step: 1 worker, load<27 gate
# is the caller's responsibility (see RULES.md); thread vars are set inside each script.
set -e
nice -n 19 ionice -c3 .venv/bin/python code/muse_wdseq/01_inventory.py
nice -n 19 ionice -c3 .venv/bin/python code/muse_wdseq/02_calib_explore.py
nice -n 19 ionice -c3 .venv/bin/python code/muse_wdseq/03_gaia_calib.py
nice -n 19 ionice -c3 .venv/bin/python code/muse_wdseq/03b_gaia_strict.py
nice -n 19 ionice -c3 .venv/bin/python code/muse_wdseq/04_select.py
nice -n 19 ionice -c3 .venv/bin/python code/muse_wdseq/06_gaia_skydex.py
nice -n 19 ionice -c3 .venv/bin/python code/muse_wdseq/07_pixel.py 1062
nice -n 19 ionice -c3 .venv/bin/python code/muse_wdseq/07_pixel.py 1084
nice -n 19 ionice -c3 .venv/bin/python code/muse_wdseq/08_simbad.py
nice -n 19 ionice -c3 .venv/bin/python code/muse_wdseq/09_summary.py
nice -n 19 ionice -c3 .venv/bin/python code/muse_wdseq/09b_pm_compare.py
nice -n 19 ionice -c3 .venv/bin/python code/muse_wdseq/10_make_tables.py
echo "pipeline finished (entry text is in skydex/muse_wdseq/)"
