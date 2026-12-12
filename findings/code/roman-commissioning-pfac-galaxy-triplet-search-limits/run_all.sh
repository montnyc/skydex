#!/bin/sh
# muse_triplets rebuild chain from the project root. Frozen rules: work/muse_triplets/RULES.md
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
nice -n 19 ionice -c3 .venv/bin/python -u code/muse_triplets/01_verify.py
nice -n 19 ionice -c3 .venv/bin/python -u code/muse_triplets/02_triplets.py
nice -n 19 ionice -c3 .venv/bin/python -u code/muse_triplets/03_pixel.py
nice -n 19 ionice -c3 .venv/bin/python -u code/muse_triplets/03b_zoom.py
nice -n 19 ionice -c3 .venv/bin/python -u code/muse_triplets/03c_verdicts.py
nice -n 19 ionice -c3 .venv/bin/python -u code/muse_triplets/04_summary.py
nice -n 19 ionice -c3 .venv/bin/python -u code/muse_triplets/05_checks.py
nice -n 19 ionice -c3 .venv/bin/python -u code/muse_triplets/07_figs.py
nice -n 19 ionice -c3 .venv/bin/python -u code/muse_triplets/06_draft.py
