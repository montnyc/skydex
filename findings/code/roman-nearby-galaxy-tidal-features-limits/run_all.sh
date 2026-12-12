#!/bin/sh
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
.venv/bin/python code/muse_tidalhosts/00_setup.py
.venv/bin/python code/muse_tidalhosts/00b_needed.py
.venv/bin/python code/muse_tidalhosts/01_fetch.py ALL f158
.venv/bin/python code/muse_tidalhosts/03_calib.py
.venv/bin/python code/muse_tidalhosts/02_render.py ALL f158
.venv/bin/python code/muse_tidalhosts/04_simbad_skydex.py work/muse_tidalhosts/hosts_simbad.csv 300
.venv/bin/python code/muse_tidalhosts/05_inject.py
.venv/bin/python code/muse_tidalhosts/07_quant.py
