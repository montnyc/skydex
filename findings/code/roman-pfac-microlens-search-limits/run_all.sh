#!/bin/bash
# muse_microlens run_all: 1 worker at a time, load<27 gate before each launch.
set -e
cd .
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
gate(){ L=$(cut -d' ' -f1 /proc/loadavg); echo "load1=$L"; awk -v l="$L" 'BEGIN{exit !(l<27)}' || { echo "load gate closed ($L)"; exit 1; }; }
run(){ gate; nice -n 19 ionice -c3 .venv/bin/python "code/muse_microlens/$1.py" $2; }
run 01_microlens real
run 01_microlens scramble
run 01_microlens inverted
run 01_microlens inject
run 02_vet ""
run 02b_centroid ""
run 03_figures_summary ""
run 04_catalogues ""
run 04b_vsxfix ""
run 05_make_entry ""
