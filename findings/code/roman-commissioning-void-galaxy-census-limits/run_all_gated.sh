#!/bin/bash
# Gated launcher: one worker at a time; re-check 1-min load before EACH step.
# Start step only if load <27; launch nothing at >=32; wait via background polling here.
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PY=.venv/bin/python
gate() {
  while :; do
    L=$(cut -d" " -f1 /proc/loadavg)
    OK=$(awk -v l="$L" "BEGIN{print (l<27)?1:0}")
    if [ "$OK" = "1" ]; then echo "gate open load=$L $(date -u +%H:%M:%S)" >> work/muse_voids/chain.log; return 0; fi
    echo "gate closed load=$L waiting $(date -u +%H:%M:%S)" >> work/muse_voids/chain.log
    sleep 30
  done
}
runstep() { echo "STEP: $*" >> work/muse_voids/chain.log; gate; nice -n 19 ionice -c3 $PY "$@" >> work/muse_voids/chain.log 2>&1; }
for prog in 1049 1062 1084; do runstep code/muse_voids/01_census.py $prog; done
for prog in 1049 1062 1084; do runstep code/muse_voids/02_controls.py $prog; done
runstep code/muse_voids/03_figs.py
runstep code/muse_voids/04_pixel.py
runstep code/muse_voids/05_checks.py
runstep code/muse_voids/06_summary.py
runstep code/muse_voids/07_draft.py
echo "ALL DONE" >> work/muse_voids/chain.log
