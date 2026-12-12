import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, time
sys.path.insert(0, "code/muse_tidalhosts")
import numpy as np, pandas as pd
from tidal_lib import fetch_cell, cache_path

# usage: 01_fetch.py <host|ALL> <filt>   (f158 for primary; f062 only on demand)
host = sys.argv[1]; filt = sys.argv[2]
N = pd.read_csv("work/muse_tidalhosts/results/needed_cells.csv", dtype={"prog": str, "visit": str})
if host != "ALL":
    N = N[N.host == host]
N = N[N.filt == filt].drop_duplicates(["visit", "cell"]).reset_index(drop=True)
print(host, filt, "cells", len(N), flush=True)
for i, r in N.iterrows():
    cp = cache_path(r.key)
    if os.path.exists(cp):
        continue
    t0 = time.time()
    try:
        out = fetch_cell(r.key)
    except Exception as e:
        print("FAIL", r.key, repr(e), flush=True); continue
    np.savez_compressed(cp, **out)
    print(i, r.cell, r.visit, f"{time.time()-t0:.0f}s", flush=True)
print("FETCH DONE", host, filt, flush=True)
