import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys
sys.path.insert(0, "code/muse_tidalhosts")
import numpy as np, pandas as pd
from tidal_lib import HOSTS, cache_path

# err-based SB floor per host visit-set from cached superpixels (no disc viewed)
N = pd.read_csv("work/muse_tidalhosts/results/needed_cells.csv", dtype=str)
rows = []
for h in HOSTS:
    for filt, visit in (("f158", h["f158"]), ("f062", h["f062"])):
        cells = N[(N.host == h["host"]) & (N.filt == filt)].drop_duplicates(["visit", "cell"])
        sbs, sbes = [], []
        for _, r in cells.iterrows():
            cp = cache_path(r.key)
            if not os.path.exists(cp):
                continue
            z = np.load(cp)
            m = (z["finfrac"] > 0.9) & np.isfinite(z["sbe"])
            sbs.append(z["sb"][m][::17]); sbes.append(z["sbe"][m][::17])
        if not sbs:
            rows.append(dict(host=h["host"], filt=filt, visit=visit, ncell=0)); continue
        sb = np.concatenate(sbs); sbe = np.concatenate(sbes)
        med = float(np.median(sb)); mad = float(np.median(np.abs(sb - med)) * 1.4826)
        emed = float(np.median(sbe))
        rows.append(dict(host=h["host"], filt=filt, visit=visit, ncell=len(sbs),
                         sb_median=med, sb_mad_sigma=mad, err_median_superpix=emed,
                         mu_of_errmed=31.4 - 2.5 * np.log10(emed) if emed > 0 else np.nan,
                         mu_5sigma_1sp=31.4 - 2.5 * np.log10(5 * emed) if emed > 0 else np.nan))
R = pd.DataFrame(rows)
R.to_csv("work/muse_tidalhosts/results/calib_err.csv", index=False)
print(R.to_string(index=False))
