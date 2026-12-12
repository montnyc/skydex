"""Diagnostic (not a frozen cut): pixel apertures through the toggling
exposures of rid 819559 (2026-11-06 _0010/_0011/_0012 and 2026-10-14
_0011/_0012) to see whether the deep/normal alternation is in the images.
L2 ranged reads via calio; nothing retained on disk."""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import sys
import numpy as np, pandas as pd
sys.path.insert(0, "./code/muse_pfaceclipse")
import calio

lc = pd.read_parquet("./work/muse_deepvar/results/lightcurves.parquet")
g = lc[lc.rid == 819559]
targets = g[g.exp.isin(["r0108410001001002001_0010", "r0108410001001002001_0011", "r0108410001001002001_0012",
                        "r0108408001001001001_0011", "r0108408001001001001_0012",
                        "r0108409003001002001_0004"])]
rows = []
for r in targets.itertuples():
    key = f"roman/public/1084/L2/{r.exp}_wfi{int(r.det):02d}_{r.filt.lower()}_cal.asdf"
    arr, meta = calio.read_cal(key, names=("data", "dq"), nchunk=4)
    img = arr["data"].astype(float) * meta["njy_per_pix"]
    xi, yi = int(round(r.x_psf)), int(round(r.y_psf)); rad = 4
    box = img[yi-rad:yi+rad+1, xi-rad:xi+rad+1]; big = img[yi-12:yi+13, xi-12:xi+13]
    border = np.concatenate([big[:3].ravel(), big[-3:].ravel(), big[:, :3].ravel(), big[:, -3:].ravel()])
    bg = float(np.median(border)); ap = float(np.sum(box-bg))
    rows.append(dict(exp=r.exp, date=r.date, filt=r.filt, det=int(r.det), mjd=float(r.mjd),
                     cat_flux=float(r.flux), sn=float(r.sn), aper_nJy=ap))
    print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv("./work/muse_pfaceclipse/results/toggle_pixel_check.csv", index=False)
print("DONE02b")
