"""Multi-epoch / variability record for pixel-passed candidates (RULES: epochs used).
Per candidate, from the cached cat copies: every catalogue row within 4.5 px in
any visit/filter -> per-visit aper02 fluxes with meta MJD. Per filter: n visit
dates, date range, weighted-mean constancy chi2. Latent applicability: single-date
candidates flagged for the predecessor-exposure test (code/transients2/21_latent_check.py
adaptation, script 06 if needed); multi-date candidates listed as such.
usage: 05_epochs.py [pixel_passed.csv|candidates.csv]
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, glob, numpy as np, pandas as pd
from scipy.stats import chi2 as chi2dist

inp = sys.argv[1] if len(sys.argv) > 1 else "work/muse_bluecompact/pixel_passed.csv"
if not os.path.exists(inp):
    inp = "work/muse_bluecompact/candidates.csv"; print("using", inp)
C = pd.read_csv(inp, dtype={"prog": str})
metas = {}
def meta_mjd(prog):
    if prog not in metas:
        m = pd.concat([pd.read_csv(f, dtype={"visit": str}) for f in glob.glob(f"work/highz/cat/{prog}/meta_*.csv")],
                      ignore_index=True).drop_duplicates(["cell", "visit", "filt"])
        m["mjd"] = pd.to_datetime(m.t_mean).map(lambda t: t.to_julian_date() - 2400000.5)
        metas[prog] = {(r.cell, r.visit, r.filt): r.mjd for r in m.itertuples()}
    return metas[prog]

rows = []
for i, cand in C.iterrows():
    prog, cell, x, y = str(cand.prog), cand.cell, float(cand.x), float(cand.y)
    cid = f"{prog}_{cell}_{i}"
    D = pd.read_parquet(f"work/highz/cat/{prog}/{cell}.parquet")
    D["visit"] = D.visit.astype(str); D["filt"] = D.filt.astype(str)
    near = D[np.hypot(D.x_centroid - x, D.y_centroid - y) <= 4.5].copy()
    mj = meta_mjd(prog)
    near["mjd"] = [mj.get((cell, v, f), np.nan) for v, f in zip(near.visit, near.filt)]
    near["sn"] = near.aper02_flux / near.aper02_flux_err
    dates_all = sorted(set(np.floor(near.mjd.dropna()).astype(int))) if len(near) else []
    rec = dict(cid=cid, prog=prog, cell=cell, n_rows=len(near), distinct_dates=len(dates_all),
               dates_mjd=";".join(str(d) for d in dates_all))
    for filt in ["f158", "f184", "f129", "f106", "f087", "f062"]:
        g = near[near.filt == filt]
        if not len(g):
            continue
        f = g.aper02_flux.to_numpy("f8"); e = g.aper02_flux_err.to_numpy("f8")
        ok = np.isfinite(f) & np.isfinite(e) & (e > 0)
        f, e = f[ok], e[ok]
        if len(f) >= 2:
            w = 1 / e**2; mean = np.sum(w * f) / np.sum(w)
            chi = float(np.sum(((f - mean) / e) ** 2)); dof = len(f) - 1
            rec[f"{filt}_nvis"] = len(f); rec[f"{filt}_chi2"] = chi
            rec[f"{filt}_p_const"] = float(chi2dist.sf(chi, dof)) if dof > 0 else np.nan
            rec[f"{filt}_fracscatter"] = float(np.std(f) / abs(mean)) if mean != 0 else np.nan
        rec[f"{filt}_ndates"] = int(g.mjd.nunique())
    rec["single_date"] = bool(len(dates_all) <= 1)
    rows.append(rec)
    print(cid, "dates", dates_all, "single_date", rec["single_date"], flush=True)
    near.to_csv(f"work/muse_bluecompact/epochs_{cid}.csv", index=False, columns=[c for c in ["visit","filt","mjd","aper02_flux","aper02_flux_err","sn","x_centroid","y_centroid"] if c in near])

pd.DataFrame(rows).to_csv("work/muse_bluecompact/epochs_summary.csv", index=False)
print(pd.DataFrame(rows).to_string() if rows else "none")
