"""Merged multi-filter sample per program from cached L3/L4 catalogues.
Reads work/highz/cat/<prog>/ directly, read-only (never written). Identical
linking/stacking to redcompact 01_build.py (method precedent). Per cell: seeds aper02 S/N>=5 linked FoF at
3 px (shared cell pixel grid), >=100 px from edge. Per filter: stacked aper02
flux/error over catalogue detections within 4.5 px, medians of sharpness/r50/
fwhm/is_extended/psf_flags, detection counts, covering-visit counts (density
proxy as in highz 04_master.py), first/last detection MJD, distinct det dates.
usage: 01_build.py <prog>
output: work/muse_bluecompact/sample_<prog>.parquet
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, glob, numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

prog = sys.argv[1]
CAT = f"work/highz/cat/{prog}"
ORDER = ["f062", "f087", "f106", "f129", "f158", "f184", "f213"]
SEED_SN, LINK, MATCH, EDGE = 5.0, 3.0, 4.5, 100

meta = pd.concat([pd.read_csv(f, dtype={"visit": str}) for f in glob.glob(f"{CAT}/meta_*.csv")],
                 ignore_index=True).drop_duplicates(["cell", "visit", "filt"])
meta["mjd"] = pd.to_datetime(meta.t_mean).map(lambda t: t.to_julian_date() - 2400000.5)
mjd = {(r.cell, r.visit, r.filt): r.mjd for r in meta.itertuples()}

files = sorted(glob.glob(f"{CAT}/*.parquet"))
print(prog, len(files), "cells", flush=True)
out = []
for ic, fn in enumerate(files):
    cell = os.path.basename(fn)[:-8]
    D = pd.read_parquet(fn)
    D["visit"] = D.visit.astype(str); D["filt"] = D.filt.astype(str)
    D = D[np.isfinite(D.x_centroid) & np.isfinite(D.y_centroid)].reset_index(drop=True)
    if not len(D):
        continue
    D["sn2"] = D.aper02_flux / D.aper02_flux_err
    seed = D[D.filt.isin(ORDER) & (D.sn2 >= SEED_SN) & (D.x_centroid >= EDGE) &
             (D.x_centroid < 5000 - EDGE) & (D.y_centroid >= EDGE) & (D.y_centroid < 5000 - EDGE)]
    if len(seed) < 1:
        continue
    xy = seed[["x_centroid", "y_centroid"]].to_numpy("f8")
    pr = cKDTree(xy).query_pairs(LINK, output_type="ndarray")
    n = len(xy); nc, lab = connected_components(
        coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(n, n)), directed=False)
    w = np.clip(seed.sn2.to_numpy("f8"), 1, 50) ** 2
    sw = np.bincount(lab, w, nc)
    mx = np.bincount(lab, w * xy[:, 0], nc) / sw; my = np.bincount(lab, w * xy[:, 1], nc) / sw
    mra = np.bincount(lab, w * seed.ra.to_numpy("f8"), nc) / sw
    mdec = np.bincount(lab, w * seed.dec.to_numpy("f8"), nc) / sw
    M = pd.DataFrame(dict(prog=prog, cell=cell, x=mx.astype("f4"), y=my.astype("f4"),
                          ra=mra.astype("f8"), dec=mdec.astype("f8"),
                          nseed=np.bincount(lab, minlength=nc).astype("i2")))
    mxy = np.c_[mx, my]
    rows = []  # matched detections
    ncov = {f: np.zeros(nc, "i2") for f in ORDER}
    for (visit, filt), g in D.groupby(["visit", "filt"], sort=False):
        if filt not in ORDER or len(g) < 3:
            continue
        gxy = g[["x_centroid", "y_centroid"]].to_numpy("f8"); tr = cKDTree(gxy)
        rcov = float(np.clip(np.sqrt(8 * 2.5e7 / (np.pi * len(g))), 6 / 0.055, 20 / 0.055))
        if filt in ncov:
            ncov[filt] += tr.query_ball_point(mxy, rcov, return_length=True) >= 2
        d, i = tr.query(mxy, distance_upper_bound=MATCH)
        ok = np.isfinite(d); j = i[ok]; idx = np.where(ok)[0]
        if not len(idx):
            continue
        gg = g.iloc[j]
        rows.append(pd.DataFrame(dict(src=idx, filt=filt, visit=visit,
                                      mjd=mjd.get((cell, visit, filt), np.nan),
                                      f2=gg.aper02_flux.to_numpy("f8"), e2=gg.aper02_flux_err.to_numpy("f8"),
                                      sharp=gg.sharpness.to_numpy("f8"), r50=gg.fluxfrac_radius_50.to_numpy("f8"),
                                      fwhm=gg.fwhm.to_numpy("f8"), ext=gg.is_extended.to_numpy("f8"),
                                      psff=gg.psf_flags.to_numpy("f8"),
                                      ra=gg.ra.to_numpy("f8"), dec=gg.dec.to_numpy("f8"))))
    if rows:
        R = pd.concat(rows, ignore_index=True)
        R = R[np.isfinite(R.f2) & np.isfinite(R.e2) & (R.e2 > 0)]
        R["sn"] = R.f2 / R.e2
        for filt, g in R.groupby("filt", sort=False):
            if filt not in ORDER:
                continue
            ga = g.groupby("src")
            wt = 1.0 / g.e2.to_numpy("f8") ** 2
            swg = np.bincount(g.src.to_numpy(), wt, minlength=nc)
            sfg = np.bincount(g.src.to_numpy(), wt * g.f2.to_numpy("f8"), minlength=nc)
            with np.errstate(divide="ignore", invalid="ignore"):
                fl = np.where(swg > 0, sfg / np.where(swg > 0, swg, 1), np.nan)
                er = np.where(swg > 0, 1 / np.sqrt(np.where(swg > 0, swg, 1)), np.nan)
            M[f"f_{filt}"] = fl.astype("f4"); M[f"e_{filt}"] = er.astype("f4")
            M[f"ndet_{filt}"] = ga.size().reindex(range(nc), fill_value=0).to_numpy("i2")
            M[f"nsn5_{filt}"] = g[g.sn >= 5].groupby("src").size().reindex(range(nc), fill_value=0).to_numpy("i2")
            M[f"ncov_{filt}"] = ncov[filt]
            for nm, col in [("sharp", "sharp"), ("r50", "r50"), ("fwhm", "fwhm"), ("ext", "ext"), ("psff", "psff")]:
                M[f"{nm}_{filt}"] = ga[col].median().reindex(range(nc)).to_numpy("f4")
            M[f"t0_{filt}"] = ga["mjd"].min().reindex(range(nc)).to_numpy("f4")
            M[f"t1_{filt}"] = ga["mjd"].max().reindex(range(nc)).to_numpy("f4")
            M[f"ndates_{filt}"] = ga["mjd"].nunique().reindex(range(nc), fill_value=0).to_numpy("i2")
    # nearest neighbour (arcsec) among stacked sources in cell
    if nc > 1:
        cosd = np.cos(np.deg2rad(mdec))
        pts = np.c_[mra * cosd, mdec] * 3600.0
        dd, _ = cKDTree(pts).query(pts, k=2)
        M["nn_arcsec"] = dd[:, 1].astype("f4")
    else:
        M["nn_arcsec"] = np.nan
    out.append(M)
    if ic % 50 == 0:
        print(ic, len(files), cell, len(M), flush=True)

A = pd.concat(out, ignore_index=True)
# distance to nearest bright (m158<=18.5) source in same cell
A["brightdist_arcsec"] = np.nan
if "f_f158" in A:
    m158 = 31.4 - 2.5 * np.log10(np.where(A.f_f158.to_numpy("f8") > 0, A.f_f158.to_numpy("f8"), np.nan) / 0.62)
    A["_m158"] = m158
    bd = np.full(len(A), np.nan)
    for cell, idx in A.groupby("cell").groups.items():
        idx = np.array(idx)
        sub = A.iloc[idx]
        cosd = np.cos(np.deg2rad(sub.dec.to_numpy("f8")))
        pts = np.c_[sub.ra.to_numpy("f8") * cosd, sub.dec.to_numpy("f8")] * 3600.0
        bright = sub._m158.to_numpy("f8") <= 18.5
        if bright.sum() == 0:
            continue
        tr = cKDTree(pts[bright])
        d, _ = tr.query(pts)
        # distance to self if bright: query found itself at 0; acceptable (bright sources fail R4 anyway via distance 0 to a <=18.5 source = themselves excluded later by mag range)
        bd[idx] = d
    A["brightdist_arcsec"] = bd.astype("f4")
    A = A.drop(columns=["_m158"])
A.to_parquet(f"work/muse_bluecompact/sample_{prog}.parquet", index=False)
print("done", prog, len(A), "sources")
