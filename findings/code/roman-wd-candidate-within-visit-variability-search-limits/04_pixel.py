"""Pixel spot-checks + latent-predecessor test for screen passers.
Rules sec.7 (frozen 2026-12-12 17:35 UTC). calio.py copied read-only from code/muse_ucdvar/
(method of code/transients2/21_latent_check.py). Ranged L2 cal reads; L4 predecessor
catalogues downloaded, read, deleted. Targets: 7 K1 secondary passers (visit 0) +
2 COSMOS ensemble-control passers (ens_93724 primary, ens_223666 secondary).
Outputs: results/{vet_pixel.csv,vet_latent.csv,pixel_log.txt}
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import sys
sys.path.insert(0, "code/muse_wdvar")
sys.path.insert(0, "code")
import numpy as np, pandas as pd
import calio, s3util

ROOT = "."; OUT = f"{ROOT}/work/muse_wdvar/results"
SCR = "work/muse_wdvar/scratch_pix"; os.makedirs(SCR, exist_ok=True)
log = []
def say(s):
    print(s, flush=True); log.append(str(s))

lc = pd.read_parquet(f"{OUT}/lightcurves_corr.parquet")
tg = pd.read_csv(f"{OUT}/targets.csv").set_index("target_id")

K1_PASS = ["kep_Roman J185701.25+455614.0", "kep_Roman J185834.14+460552.2",
           "kep_Roman J192059.92+511523.9", "kep_Roman J192245.93+504553.4",
           "kep_Roman J192540.53+415105.1", "kep_Roman J192734.48+411755.2",
           "kep_Roman J193346.32+411037.1"]
COS_PASS = [("ens_93724", 2), ("ens_223666", 2)]

def prog_of(exp): return str(int(exp[1:6]))

def get_xy_kepler(tid, exp):
    ra, dec = float(tg.loc[tid, "ra"]), float(tg.loc[tid, "dec"])
    t = pd.read_parquet(f"{ROOT}/work/pm/kepler1087/roman/{exp}_f146.parquet",
                        columns=["ra_psf", "dec_psf", "x_psf", "y_psf", "det"])
    t = t[np.isfinite(t.ra_psf.values)]
    d = np.hypot((t.ra_psf.values-ra)*np.cos(np.radians(dec))*3600, (t.dec_psf.values-dec)*3600)
    k = int(np.argmin(d))
    return float(t.x_psf.values[k]), float(t.y_psf.values[k]), int(t.det.values[k]), float(d[k])

# COSMOS x/y from roman_det via master rid + ie
cosexp = pd.read_csv(f"{ROOT}/work/pm/cosmos/exposures.csv")
mast = pd.read_parquet(f"{ROOT}/work/pm/cosmos/roman_master.parquet", columns=["rid", "ra", "dec"])
detc = pd.read_parquet(f"{ROOT}/work/pm/cosmos/roman_det.parquet", columns=["lab", "ie", "det", "x_psf", "y_psf"])
def get_xy_cosmos(tid, exp):
    rid = int(tid.split("_")[1]) if tid.startswith("ens_") else None
    ie = int(cosexp[cosexp.exp == exp].index[0])
    g = detc[(detc.lab == rid) & (detc.ie == ie)]
    if not len(g):
        return np.nan, np.nan, -1, np.nan
    return float(g.x_psf.iloc[0]), float(g.y_psf.iloc[0]), int(g.det.iloc[0]), 0.0

def aperture(exp, det, filt, x, y):
    base = exp.rsplit("_", 1)[0] if exp.rsplit("_", 1)[-1] in ("f062", "f158", "f146") else exp
    key = f"roman/public/{prog_of(exp)}/L2/{base}_wfi{det:02d}_{filt}_cal.asdf"
    arr, meta = calio.read_cal(key, names=("data", "dq"), nchunk=4)
    img = arr["data"].astype(np.float64) * meta["njy_per_pix"]
    xi, yi = int(round(x)), int(round(y)); r = 4
    box = img[yi-r:yi+r+1, xi-r:xi+r+1]
    big = img[yi-12:yi+13, xi-12:xi+13]
    border = np.concatenate([big[:3].ravel(), big[-3:].ravel(), big[:, :3].ravel(), big[:, -3:].ravel()])
    bg = float(np.nanmedian(border))
    # centroid of positive part in box (for bright-vs-quiet offset)
    w = np.clip(np.nan_to_num(box-bg), 0, None)
    if w.sum() > 0:
        yy, xx = np.mgrid[yi-r:yi+r+1, xi-r:xi+r+1]
        cx = float((w*xx).sum()/w.sum()); cy = float((w*yy).sum()/w.sum())
    else:
        cx, cy = np.nan, np.nan
    return float(np.nansum(box-bg)), float(np.nanmax(box-bg)), cx, cy, meta

def exposure_table(prog):
    if prog == "1087":
        foot = pd.read_csv(f"{ROOT}/work/pm/kepler1087/footprint_det.csv")
        e = foot.groupby("exp").agg(mjd=("mjd", "first")).reset_index(); e["filt"] = "f146"
        return e.sort_values("mjd").reset_index(drop=True)
    else:
        e = cosexp.copy(); e["filt"] = e.filt.str.lower()
        return e.sort_values("mjd").reset_index(drop=True)

def latent_check(exp, det, filt, x, y, preds, dev_flux):
    out = []
    est = 0.0
    for back, (pexp, pfilt, pmjd) in enumerate(preds, start=1):
        base = pexp.rsplit("_", 1)[0] if pexp.rsplit("_", 1)[-1] in ("f062", "f158", "f146") else pexp
        fkey = f"roman/public/{prog_of(pexp)}/L4/{base}_wfi{det:02d}_{pfilt}_cat.parquet"
        dest = f"{SCR}/lat_cat.parquet"
        rec = dict(prev_exp=pexp, prev_filt=pfilt, back=back, n6=np.nan, bright_flux_6px=np.nan, status="ok")
        try:
            s3util.get(fkey, dest)
            c = pd.read_parquet(dest)
            xc = "x_psf"; yc = "y_psf"
            d = np.hypot(c[xc].values-x, c[yc].values-y)
            fl = c["psf_flux"].values
            n6 = (d < 6) & np.isfinite(fl)
            rec["n6"] = int(n6.sum())
            if n6.any():
                rec["bright_flux_6px"] = float(np.max(fl[n6]))
        except Exception as e:
            rec["status"] = f"FAILED {type(e).__name__}: {e}"
        finally:
            if os.path.exists(dest):
                os.remove(dest)
        bf = rec["bright_flux_6px"]
        if np.isfinite(bf):
            est += (1.2e-4*bf) * (1.0 if back == 1 else 0.19)
        rec["est_latent_total_so_far"] = est
        rec["dev_flux"] = dev_flux
        rec["latent_frac_of_dev"] = est/abs(dev_flux) if dev_flux and np.isfinite(dev_flux) and dev_flux != 0 else np.nan
        out.append(rec)
    return out

pix_rows, lat_rows = [], []
ONLY = sys.argv[1] if len(sys.argv) > 1 else "all"
OUTSUFFIX = "" if ONLY == "all" else f"_{ONLY}"
jobs = []
if ONLY in ("all", "kepler"):
    for tid in K1_PASS:
        g = lc[(lc.target_id == tid) & (lc.visit == 0)].sort_values("mjd")
        jobs.append((tid, g, "kepler"))
if ONLY in ("all", "cosmos"):
    for tid, vis in COS_PASS:
        g = lc[(lc.target_id == tid) & (lc.visit == vis)].sort_values("mjd")
        jobs.append((tid, g, "cosmos"))

for tid, g, kind in jobs:
    prog = "1087" if kind == "kepler" else "1049"
    etab = exposure_table(prog)
    etab["k"] = np.arange(len(etab))
    med_flux = float(np.median(g.flux_c.values))
    say(f"PIXEL {tid} kind={kind} n={len(g)} med_flux_c={med_flux:.0f}")
    aper_list = []
    for _, r in g.iterrows():
        if kind == "kepler":
            x, y, det, dsep = get_xy_kepler(tid, r.exp)
        else:
            x, y, det, dsep = get_xy_cosmos(tid, r.exp)
        try:
            ap, pk, cx, cy, meta = aperture(r.exp, int(det), str(r.filt), x, y)
        except Exception as e:
            say(f"  {r.exp} {r.filt} det{det} PIXEL FAILED {type(e).__name__}: {e}")
            ap, pk, cx, cy = np.nan, np.nan, np.nan, np.nan
        rec = dict(target_id=tid, tier=tg.loc[tid, "tier"], kind=kind, visit=int(r.visit), filt=r.filt,
                   exp=r.exp, mjd=float(r.mjd), det=int(det), x=x, y=y, match_sep_arcsec=dsep,
                   cat_flux=float(r.flux_c), pixel_aper=float(ap), pixel_peak=float(pk),
                   cent_x=cx, cent_y=cy)
        pix_rows.append(rec); aper_list.append(rec)
        say(f"  {r.exp} {r.filt} det{det} x={x:.1f} y={y:.1f} cat_c={r.flux_c:.0f} aper={ap:.0f} peak={pk:.0f}")
        # latent: most-deviant points only (all points here are <=8 per job by construction except cosmos 8)
        mm = etab[etab.exp == r.exp]
        if len(mm):
            k = int(mm.k.iloc[0]); preds = []
            for back in (1, 2):
                if k-back >= 0:
                    p = etab.iloc[k-back]; preds.append((str(p.exp), str(p.filt), float(p.mjd)))
            dev = float(r.flux_c - med_flux)
            for lo in latent_check(r.exp, int(det), str(r.filt), x, y, preds, dev):
                lo.update(target_id=tid, exp=r.exp); lat_rows.append(lo)
                say(f"    latent back={lo['back']} prev={lo['prev_exp']}: n6={lo['n6']} bright6={lo['bright_flux_6px']} "
                    f"frac_of_dev={lo['latent_frac_of_dev']} {lo['status']}")
    # summary comparison for this job: catalogue fractional change vs pixel
    cats = np.array([a["cat_flux"] for a in aper_list]); apers = np.array([a["pixel_aper"] for a in aper_list])
    if len(cats) >= 2 and np.all(np.isfinite(apers)):
        imax, imin = int(np.argmax(cats)), int(np.argmin(cats))
        cat_frac = (cats[imax]-cats[imin])/cats[imin] if cats[imin] > 0 else np.nan
        pix_frac = (apers[imax]-apers[imin])/apers[imin] if apers[imin] > 0 else np.nan
        say(f"  SUMMARY {tid}: cat frac change (max-min)/min={cat_frac:.3f} pixel aper frac={pix_frac:.3f} "
            f"ratio_pix/cat={pix_frac/cat_frac if cat_frac else np.nan:.3f}")

pd.DataFrame(pix_rows).to_csv(f"{OUT}/vet_pixel{OUTSUFFIX}.csv", index=False)
pd.DataFrame(lat_rows).to_csv(f"{OUT}/vet_latent{OUTSUFFIX}.csv", index=False)
with open(f"{OUT}/pixel_log{OUTSUFFIX}.txt", "w") as f:
    f.write("\n".join(log) + "\n")
say("DONE04")
