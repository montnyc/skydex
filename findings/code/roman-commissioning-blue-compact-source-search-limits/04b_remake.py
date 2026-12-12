"""Pixel verification (RULES P1-P5, bluecompact extended version) of ALL primary-tier passers in L3 cutouts.
L3 data blocks are range-read in memory via code/highz/l3io.py (read-only import);
no coadd file is retained. Axis order verified per program on the brightest
catalogue source in the cell/visit. Outputs cutout PNGs + pixel_verdicts.csv +
per-visit fluxes for the multi-epoch/variability note are in 05_*
usage: 04_pixel.py [candidates.csv]
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, glob, numpy as np, pandas as pd
sys.path.insert(0, "code/highz")
import l3io
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

inp = sys.argv[1] if len(sys.argv) > 1 else "work/muse_bluecompact/candidates.csv"
C = pd.read_csv(inp, dtype={"prog": str})
os.makedirs("work/muse_bluecompact/cutouts2", exist_ok=True)
PX = 0.055
metas = {}
def meta(prog):
    if prog not in metas:
        m = pd.concat([pd.read_csv(f, dtype={"visit": str}) for f in glob.glob(f"work/highz/cat/{prog}/meta_*.csv")],
                      ignore_index=True).drop_duplicates(["cell", "visit", "filt"])
        m["ckey"] = m.key.str.replace("/L4/", "/L3/", regex=False).str.replace("_cat.parquet", "_coadd.asdf", regex=False)
        metas[prog] = {(r.cell, r.visit, r.filt): r.ckey for r in m.itertuples()}
        metas[prog + "_t"] = {(r.cell, r.visit, r.filt): r.t_mean for r in m.itertuples()}
    return metas[prog]

def load_cat(prog, cell):
    return pd.read_parquet(f"work/highz/cat/{prog}/{cell}.parquet")

def peak_offset(arr, x, y, swap):
    """arr indexed [y,x] if not swap else [x,y]. Return (peak_is_at_expected, offset_px) using brightest pixel in 21x21 box."""
    h = 10
    xi, yi = int(round(x)), int(round(y))
    sub = arr[yi - h:yi + h + 1, xi - h:xi + h + 1] if not swap else arr[xi - h:xi + h + 1, yi - h:yi + h + 1]
    if sub.size == 0 or not np.isfinite(sub).any():
        return False, np.inf
    j = np.nanargmax(sub)
    dy, dx = np.unravel_index(j, sub.shape)
    return True, float(np.hypot(dx - h, dy - h))

def measure(arr2d, x, y):
    """arr2d already oriented [y,x]. Aperture sums (sky = median of 25-40px annulus)."""
    xi, yi = int(round(x)), int(round(y))
    R = 45
    sub = arr2d[yi - R:yi + R + 1, xi - R:xi + R + 1].astype("f8")
    H, W = sub.shape
    yy, xx = np.mgrid[0:H, 0:W]
    r = np.hypot(xx - (xi - (xi - R)), yy - (yi - (yi - R))) * PX  # arcsec from nominal centre (integer px)
    # centre precisely at (R,R) in sub coords if xi,yi interior
    sky_m = np.nanmedian(sub[(r > 1.4) & (r < 2.2)])
    s = sub - sky_m
    def ap(rr):
        m = r <= rr
        return float(np.nansum(s[m])), int(m.sum())
    f02, _ = ap(0.2); f04, _ = ap(0.4)
    # centroid within 0.3 arcsec, positive pixels
    m = (r <= 0.3) & (s > 0)
    if m.sum() > 3 and np.nansum(s[m]) > 0:
        cx = float(np.nansum(xx[m] * s[m]) / np.nansum(s[m])); cy = float(np.nansum(yy[m] * s[m]) / np.nansum(s[m]))
        off = float(np.hypot(cx - R, cy - R) * PX)
    else:
        off = np.inf
    # annulus 0.4-1.0 arcsec excess
    ann = (r > 0.4) & (r <= 1.0)
    ann_mean = float(np.nanmean(s[ann])) if ann.any() else 0.0
    ann_err = float(np.nanstd(s[ann]) / np.sqrt(max(ann.sum(), 1))) if ann.any() else np.inf
    return dict(f02=f02, f04=f04, growth=(f04 / f02 if f02 else np.nan), centroid_off_arcsec=off,
                annulus_excess_sigma=(ann_mean / ann_err if np.isfinite(ann_err) and ann_err > 0 else np.nan), sky=sky_m)

def wedge_toward(arr2d, x, y, xb, yb):
    """Flux asymmetry toward a bright neighbour: wedge 3-15 px toward vs opposite."""
    xi, yi = int(round(x)), int(round(y))
    R = 20
    sub = arr2d[yi - R:yi + R + 1, xi - R:xi + R + 1].astype("f8")
    H, W = sub.shape
    yy, xx = np.mgrid[0:H, 0:W]
    dx, dy = xx - R, yy - R
    r = np.hypot(dx, dy)
    ang = np.arctan2(dy, dx)
    ta = np.arctan2(yb - y, xb - x)
    def wedge(a0):
        d = np.abs((ang - a0 + np.pi) % (2 * np.pi) - np.pi)
        m = (r >= 3) & (r <= 15) & (d < 0.35)
        return float(np.nanmean(sub[m])) if m.any() else np.nan
    return wedge(ta), wedge(ta + np.pi)

rows = []
orient = {}
CACHE = {}
def get_array(key):
    if key in CACHE:
        return CACHE[key]
    a = np.asarray(l3io.read_array(key, "data"))
    CACHE.clear()  # keep only the current array (<= ~200 MB)
    CACHE[key] = a
    return a
C = C.sort_values(["prog", "cell"]).reset_index(drop=False).rename(columns={"index": "orig_i"})
for _, cand in C.iterrows():
    i = int(cand.orig_i)
    prog, cell = str(cand.prog), cand.cell
    x, y = float(cand.x), float(cand.y)
    cat = load_cat(prog, cell)
    cat["visit"] = cat.visit.astype(str); cat["filt"] = cat.filt.astype(str)
    near = cat[(np.hypot(cat.x_centroid - x, cat.y_centroid - y) <= 4.5)]
    if prog == "1049":
        used = ["f062", "f158"]
    elif prog == "1062":
        used = ["f062", "f158", "f184"]
    else:
        used = ["f087", "f158", "f184"]
    rec = dict(cid=f"{prog}_{cell}_{i}", prog=prog, cell=cell, ra=cand.ra, dec=cand.dec, x=x, y=y)
    fig, axes = plt.subplots(1, len(used), figsize=(3.4 * len(used), 3.4))
    if len(used) == 1:
        axes = [axes]
    allpass = True
    for ax, filt in zip(axes, used):
        g = near[near.filt == filt].copy()
        if not len(g):
            rec[f"P2_present_{filt}"] = False; allpass = False
            ax.set_title(f"{filt}: no catalogue row"); continue
        g["sn"] = g.aper02_flux / g.aper02_flux_err
        best = g.sort_values("sn", ascending=False).iloc[0]
        visit = str(best.visit)
        key = meta(prog).get((cell, visit, filt))
        rec[f"visit_{filt}"] = visit; rec[f"t_{filt}"] = metas[prog + "_t"].get((cell, visit, filt), "")
        if key is None:
            rec[f"P2_present_{filt}"] = False; allpass = False; continue
        arr = get_array(key)
        if prog not in orient:
            # brightest source in this visit/filt catalogue rows
            gg = cat[(cat.visit == visit) & (cat.filt == filt)].copy()
            gg["sn"] = gg.aper02_flux / gg.aper02_flux_err
            b = gg.sort_values("sn", ascending=False).iloc[0]
            okA, offA = peak_offset(arr, b.x_centroid, b.y_centroid, False)
            okB, offB = peak_offset(arr, b.x_centroid, b.y_centroid, True)
            orient[prog] = False if offA <= offB else True
            rec[f"orient_control_{filt}_off_yx"] = offA; rec[f"orient_control_{filt}_off_xy"] = offB
            print(prog, "swap", orient[prog], offA, offB, flush=True)
        a2 = arr.T if orient[prog] else arr
        # star control growth: brightest isolated-ish source in same visit/filt
        gg = cat[(cat.visit == visit) & (cat.filt == filt)].copy()
        gg["sn"] = gg.aper02_flux / gg.aper02_flux_err
        gg = gg.sort_values("sn", ascending=False)
        gstar = np.nan
        for _, b in gg.head(8).iterrows():
            if np.hypot(b.x_centroid - x, b.y_centroid - y) > 200:
                mb = measure(a2, b.x_centroid, b.y_centroid); gstar = mb["growth"]; break
        mm = measure(a2, x, y)
        rec[f"growth_{filt}"] = mm["growth"]; rec[f"growth_star_{filt}"] = gstar
        rec[f"centoff_{filt}"] = mm["centroid_off_arcsec"]; rec[f"annsig_{filt}"] = mm["annulus_excess_sigma"]
        # P1
        p1 = (mm["centroid_off_arcsec"] <= 0.30) and (not np.isfinite(gstar) or (mm["growth"] >= 1.15 * gstar and mm["growth"] <= 3.0))
        rec[f"P1_compact_centred_{filt}"] = bool(p1)
        # P3 wedge toward nearest bright catalogue source in sample sense: use cat rows this visit with aper magproxy: flux high
        # bright neighbours: catalogue rows visit/filt with psf_flux > 100x candidate psf (approx <=18.5) within 15 arcsec (272 px)
        candf = float(best.psf_flux) if "psf_flux" in best else float(best.aper02_flux)
        br = gg[(np.hypot(gg.x_centroid - x, gg.y_centroid - y) < 272) & (np.hypot(gg.x_centroid - x, gg.y_centroid - y) > 5)]
        br = br[br.aper02_flux > 50 * max(abs(candf), 1e-9)]
        p3 = True; toward_info = ""
        if len(br):
            b = br.sort_values("aper02_flux", ascending=False).iloc[0]
            wt, wo = wedge_toward(a2, x, y, b.x_centroid, b.y_centroid)
            toward_info = f"bright{ b.aper02_flux/max(abs(candf),1e-9):.0f}x wedge_toward={wt:.3g} opp={wo:.3g}"
            if np.isfinite(wt) and np.isfinite(wo) and wt > 3 * max(abs(wo), 1e-12) and wt > 0:
                p3 = False
        rec[f"P3_nospike_{filt}"] = bool(p3); rec[f"P3note_{filt}"] = toward_info
        # P4 neighbours within 1.2 arcsec brighter than candidate-2mag: catalogue rows this visit/filt within 22px, flux > cand/6.3, excluding self
        nb = gg[(np.hypot(gg.x_centroid - x, gg.y_centroid - y) <= 22) & (np.hypot(gg.x_centroid - x, gg.y_centroid - y) > 4.5)]
        nb = nb[nb.aper02_flux > abs(candf) / 6.3]
        rec[f"P4_noneighbour_{filt}"] = bool(len(nb) == 0); rec[f"P4note_{filt}"] = f"{len(nb)} nb" + ("; " + ";".join(f"{r:.1f},{d:.1f}" for r, d in zip(nb.aper02_flux, np.hypot(nb.x_centroid - x, nb.y_centroid - y) * PX))) if len(nb) else ""
        rec[f"P5_edge_{filt}"] = bool(100 <= x < 4900 and 100 <= y < 4900 and np.isfinite(mm["f02"]))
        # plot cutout +-55 px
        xi, yi = int(round(x)), int(round(y)); R = 38
        sub = a2[yi - R:yi + R + 1, xi - R:xi + R + 1]
        _s = sub - mm["sky"]; _pos = _s[_s > 0]
        _sc = np.percentile(_pos, 99.0) if _pos.size else 1.0
        ax.imshow(np.arcsinh(_s / max(_sc, 1e-9)), origin="lower", cmap="viridis", vmin=-0.2, vmax=2.2)
        ax.plot(R, R, "r+", ms=14, mew=1.6)
        ax.set_title(f"{filt} {visit}\ng={mm['growth']:.2f} off={mm['centroid_off_arcsec']:.2f}", fontsize=8)
        ax.set_xticks([]); ax.set_yticks([])
        if not (p1 and p3 and rec[f"P4_noneighbour_{filt}"] and rec[f"P5_edge_{filt}"]):
            allpass = False
    fig.suptitle(f"{prog} {cell} ra={cand.ra:.6f} dec={cand.dec:+.6f}", fontsize=9)
    outp = f"work/muse_bluecompact/cutouts2/{rec['cid']}.png"
    fig.savefig(outp, dpi=90); plt.close(fig)
    rec["cutout"] = outp; rec["pixel_pass"] = bool(allpass)
    rows.append(rec)
    print(rec["cid"], "PASS" if allpass else "FAIL", flush=True)

R = pd.DataFrame(rows)
outcsv = sys.argv[2] if len(sys.argv) > 2 else "work/muse_bluecompact/pixel_verdicts2.csv"
R.to_csv(outcsv, index=False)
print(R[["cid", "pixel_pass"]].to_string() if len(R) else "no candidates")
