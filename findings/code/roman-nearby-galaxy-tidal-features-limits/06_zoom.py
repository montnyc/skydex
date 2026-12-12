import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, "code/muse_tidalhosts")
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from tidal_lib import HOSTS, SPS, S0, cache_path, tangent_offsets

# usage: 06_zoom.py <feature_id> <host> <ra> <dec> <halfwidth_arcsec> [filt]
# Renders f158 (cached mosaic disc if available; else builds from caches) + f062 zoom.
fid = sys.argv[1]; host = sys.argv[2]; ra = float(sys.argv[3]); dec = float(sys.argv[4]); half = float(sys.argv[5])
D = pd.read_csv("work/muse_tidalhosts/results/discs.csv", dtype={"prog": str})
N = pd.read_csv("work/muse_tidalhosts/results/needed_cells.csv", dtype={"prog": str, "visit": str})
h = [x for x in HOSTS if x["host"] == host][0]
os.makedirs("work/muse_tidalhosts/figs/zooms", exist_ok=True)

def build(ra0, dec0, half, filt):
    H = int(np.ceil(half / SPS))
    acc = np.zeros((2 * H + 1, 2 * H + 1)); cnt = np.zeros_like(acc)
    keys = N[(N.host == host) & (N.filt == filt)].key.tolist()
    # only cells whose centre is within half+300 of target
    for key in keys:
        cp = cache_path(key)
        if not os.path.exists(cp):
            continue
        z = np.load(cp)
        # quick centre check
        cra = float(np.nanmedian(z["ra"])); cdec = float(np.nanmedian(z["dec"]))
        dra = (cra - ra0 + 180) % 360 - 180
        if np.hypot(dra * np.cos(np.radians(dec0)), cdec - dec0) * 3600 > half + 300:
            continue
        dx, dy = tangent_offsets(z["ra"], z["dec"], ra0, dec0)
        sb = z["sb"]; fin = np.isfinite(sb) & (z["finfrac"] > 0.3)
        jj = np.rint(dx / SPS).astype(int) + H; ii = np.rint(dy / SPS).astype(int) + H
        m = fin & (jj >= 0) & (jj < acc.shape[1]) & (ii >= 0) & (ii < acc.shape[0])
        np.add.at(acc, (ii[m], jj[m]), sb[m].astype(np.float64)); np.add.at(cnt, (ii[m], jj[m]), 1.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(cnt > 0, acc / np.maximum(cnt, 1), np.nan).astype(np.float32), H

def bg_of(filt):
    cells = N[(N.host == host) & (N.filt == filt)].drop_duplicates(["visit", "cell"])
    vals = []; errs = []
    for _, r in cells.iterrows():
        cp = cache_path(r.key)
        if os.path.exists(cp):
            z = np.load(cp); m = (z["finfrac"] > 0.5) & np.isfinite(z["sb"])
            vals.append(z["sb"][m][::13])
            me = (z["finfrac"] > 0.9) & np.isfinite(z["sbe"])
            errs.append(z["sbe"][me][::17])
    bg = float(np.median(np.concatenate(vals))) if vals else 0.0
    S0u = 2.0 * float(np.median(np.concatenate(errs))) if errs else S0
    return bg, S0u

fig, axes = plt.subplots(1, 2, figsize=(11, 5.5))
for ax, filt in zip(axes, ("f158", "f062")):
    mos, H = build(ra, dec, half, filt)
    bg, S0u = bg_of(filt)
    disp = np.arcsinh(np.clip((mos - bg) / S0u, -3, 30))
    ax.imshow(np.ma.masked_invalid(disp[:, ::-1]), origin="lower", cmap="gray_r", vmin=-0.5, vmax=3.2,
              interpolation="nearest", extent=[-H * SPS, H * SPS, -H * SPS, H * SPS])
    ax.plot([0], [0], marker="+", ms=14, mew=2, color="red")
    ax.set_title(f"{fid} {filt} bg={bg:.2f} S0={S0u:.0f}"); ax.set_xlabel("arcsec east-left (W right)")
p = f"work/muse_tidalhosts/figs/zooms/{fid}__zoom.png"
fig.tight_layout(); fig.savefig(p, dpi=170); plt.close(fig)
print("saved", p)
