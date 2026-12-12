import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, "code/muse_tidalhosts")
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from tidal_lib import HOSTS, SPS, S0, cache_path, tangent_offsets

# usage: 02_render.py <disc_id|ALL> [filt] [outdir_suffix]
# Builds 1.1arcsec tangent mosaic from cached superpixels, renders at frozen stretch.
disc_req = sys.argv[1] if len(sys.argv) > 1 else "ALL"
filt = sys.argv[2] if len(sys.argv) > 2 else "f158"
D = pd.read_csv("work/muse_tidalhosts/results/discs.csv", dtype={"prog": str})
N = pd.read_csv("work/muse_tidalhosts/results/needed_cells.csv", dtype={"prog": str, "visit": str})
os.makedirs("work/muse_tidalhosts/figs/discs", exist_ok=True)
os.makedirs("work/muse_tidalhosts/mosaics", exist_ok=True)

def visit_bg(host, filt):
    """One bg per host visit-set: median SB; S0 = 2*median superpixel err (A3)."""
    cells = N[(N.host == host) & (N.filt == filt)].drop_duplicates(["visit", "cell"])
    vals = []; errs = []
    for _, r in cells.iterrows():
        cp = cache_path(r.key)
        if os.path.exists(cp):
            z = np.load(cp); sb = z["sb"]; fin = z["finfrac"] > 0.5
            vals.append(sb[fin & np.isfinite(sb)])
            m = (z["finfrac"] > 0.9) & np.isfinite(z["sbe"])
            errs.append(z["sbe"][m][::17])
    v = np.concatenate(vals) if vals else np.array([np.nan])
    emed = float(np.median(np.concatenate(errs))) if errs else float("nan")
    return float(np.nanmedian(v)), len(vals), v.size, 2.0 * emed

def build_disc(drow, filt):
    half_ext = 1.15 * drow.R_arcsec
    H = int(np.ceil(half_ext / SPS))
    acc = np.zeros((2 * H + 1, 2 * H + 1), dtype=np.float64)
    cnt = np.zeros_like(acc)
    keys = N[(N.disc_id == drow.disc_id) & (N.filt == filt)].key.tolist()
    used = 0; missing = []
    for key in keys:
        cp = cache_path(key)
        if not os.path.exists(cp):
            missing.append(key); continue
        z = np.load(cp); used += 1
        dx, dy = tangent_offsets(z["ra"], z["dec"], drow.ra, drow.dec)
        sb = z["sb"]
        fin = np.isfinite(sb) & (z["finfrac"] > 0.3)
        jj = np.rint(dx / SPS).astype(int) + H
        ii = np.rint(dy / SPS).astype(int) + H
        m = fin & (jj >= 0) & (jj < acc.shape[1]) & (ii >= 0) & (ii < acc.shape[0])
        if not m.any():
            continue
        np.add.at(acc, (ii[m], jj[m]), sb[m].astype(np.float64))
        np.add.at(cnt, (ii[m], jj[m]), 1.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        mos = np.where(cnt > 0, acc / np.maximum(cnt, 1), np.nan).astype(np.float32)
    return mos, H, used, missing

manifest = []
targets = D if disc_req == "ALL" else D[D.disc_id == disc_req]
bg_cache = {}
for _, drow in targets.iterrows():
    if drow.host not in bg_cache:
        bg_cache[drow.host] = visit_bg(drow.host, filt)
        print("bg", drow.host, filt, bg_cache[drow.host], flush=True)
    bg, ncell, nval, S0_used = bg_cache[drow.host]
    mos, H, used, missing = build_disc(drow, filt)
    # coverage inside R
    yy, xx = np.mgrid[-H:H + 1, -H:H + 1]
    rr = np.hypot(xx * SPS, yy * SPS)
    inside = rr <= drow.R_arcsec
    cov = float(np.isfinite(mos[inside]).mean()) if inside.any() else 0.0
    disp = np.arcsinh(np.clip((mos - bg) / S0_used, -3, 30))
    extent = [-H * SPS, H * SPS, -H * SPS, H * SPS]
    fig, ax = plt.subplots(figsize=(8, 8))
    ax.imshow(np.ma.masked_invalid(disp[:, ::-1]), origin="lower", cmap="gray_r", vmin=-0.5, vmax=3.2,
              interpolation="nearest", extent=extent)
    for fr, col in ((1.0, "cyan"), (0.5, "cyan")):
        ax.add_patch(Circle((0, 0), fr * drow.R_arcsec, fill=False, color=col, lw=1.0 if fr < 1 else 1.4))
    ax.plot([0], [0], marker="+", ms=15, mew=2.0, color="red")
    ax.annotate("N", xy=(0.88 * drow.R_arcsec, 1.08 * drow.R_arcsec), color="yellow", fontsize=13, ha="center")
    ax.set_xlim(-1.15 * drow.R_arcsec, 1.15 * drow.R_arcsec); ax.set_ylim(-1.15 * drow.R_arcsec, 1.15 * drow.R_arcsec)
    ax.set_xlabel("arcsec east-left (west right)"); ax.set_ylabel("arcsec north")
    ax.set_title(f"{drow.disc_id} ({drow.kind}) {filt} R={drow.R_arcsec:.0f}arcsec={drow.R_arcsec/60:.2f}arcmin "
                 f"cov={cov:.2f} bg={bg:.2f} S0={S0_used:.0f} nJy/as2", fontsize=10)
    fig.tight_layout(pad=0.4)
    p = f"work/muse_tidalhosts/figs/discs/{drow.disc_id}__{filt}.png"
    fig.savefig(p, dpi=170); plt.close(fig)
    np.savez_compressed(f"work/muse_tidalhosts/mosaics/{drow.disc_id}__{filt}.npz",
                        mos=mos, H=H, R_arcsec=drow.R_arcsec, bg=bg, SPS=SPS, S0=S0_used,
                        ra=drow.ra, dec=drow.dec, cov=cov)
    manifest.append(dict(disc_id=drow.disc_id, kind=drow.kind, host=drow.host, filt=filt,
                         cov=cov, cells_used=used, cells_missing=len(missing), bg_nJy=bg, S0_nJy=S0_used, path=p))
    print("done", drow.disc_id, filt, "cov", round(cov, 3), "used", used, "miss", len(missing), flush=True)
pd.DataFrame(manifest).to_csv(f"work/muse_tidalhosts/results/manifest_{filt}.csv", index=False)
print("RENDER DONE", filt)
