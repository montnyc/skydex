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
from tidal_lib import SPS, S0

# Superpixel-level stream injections into two control mosaics (RULES s8).
# Curved stream: arc of radius 0.55*R spanning 70 deg, length ~0.67*R (>120as for small discs),
# gaussian width sigma 3.5 arcsec (~8 arcsec FWHM), SB levels mu=25.5,26.5,27.5,28.5
# in four quadrants. Positions recorded in inject_truth.csv, NOT drawn on images.
D = pd.read_csv("work/muse_tidalhosts/results/discs.csv", dtype={"prog": str})
targets = ["NGC3213_CTRL1", "PGC028923_CTRL1"]
os.makedirs("work/muse_tidalhosts/figs/inject", exist_ok=True)
truth = []
for disc in targets:
    z = np.load(f"work/muse_tidalhosts/mosaics/{disc}__f158.npz")
    mos = z["mos"].astype(np.float64).copy(); H = int(z["H"]); R = float(z["R_arcsec"]); bg = float(z["bg"])
    S0u = float(z["S0"]) if "S0" in z else S0  # Amendment A3 per-visit S0, not frozen 20
    yy, xx = np.mgrid[-H:H + 1, -H:H + 1]
    X = xx * SPS; Y = yy * SPS; RR = np.hypot(X, Y)
    mus = [25.5, 26.5, 27.5, 28.5]
    for qi, mu in enumerate(mus):
        sb_level = 10 ** ((31.4 - mu) / 2.5)
        # quadrant centres at PA 45,135,225,315 (east of north)
        pa0 = np.radians(45 + 90 * qi)
        # points along arc: radius 0.55R, angular span +-35deg around pa0
        # distance to arc (approx: radial and tangential offsets)
        PA = np.arctan2(X, Y)  # east of north
        dpa = (PA - pa0 + np.pi) % (2 * np.pi) - np.pi
        arc_len_half = np.radians(35)
        tang = dpa * 0.55 * R
        rad = RR - 0.55 * R
        inside = (np.abs(dpa) < arc_len_half) & (RR > 0.2 * R) & (RR < 0.9 * R)
        # taper ends
        taper = np.clip(1 - (np.abs(dpa) / arc_len_half) ** 4, 0, 1)
        add = np.where(inside, sb_level * taper * np.exp(-rad ** 2 / (2 * 3.5 ** 2)), 0.0)
        mos = np.where(np.isfinite(mos), mos + add, mos)
        # midpoint sky coords
        mx, my = 0.55 * R * np.sin(pa0), 0.55 * R * np.cos(pa0)
        truth.append(dict(disc_id=disc, mu=mu, sb_nJy=sb_level, pa_deg=float(np.degrees(pa0)),
                          r_arcsec=0.55 * R, x_arcsec=float(mx), y_arcsec=float(my),
                          length_arcsec=float(2 * arc_len_half * 0.55 * R)))
    disp = np.arcsinh(np.clip((mos - bg) / S0u, -3, 30))
    fig, ax = plt.subplots(figsize=(8, 8))
    ax.imshow(np.ma.masked_invalid(disp[:, ::-1]), origin="lower", cmap="gray_r", vmin=-0.5, vmax=3.2,
              interpolation="nearest", extent=[-H * SPS, H * SPS, -H * SPS, H * SPS])
    ax.add_patch(Circle((0, 0), R, fill=False, color="cyan", lw=1.4))
    ax.plot([0], [0], marker="+", ms=15, mew=2.0, color="red")
    ax.set_title(f"{disc} INJECTED (truth in csv, not shown)", fontsize=11)
    fig.tight_layout(pad=0.4)
    fig.savefig(f"work/muse_tidalhosts/figs/inject/{disc}__inject.png", dpi=170); plt.close(fig)
    print("done", disc, flush=True)
pd.DataFrame(truth).to_csv("work/muse_tidalhosts/results/inject_truth.csv", index=False)
print(pd.DataFrame(truth).to_string(index=False))
