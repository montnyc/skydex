"""Entry figures: (a) 1084 colour-colour density (sample S/N>=8 in F087/F158/F184,
frozen passers, automated pixel passers, blackbody locus); (b) webp conversions of the
asinh-stretch pixel cutouts (04b_remake.py outputs in work/muse_bluecompact/cutouts2)
for the tentative 1062 source and two visually rejected examples (spike, filter mismatch).
Outputs: skydex/muse_bluecompact/roman-commissioning-blue-compact-source-search-limits/*.webp
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

ID = "roman-commissioning-blue-compact-source-search-limits"
OUT = f"skydex/muse_bluecompact/{ID}"
os.makedirs(OUT, exist_ok=True)
W = "work/muse_bluecompact"

def to_webp(png, name, q=82):
    im = Image.open(png).convert("RGB")
    if im.width > 900:
        im = im.resize((900, int(900 * im.height / im.width)))
    out = f"{OUT}/{name}.webp"; im.save(out, quality=q)
    print(name, os.path.getsize(out), flush=True)
    return out

# (b) cutout conversions first (files from 04b_remake.py)
to_webp(f"{W}/cutouts2/1062_057m50x58y65_11.png", "tentative_1062")
to_webp(f"{W}/cutouts2/1084_261p72x70y62_13.png", "rejected_1084_spike")
to_webp(f"{W}/cutouts2/1049_149p03x34y41_4.png", "rejected_1049_streak")
to_webp(f"{W}/cutouts2/1049_149p03x30y36_1.png", "rejected_1049_mismatch")

# (a) colour-colour for 1084
S = pd.read_parquet(f"{W}/sample_1084.parquet")
EE = dict(f087=0.79, f106=0.78, f158=0.62, f184=0.52)
def mag(f, filt):
    return 31.4 - 2.5 * np.log10(np.where(f > 0, f / EE[filt], np.nan))
m = {f: mag(S[f"f_{f}"].to_numpy("f8"), f) for f in EE}
sn = {f: S[f"f_{f}"].to_numpy("f8") / S[f"e_{f}"].to_numpy("f8") for f in EE}
sel = np.isfinite(m["f087"]) & np.isfinite(m["f158"]) & np.isfinite(m["f184"]) & (sn["f087"] >= 8) & (sn["f158"] >= 8) & (sn["f184"] >= 8)
x = (m["f087"] - m["f158"])[sel]; yv = (m["f158"] - m["f184"])[sel]
fig, ax = plt.subplots(figsize=(5.4, 4.3))
ax.hexbin(x, yv, gridsize=(90, 70), bins="log", cmap="viridis", mincnt=1)
C = pd.read_csv(f"{W}/candidates.csv", dtype={"prog": str})
c1084 = C[C.prog == "1084"]
ax.plot(c1084.c087_158, c1084.c158_184, "r.", ms=5, label=f"frozen-cut passers ({len(c1084)})")
P = pd.read_csv(f"{W}/pixel_passed.csv", dtype={"prog": str})
p1084 = P[P.prog == "1084"]
ax.plot(p1084.c087_158, p1084.c158_184, "kx", ms=8, mew=1.6, label=f"automated pixel passers ({len(p1084)} unique)")
L = pd.read_csv(f"{W}/locus.csv")
bb = L[(L.Av == 0) & (L["T"].astype(str).isin(["3000", "4000", "6000", "8000", "10000", "15000", "30000", "50000"]))]
bb = bb.sort_values("f087-f158")
ax.plot(bb["f087-f158"], bb["f158-f184"], "w-o", ms=3, lw=1, label="blackbody locus (Av=0)")
ax.axhline(-0.08, color="r", lw=0.9, ls="--"); ax.axvline(-0.30, color="r", lw=0.9, ls="--")
ax.set_xlabel("F087-F158 (mag)"); ax.set_ylabel("F158-F184 (mag)")
ax.set_title("Program 1084: blue colours (S/N>=8 in F087/F158/F184)", fontsize=10)
ax.legend(fontsize=8); ax.set_xlim(-1.6, 1.6); ax.set_ylim(-1.2, 1.2)
fig.tight_layout()
png = f"{OUT}/colour_colour_1084.png"; fig.savefig(png, dpi=110); plt.close(fig)
Image.open(png).convert("RGB").save(f"{OUT}/colour_colour_1084.webp", quality=85); os.remove(png)
print("colour_colour_1084", os.path.getsize(f"{OUT}/colour_colour_1084.webp"))
