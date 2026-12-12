import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys
sys.path.insert(0, "code/muse_tidalhosts")
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from tidal_lib import HOSTS, R_arcsec, cells_for, sep_arcsec

os.makedirs("work/muse_tidalhosts/results", exist_ok=True)
os.makedirs("work/muse_tidalhosts/cache", exist_ok=True)

discs = []
for h in HOSTS:
    R = R_arcsec(h["dist"])
    discs.append(dict(disc_id=h["host"], kind="host", host=h["host"], prog=h["prog"],
                      ra=h["ra"], dec=h["dec"], R_arcsec=R, dist_mpc=h["dist"],
                      kpc_per_arcsec=h["dist"] * 1e3 / 206265.0))

# ---- controls: frozen algorithm (RULES s5), seed 20261212 ----
rng = np.random.default_rng(20261212)
for h in HOSTS:
    R = R_arcsec(h["dist"])
    cells = cells_for(h["prog"], h["f158"], "f158")
    cra = cells.ra_center.values; cdec = cells.dec_center.values
    # KD-tree of cell centres in host tangent plane (arcsec) for fast coverage proxy
    cosd = np.cos(np.radians(h["dec"]))
    tree = cKDTree(np.column_stack([((cra - h["ra"] + 180) % 360 - 180) * cosd * 3600.0,
                                    (cdec - h["dec"]) * 3600.0]))
    kept = []
    tries = 0
    while len(kept) < 3 and tries < 50000:
        tries += 1
        az = rng.uniform(0, 2 * np.pi)
        rr = rng.uniform(1.6, 8.0) * R
        ra = h["ra"] + (rr * np.sin(az)) / (3600.0 * np.cos(np.radians(h["dec"])))
        dec = h["dec"] + (rr * np.cos(az)) / 3600.0
        # angular offsets from host (exact-ish)
        dhost = float(sep_arcsec(ra, dec, h["ra"], h["dec"]))
        if dhost < 1.5 * R:
            continue
        if any(float(sep_arcsec(ra, dec, k["ra"], k["dec"])) < 0.9 * R for k in kept):
            continue
        # coverage proxy: grid every 45 arcsec in disc, covered if a cell
        # centre lies within 200 arcsec (cell half-diagonal 194 + margin)
        gx, gy = np.meshgrid(np.arange(-R, R + 1, 45.0), np.arange(-R, R + 1, 45.0))
        m = gx ** 2 + gy ** 2 <= R ** 2
        # candidate centre in host tangent plane
        cx = ((ra - h["ra"] + 180) % 360 - 180) * cosd * 3600.0
        cy = (dec - h["dec"]) * 3600.0
        pts = np.column_stack([cx + gx[m], cy + gy[m]])
        dmin, _ = tree.query(pts)
        cov = float((dmin < 200.0).mean()) if len(pts) else 0.0
        if cov < 0.65:
            continue
        kept.append(dict(disc_id=f"{h['host']}_CTRL{len(kept)+1}", kind="control", host=h["host"],
                         prog=h["prog"], ra=float(ra), dec=float(dec), R_arcsec=R,
                         dist_mpc=h["dist"], kpc_per_arcsec=h["dist"] * 1e3 / 206265.0,
                         cov_proxy=cov, offset_arcsec=dhost, offset_R=dhost / R, tries=tries))
    print(h["host"], "controls kept", len(kept), "tries", tries, flush=True)
    discs.extend(kept)

D = pd.DataFrame(discs)
D.to_csv("work/muse_tidalhosts/results/discs.csv", index=False)
print(D[["disc_id", "kind", "host", "prog", "ra", "dec", "R_arcsec"]].to_string(index=False))

# ---- needed cells per disc (cell centre within image extent + 275 arcsec) ----
rows = []
for _, d in D.iterrows():
    h = [x for x in HOSTS if x["host"] == d.host][0]
    for filt, visit in (("f158", h["f158"]), ("f062", h["f062"])):
        cells = cells_for(d.prog, visit, filt)
        ext = 1.15 * d.R_arcsec + 275.0
        s = float(sep_arcsec(d.ra, d.dec, cells.ra_center.values, cells.dec_center.values).min()) if len(cells) else np.nan
        dd = sep_arcsec(d.ra, d.dec, cells.ra_center.values, cells.dec_center.values)
        sel = cells[dd < ext]
        for _, c in sel.iterrows():
            rows.append(dict(disc_id=d.disc_id, host=d.host, prog=d.prog, filt=filt, visit=visit,
                             cell=c.cell, key=c.key, size_GB=float(c["size"]) / 1e9, nmem=float(c.nmem)))
N = pd.DataFrame(rows)  # keep per-disc rows; fetch dedups by (filt,visit,cell)
N.to_csv("work/muse_tidalhosts/results/needed_cells.csv", index=False)
print("needed unique (filt,visit,cell):", len(N))
print(N.groupby(["prog", "filt"]).agg(n=("cell", "count"), GB=("size_GB", "sum"),
                                      nmem_min=("nmem", "min"), nmem_med=("nmem", "median")).round(3).to_string())
# per-disc cell counts (f158)
print(pd.DataFrame(rows).query("filt=='f158'").groupby("disc_id").size().to_string())
