import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys
sys.path.insert(0, "code/muse_tidalhosts")
import pandas as pd
from tidal_lib import HOSTS, cells_for, sep_arcsec

# Regenerate needed_cells.csv with per-disc rows (fix: dedup across discs dropped shared cells)
D = pd.read_csv("work/muse_tidalhosts/results/discs.csv", dtype={"prog": str})
rows = []
for _, d in D.iterrows():
    h = [x for x in HOSTS if x["host"] == d.host][0]
    for filt, visit in (("f158", h["f158"]), ("f062", h["f062"])):
        cells = cells_for(d.prog, visit, filt)
        ext = 1.15 * d.R_arcsec + 275.0
        dd = sep_arcsec(d.ra, d.dec, cells.ra_center.values, cells.dec_center.values)
        sel = cells[dd < ext]
        for _, c in sel.iterrows():
            rows.append(dict(disc_id=d.disc_id, host=d.host, prog=d.prog, filt=filt, visit=visit,
                             cell=c.cell, key=c.key, size_GB=float(c["size"]) / 1e9, nmem=float(c.nmem)))
N = pd.DataFrame(rows)
N.to_csv("work/muse_tidalhosts/results/needed_cells.csv", index=False)
print(len(N)); print(N.query("filt=='f158'").groupby("disc_id").size().to_string())
print(N.drop_duplicates(["filt", "visit", "cell"]).groupby(["prog", "filt"]).size().to_string())
