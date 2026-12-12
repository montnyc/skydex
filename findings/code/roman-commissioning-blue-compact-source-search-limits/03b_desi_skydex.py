"""On-disk DESI PFAC matches (work/highz/spec/field_redshifts_desi.csv, read-only)
within 10 arcsec for 1084 pixel passers; Skydex index via match.py is run
separately by shell (index only, no rebuild). Output desi_pfac_matches.csv
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np, pandas as pd
C = pd.read_csv("work/muse_bluecompact/pixel_passed.csv", dtype={"prog": str})
rows = []
try:
    D = pd.read_csv("work/highz/spec/field_redshifts_desi.csv")
    have = True
except Exception as e:
    D = pd.DataFrame(); have = False
    print("DESI list not readable:", e)
for _, r in C.iterrows():
    rec = dict(prog=r.prog, ra=r.ra, dec=r.dec, desi_match="")
    if str(r.prog) == "1084" and have and len(D):
        sep = np.hypot((D.mean_fiber_ra - r.ra) * np.cos(np.deg2rad(r.dec)), D.mean_fiber_dec - r.dec) * 3600
        j = int(np.argmin(sep))
        if sep.iloc[j] <= 10:
            rec["desi_match"] = (f"sep={sep.iloc[j]:.1f} arcsec z={D.z.iloc[j]:.5f} spectype={D.spectype.iloc[j]} "
                                 f"zwarn={D.zwarn.iloc[j]} targetid={D.targetid.iloc[j]}")
        else:
            rec["desi_match"] = f"no match within 10 arcsec (nearest {sep.iloc[j]:.1f} arcsec)"
    elif str(r.prog) == "1084":
        rec["desi_match"] = "NOT CHECKED (on-disk DESI list unreadable)"
    else:
        rec["desi_match"] = "not applicable (DESI on-disk list covers PFAC 1084 only)"
    rows.append(rec)
    print(rec)
pd.DataFrame(rows).to_csv("work/muse_bluecompact/desi_pfac_matches.csv", index=False)
print("DESI rows in list:", len(D))
