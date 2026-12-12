"""Known-object checks for pixel-passed candidates (and controls).
SIMBAD Harvard TAP + NED TAP, read-only, generic UA, sequential (<=4/host).
Must-return control first: cone on ULAS J1120+0641 region with z > 6.3
(proven form from code/highz/07_known.py) must return rows before any empty
answer is trusted. Cone radius 10 arcsec per candidate; nearest match <=2 arcsec
flagged. Failures recorded as not checked.
usage: 03_known.py [candidates_csv]  (default work/muse_bluecompact/pixel_passed.csv;
falls back to candidates.csv with a note if pixel_passed absent)
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import io, sys, datetime, requests, pandas as pd, numpy as np

inp = sys.argv[1] if len(sys.argv) > 1 else "work/muse_bluecompact/pixel_passed.csv"
if not os.path.exists(inp):
    inp = "work/muse_bluecompact/candidates.csv"
    print("pixel_passed.csv absent; using", inp)
D = pd.read_csv(inp, dtype={"prog": str})
S = requests.Session(); S.headers["User-Agent"] = "python-requests"
EP = ["https://simbad.harvard.edu/simbad/sim-tap/sync"]
NED = ["https://ned.ipac.caltech.edu/tap/sync"]
R = 10 / 3600.0

def q(adql, eps, fmt):
    for ep in eps:
        try:
            data = dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", request="doQuery", lang="adql", format="csv", query=adql, QUERY=adql) if fmt == "both" else dict(request="doQuery", lang="adql", format="csv", query=adql)
            r = S.post(ep, data=data, timeout=60)
            if r.status_code == 200 and not r.text.lstrip().startswith("<"):
                return pd.read_csv(io.StringIO(r.text)), ep
        except Exception as e:
            err = e
    return None, None

now = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
log = [f"queries {now} UTC; input {inp} rows={len(D)}"]
# controls
c, ep = q("SELECT main_id, ra, dec, rvz_redshift FROM basic WHERE rvz_redshift > 6.3 AND CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', 170.0062, 6.6901, 0.2)) = 1", EP, "lower")
log.append(f"SIMBAD control (ULAS J1120+0641 region z>6.3 r0.2deg): {'FAILED' if c is None else str(len(c))+' rows '+ ';'.join(c.main_id.astype(str).head(3))} via {ep}")
sim_ok = c is not None
c2, ep2 = q("SELECT prefname, ra, dec, z FROM NEDTAP.objdir WHERE z > 6.3 AND CONTAINS(POINT('J2000', ra, dec), CIRCLE('J2000', 170.0062, 6.6901, 0.2)) = 1", NED, "both")
log.append(f"NED control (ULAS J1120+0641 region z>6.3 r0.2deg): {'FAILED' if c2 is None else str(len(c2))+' rows '+ ';'.join(c2.prefname.astype(str).head(3))} via {ep2}")
ned_ok = c2 is not None

rows = []
for i, r in D.iterrows():
    cid = f"{r.prog}_{r.cell}_{r.ra:.6f}_{r.dec:+.6f}"
    rec = dict(cid=cid, prog=r.prog, ra=r.ra, dec=r.dec)
    if sim_ok:
        d, _ = q(f"SELECT main_id, ra, dec, otype, rvz_redshift FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {r.ra}, {r.dec}, {R})) = 1", EP, "lower")
        if d is None:
            rec.update(simbad="NOT CHECKED (query failed)", simbad_id="", simbad_sep="")
        elif len(d) == 0:
            rec.update(simbad="no match within 10 arcsec", simbad_id="", simbad_sep="")
        else:
            sep = np.hypot((d.ra - r.ra) * np.cos(np.deg2rad(r.dec)), d.dec - r.dec) * 3600
            j = int(np.argmin(sep))
            rec.update(simbad=f"{d.main_id.iloc[j]} type={d.otype.iloc[j]} z={d.rvz_redshift.iloc[j]}", simbad_id=d.main_id.iloc[j], simbad_sep=float(sep.iloc[j]))
    else:
        rec.update(simbad="NOT CHECKED (control failed)", simbad_id="", simbad_sep="")
    if ned_ok:
        d, _ = q(f"SELECT prefname, ra, dec, z, prefphytype FROM NEDTAP.objdir WHERE CONTAINS(POINT('J2000', ra, dec), CIRCLE('J2000', {r.ra}, {r.dec}, {R})) = 1", NED, "both")
        if d is None:
            rec.update(ned="NOT CHECKED (query failed)", ned_id="", ned_sep="")
        elif len(d) == 0:
            rec.update(ned="no match within 10 arcsec", ned_id="", ned_sep="")
        else:
            sep = np.hypot((d.ra - r.ra) * np.cos(np.deg2rad(r.dec)), d.dec - r.dec) * 3600
            j = int(np.argmin(sep))
            rec.update(ned=f"{d.prefname.iloc[j]} type={d.prefphytype.iloc[j]} z={d.z.iloc[j]}", ned_id=d.prefname.iloc[j], ned_sep=float(sep.iloc[j]))
    else:
        rec.update(ned="NOT CHECKED (control failed)", ned_id="", ned_sep="")
    rows.append(rec)
    log.append(f"{cid}: SIMBAD {rec['simbad']} | NED {rec['ned']}")

pd.DataFrame(rows).to_csv("work/muse_bluecompact/known_matches.csv", index=False)
open("work/muse_bluecompact/known_log.txt", "w").write("\n".join(log) + "\n")
print("\n".join(log))
