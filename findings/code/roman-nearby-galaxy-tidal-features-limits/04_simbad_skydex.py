import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import requests, pandas as pd, datetime, subprocess, sys
UA = {"User-Agent": "python-requests muse_tidalhosts"}
URL = "https://simbad.harvard.edu/simbad/sim-tap/sync"

def tap(q):
    r = requests.get(URL, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
                     headers=UA, timeout=90)
    r.raise_for_status()
    return r.text.strip()

# usage: 04_simbad_skydex.py <csv-with-ra,dec,id> [radius_arcsec]
# Cones at each row position + must-return control (NGC 1433 host).
src = sys.argv[1]; radius = float(sys.argv[2]) if len(sys.argv) > 2 else 120.0
df = pd.read_csv(src)
rdeg = radius / 3600.0
out = []
ctl = tap("SELECT TOP 5 main_id, ra, dec, otype FROM basic WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',55.506354,-47.222014,0.05))=1")
print("CONTROL (must return NGC 1433):\n", ctl, flush=True)
out.append(dict(id="CONTROL_NGC1433", ra=55.506354, dec=-47.222014, simbad=ctl.replace("\n", " | ")))
for _, r in df.iterrows():
    ra, dec = float(r.ra), float(r.dec)
    q = (f"SELECT TOP 200 main_id, ra, dec, otype FROM basic WHERE "
         f"CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.6f},{dec:.6f},{rdeg:.5f}))=1")
    try:
        txt = tap(q)
    except Exception as e:
        txt = f"ERROR {e!r}"
    print(r.id if "id" in r else ra, txt[:400], flush=True)
    out.append(dict(id=str(r.get("id", "")), ra=ra, dec=dec, simbad=txt.replace("\n", " | ")))
O = pd.DataFrame(out)
O.to_csv("work/muse_tidalhosts/results/simbad_cones.csv", index=False)
# Skydex cones via match.py (no rebuild)
rows = [[str(r.get("id", "")), float(r.ra), float(r.dec)] for _, r in df.iterrows()]
with open("work/muse_tidalhosts/results/skydex_cones.txt", "w") as fh:
    fh.write(f"match.py run {datetime.datetime.now(datetime.UTC).isoformat()} radius {radius} arcsec\n")
    for idv, ra, dec in rows:
        p = subprocess.run([".venv/bin/python", "code/skydex/match.py", str(ra), str(dec), str(radius)],
                           capture_output=True, text=True, timeout=300)
        fh.write(f"\n=== {idv} {ra} {dec} ===\n{p.stdout}\n{p.stderr}\n")
print("done", datetime.datetime.now(datetime.UTC).isoformat())
