import os
for _k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_k]="1"
import numpy as np, pandas as pd, requests, time, math
UA={"User-Agent":"muse-wdseq/1.0"}
def tap(ep,adql):
    url=ep+"?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY="+requests.utils.quote(adql)
    r=requests.get(url,headers=UA,timeout=120); r.raise_for_status(); return r.text
def cone(ep,ra,dec,rad):
    h=rad/3600.0
    adql=f"SELECT TOP 50 main_id, otype, ra, dec, pmra, pmdec, plx_value FROM basic WHERE ra BETWEEN {ra-h:.6f} AND {ra+h:.6f} AND dec BETWEEN {dec-h:.6f} AND {dec+h:.6f}"
    txt=tap(ep,adql); lines=[l for l in txt.strip().splitlines() if l.strip()]
    if len(lines)<2: return []
    out=[]
    for ln in lines[1:]:
        parts=[p.strip().strip(chr(34)) for p in ln.split(",")]
        try: r2=float(parts[2]); d2=float(parts[3])
        except Exception: continue
        sep=math.hypot((r2-ra)*math.cos(math.radians(dec)),d2-dec)*3600
        if sep<=rad: out.append((sep,ln))
    return sorted(out)
ENDPOINTS=["https://simbad.harvard.edu/simbad/sim-tap/sync","https://simbad.cds.unistra.fr/simbad/sim-tap/sync"]
log=[]; ctrl_ok=False; EP=None
for ep in ENDPOINTS:
    try:
        r=cone(ep,301.564,44.457,30)
        log.append(f"CONTROL {ep} KIC8462852 cone30as rows={len(r)} {r[:1]}")
        if r and min(s for s,_ in r)<2.0: ctrl_ok=True; EP=ep; break
    except Exception as e:
        log.append(f"CONTROL {ep} FAILED {type(e).__name__}: {e}")
print("\n".join(log),flush=True)
rows=[]
for prog in (1062,1084):
    s=pd.read_csv(f"work/muse_wdseq/results/pixel_sample_{prog}.csv")
    for _,x in s.iterrows():
        rec=dict(prog=prog,ra=float(x.ra),dec=float(x.dec),sample_kind=x.sample_kind)
        if not ctrl_ok:
            rec["simbad"]="not checked - SIMBAD TAP control failed (see log)"; rows.append(rec); continue
        try:
            r=cone(EP,float(x.ra),float(x.dec),5)
            rec["simbad_n5"]=len(r); rec["simbad"]=" | ".join(f"{sep:.1f}as {ln}" for sep,ln in r[:3]) if r else "no rows within 5 arcsec"
        except Exception as e:
            rec["simbad"]=f"not checked - query error {type(e).__name__}: {e}"
        rows.append(rec); time.sleep(0.3)
pd.DataFrame(rows).to_csv("work/muse_wdseq/results/simbad_pixel_sample.csv",index=False)
open("work/muse_wdseq/results/simbad_log.txt","w").write("\n".join(log)+"\n")
for r in rows: print(r)
print("DONE08 ctrl_ok=",ctrl_ok)
