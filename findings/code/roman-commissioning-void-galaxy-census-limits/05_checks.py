import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
"""Catalogue checks for highlighted galaxies: SIMBAD Harvard TAP (control first),
Skydex match.py on existing index, DESI local table match (1084 only, 2 arcsec).
Failures recorded as not checked. usage: 05_checks.py"""
import io, time, subprocess, warnings
warnings.simplefilter("ignore")
import numpy as np, pandas as pd, requests
V=pd.read_csv("work/muse_voids/pixel_verdicts.csv")
def sep_as(ra1,dec1,ra2,dec2):
    return 3600*np.hypot((np.asarray(ra1)-np.asarray(ra2))*np.cos(np.radians(np.asarray(dec2))),np.asarray(dec1)-np.asarray(dec2))
UA={"User-Agent":"python-requests"}
Q=chr(39)
def tap(q):
    url="https://simbad.harvard.edu/simbad/sim-tap/sync"
    rr=requests.post(url,data=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=q),headers=UA,timeout=180)
    if rr.status_code!=200 or rr.text.lstrip().startswith("<"): return None,rr.status_code
    try: return pd.read_csv(io.StringIO(rr.text)),200
    except Exception as e: return None,str(e)
log=[]
ctrl,st=tap("SELECT main_id, ra, dec, otype FROM basic WHERE main_id="+Q+"NGC 6543"+Q)
if ctrl is not None and len(ctrl)>0:
    log.append("SIMBAD CONTROL OK via Harvard TAP: NGC 6543 returned %d row(s): %s (%s)"%(len(ctrl),ctrl.main_id.iloc[0],ctrl.otype.iloc[0]))
    url_ok=True
else:
    log.append("SIMBAD CONTROL FAILED status %s: SIMBAD NOT CHECKED"%(st,))
    url_ok=False
rows=[]
for r in V.itertuples():
    if not url_ok:
        rows.append(dict(code=r.code,simbad_10as="NOT CHECKED (control failed)")); continue
    q="SELECT TOP 5 main_id, ra, dec, otype FROM basic WHERE 1=CONTAINS(POINT("+Q+"ICRS"+Q+",ra,dec),CIRCLE("+Q+"ICRS"+Q+",%r,%r,%r))"%(r.ra,r.dec,10/3600)
    d,st2=tap(q); time.sleep(0.3)
    if d is None:
        rows.append(dict(code=r.code,simbad_10as="NOT CHECKED status %s"%(st2,))); log.append("%s SIMBAD NOT CHECKED %s"%(r.code,st2)); continue
    if len(d):
        s="; ".join("%s (%s, %.1fas)"%(a,b,c) for a,b,c in zip(d.main_id,d.otype,sep_as(r.ra,r.dec,d.ra.values,d.dec.values)))
    else:
        s="no match within 10 arcsec"
    rows.append(dict(code=r.code,simbad_10as=s)); print(r.code,s,flush=True)
S=pd.DataFrame(rows)
try:
    D=pd.read_csv("work/highz/spec/field_redshifts_desi.csv")
    print("DESI cols",list(D.columns)[:20],"n",len(D),flush=True)
    ra_c=[c for c in ["mean_fiber_ra","ra","target_ra"] if c in D.columns][0]
    dec_c=[c for c in ["mean_fiber_dec","dec","target_dec"] if c in D.columns][0]
    zcols=[c for c in D.columns if c.lower()=="z" or "redshift" in c.lower()]
    zcol=zcols[0] if zcols else None
    drows=[]
    for r in V.itertuples():
        if str(r.prog)!="1084":
            drows.append(dict(code=r.code,desi_2as="not checked (no local DESI table for this field)")); continue
        d=sep_as(r.ra,r.dec,D[ra_c].values,D[dec_c].values); j=int(np.argmin(d))
        if d[j]<=2.0 and zcol:
            drows.append(dict(code=r.code,desi_2as="match %.2fas z=%s"%(d[j],D[zcol].values[j])))
        elif d[j]<=2.0:
            drows.append(dict(code=r.code,desi_2as="match %.2fas (no z column found)"%(d[j],)))
        else:
            drows.append(dict(code=r.code,desi_2as="no match within 2 arcsec (nearest %.1fas)"%(d[j],)))
    DES=pd.DataFrame(drows)
except Exception as e:
    DES=pd.DataFrame([dict(code=c,desi_2as="not checked: %s"%(e,)) for c in V.code]); log.append("DESI local table failed: %s"%(e,))
out=V.merge(S,on="code",how="left").merge(DES,on="code",how="left")
out[["code","ra","dec"]].rename(columns={"code":"id"}).to_csv("work/muse_voids/skydex_input.csv",index=False)
cp=subprocess.run([".venv/bin/python","code/skydex/match.py","--csv","work/muse_voids/skydex_input.csv","--ra-col","ra","--dec-col","dec","--id-col","id","--radius","10","--out","work/muse_voids/skydex_matches.csv"],capture_output=True,text=True)
log.append("Skydex match.py rc %s\n%s\n%s"%(cp.returncode,cp.stdout[-2500:],cp.stderr[-800:]))
try: sky=open("work/muse_voids/skydex_matches.csv").read()
except Exception as e: sky="FAIL %s"%(e,)
out.to_csv("work/muse_voids/highlighted_checked.csv",index=False)
with open("work/muse_voids/catalogue_log.txt","w") as f:
    f.write("\n".join(log)+"\n--- skydex_matches.csv ---\n"+sky+"\nDESI: 1084 local table in work/highz/spec, 2 arcsec; other fields not checked. NED: not checked.\n")
print(out[["code","prog","m158","pixel_pass","simbad_10as","desi_2as"]].to_string(index=False),flush=True)
print("done",flush=True)
