import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import numpy as np, pandas as pd, requests, csv, io, urllib.parse, time, subprocess
V=pd.read_csv('work/muse_triplets/pixel_verdicts.csv')
# unique members
U=V.drop_duplicates('sid').copy()
def sep_as(ra1,dec1,ra2,dec2):
    return 3600*np.hypot((np.asarray(ra1)-np.asarray(ra2))*np.cos(np.radians(np.asarray(dec2))), np.asarray(dec1)-np.asarray(dec2))
M=pd.read_csv('work/muse_mergers/classifications.csv'); M=M[M.prog==1084]
C=pd.read_csv('work/muse_mergers/clear.csv')
# PR819 overlap member set
try:
    S819=pd.read_csv('work/muse_galaxypairs/system_verdicts.csv')
    s819=set()
    for m in S819.members.astype(str): s819.update(int(x) for x in m.split(';') if x.strip().isdigit())
except Exception as e:
    s819=set(); print('PR819 overlap read fail',e)
hits=[]
for r in U.itertuples():
    d=sep_as(r.ra,r.dec,M.ra.values,M.dec.values); j=int(np.argmin(d)) if len(d) else -1
    h=f"{M.code.values[j]}@{d[j]:.1f}as" if j>=0 and d[j]<10 else f"none<10as nearest {d[j]:.1f}as" if j>=0 else "no1084rows"
    dc=sep_as(r.ra,r.dec,C.ra.values,C.dec.values); jc=int(np.argmin(dc))
    h+=f" | clear:{C.code.values[jc]}@{dc[jc]:.0f}as" if dc[jc]<10 else ""
    h+=f" | PR819member={'yes' if int(r.sid) in s819 else 'no'}"
    hits.append(h)
U['mergers_match_10as']=hits
U.rename(columns={'sid':'id'})[['id','ra','dec']].to_csv('work/muse_triplets/skydex_input.csv',index=False)
r=subprocess.run([".venv/bin/python","code/skydex/match.py","--csv","work/muse_triplets/skydex_input.csv","--ra-col","ra","--dec-col","dec","--id-col","id","--radius","10","--out","work/muse_triplets/skydex_matches.csv"],capture_output=True,text=True)
print('skydex rc',r.returncode); print(r.stdout[-3000:]); print(r.stderr[-1000:])
sky=""
try: sky=open('work/muse_triplets/skydex_matches.csv').read()
except Exception as e: sky=f'FAIL {e}'
H={"User-Agent":"astro-catalog-client/1.0"}
def tap(q):
    url="https://simbad.harvard.edu/simbad/sim-tap/sync?"+urllib.parse.urlencode({"request":"doQuery","lang":"ADQL","query":q,"format":"csv"})
    rr=requests.get(url,headers=H,timeout=120)
    if rr.status_code!=200: return f"HTTP {rr.status_code}"
    txt=rr.text.strip()
    return list(csv.DictReader(io.StringIO(txt))) if txt else []
try:
    ctrl=tap("SELECT main_id, ra, dec, otype FROM basic WHERE main_id='NGC 6543'")
except Exception as e:
    ctrl=f'FAIL {e}'
print('SIMBAD CONTROL',ctrl,flush=True)
srows=[]
for r in U.itertuples():
    q=f"SELECT TOP 5 main_id, ra, dec, otype FROM basic WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra},{r.dec},{10/3600}))"
    try: res=tap(q)
    except Exception as e: res=f'FAIL {e}'
    srows.append(dict(sid=int(r.sid),simbad_10as=str(res))); print(int(r.sid),res,flush=True); time.sleep(0.3)
U['simbad_10as']=[x['simbad_10as'] for x in srows]
# known-group suspect per triple: any member SIMBAD otype in ClG/CGG/GClG or main_id containing group/cluster markers
def group_suspect(resstr):
    t=str(resstr)
    return any(k in t for k in ["'ClG'","'CGG'","ClG","CGG","[SPD2011]","[SDSSCGB","NSC J","ClG "])
gmap={}
for x in srows: gmap[x['sid']]=group_suspect(x['simbad_10as'])
V['simbad_10as']=[next((x['simbad_10as'] for x in srows if x['sid']==s),'not checked') for s in V.sid]
V['group_suspect_member']=[bool(gmap.get(int(s),False)) for s in V.sid]
triple_suspect=V.groupby('sysidx')['group_suspect_member'].max()
V['triple_known_group_suspect']=[bool(triple_suspect.get(si,False)) for si in V.sysidx]
mm=dict(zip(U.sid,U.mergers_match_10as))
V['mergers_match_10as']=[mm.get(s,'') for s in V.sid]
V.to_csv('work/muse_triplets/pixel_verdicts_checked.csv',index=False)
with open('work/muse_triplets/simbad_log.txt','w') as f:
    f.write(f'control NGC6543 2026-12-12: {ctrl}\nskydex_matches.csv---\n{sky}\n')
    for x in srows: f.write(f"{x['sid']}: {x['simbad_10as']}\n")
    f.write(f"\nknown-group suspect triples (sysidx): {[int(k) for k,v in triple_suspect.items() if v]}\n")
print('done',len(V),len(U))
