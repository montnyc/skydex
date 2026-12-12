"""Catalogue checks RULES sec.7: Skydex, on-disk VSX coverage, SIMBAD TAP control."""
import os
for _k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"): os.environ[_k]="1"
import glob, subprocess, datetime
import numpy as np, pandas as pd, requests
ROOT="."; OUT=f"{ROOT}/work/muse_microlens/results"; log=[]
def say(s): print(s,flush=True); log.append(str(s))
say(f"catalogue checks run {datetime.datetime.now(datetime.timezone.utc).isoformat()} muse_microlens RULES sec.7")
real=pd.read_csv(f"{OUT}/screen_real.csv"); passers=real[real.screen_pass==1]
say(f"screen passers: {len(passers)}")
ra_lo,ra_hi,dec_lo,dec_hi=263.0,265.6,72.8,73.6
for pat in ["work/bulge/ext/vsx_*.tsv","work/lmcvar/ext/vsx.tsv","work/m13/ext/*","work/highz/known/*"]:
    for fn in sorted(glob.glob(f"{ROOT}/{pat}")):
        if os.path.isdir(fn): continue
        try:
            df=pd.read_csv(fn,sep="\t",low_memory=False,nrows=2000000,usecols=lambda c: c.lower() in ("ra","raj2000","ra_j2000","dec","dej2000","dec_j2000"))
            if len(df.columns)>=2:
                ra_c,dec_c=df.columns[0],df.columns[1]; inb=int(((df[ra_c]>=ra_lo)&(df[ra_c]<=ra_hi)&(df[dec_c]>=dec_lo)&(df[dec_c]<=dec_hi)).sum())
                say(f"on-disk {fn}: rows={len(df)} in PFAC box={inb} cols={ra_c},{dec_c}")
            else: say(f"on-disk {fn}: no RA/Dec cols rows={len(df)}")
        except Exception as e: say(f"on-disk {fn}: UNREADABLE {type(e).__name__}: {e}")
UA={"User-Agent":"microlens-search/1.0"}
def tap(ra,dec,rad):
    q=f"SELECT TOP 5 main_id, ra, dec, otype FROM basic WHERE CONTAINS(CIRCLE('ICRS',{ra},{dec},{rad}))=1"
    return requests.get("https://simbad.harvard.edu/simbad/sim-tap/sync",params={"REQUEST":"doQuery","LANG":"ADQL","FORMAT":"csv","QUERY":q},headers=UA,timeout=120)
control_ok=False
try:
    r=tap(101.287155,-16.716116,0.01); say(f"SIMBAD TAP control Sirius HTTP={r.status_code} bytes={len(r.content)} head={r.text[:200]!r}"); control_ok=(r.status_code==200 and ("Sirius" in r.text or "SIR" in r.text.upper()))
except Exception as e: say(f"SIMBAD TAP control FAILED {type(e).__name__}: {e}")
say(f"SIMBAD control_ok={control_ok}")
rows=[]
targets=passers if len(passers) else real.sort_values("snr_best",ascending=False).head(5)
note="passers" if len(passers) else "top-5 SNR diagnostics (no passer; diagnostic only)"
say(f"lookups for {note}")
for r in targets.itertuples():
    try:
        p=subprocess.run([f"{ROOT}/.venv/bin/python",f"{ROOT}/code/skydex/match.py",str(float(r.ra)),str(float(r.dec)),"10"],capture_output=True,text=True,timeout=300,cwd=ROOT)
        say(f"Skydex rid {int(r.rid)} ra={float(r.ra):.5f} dec={float(r.dec):.5f} rc={p.returncode}: {(p.stdout+p.stderr)[:1000]}")
        rows.append(dict(rid=int(r.rid),ra=float(r.ra),dec=float(r.dec),skydex=(p.stdout+p.stderr)[:1000]))
    except Exception as e: say(f"Skydex rid {int(r.rid)} FAILED {type(e).__name__}: {e}")
    if len(passers):
        if control_ok:
            try:
                rr=tap(float(r.ra),float(r.dec),10/3600); say(f"SIMBAD rid {int(r.rid)} HTTP={rr.status_code} bytes={len(rr.content)} head={rr.text[:300]!r}")
            except Exception as e: say(f"SIMBAD rid {int(r.rid)} FAILED {type(e).__name__}: {e}")
        else: say(f"SIMBAD rid {int(r.rid)} NOT CHECKED control failed")
say("VSX per-object: on-disk coverage above; if 0 in PFAC box then NOT CHECKED for PFAC (recorded, nothing sent)")
say("SIMBAD per-object: only if control_ok and passers; else NOT CHECKED as above")
# TNS mirror for passers (AGENTS_COMMON): control must return AT2026amvp
try:
    p=subprocess.run([f"{ROOT}/.venv/bin/python",f"{ROOT}/code/skydex/tns_mirror.py","cone","263.03981","73.05540","10"],capture_output=True,text=True,timeout=300,cwd=ROOT)
    say(f"TNS mirror control rc={p.returncode}: {(p.stdout+p.stderr)[:800]}")
    if len(passers):
        for r in passers.itertuples():
            p2=subprocess.run([f"{ROOT}/.venv/bin/python",f"{ROOT}/code/skydex/tns_mirror.py","cone",str(float(r.ra)),str(float(r.dec)),"10"],capture_output=True,text=True,timeout=300,cwd=ROOT)
            say(f"TNS mirror rid {int(r.rid)} rc={p2.returncode}: {(p2.stdout+p2.stderr)[:800]}")
except Exception as e: say(f"TNS mirror FAILED {type(e).__name__}: {e}")
open(f"{OUT}/catalogue_checks.log","w").write("\n".join(log)+"\n"); pd.DataFrame(rows).to_csv(f"{OUT}/catalogue_skydex.csv",index=False)
say("DONE04")
