"""Corrected on-disk VSX PFAC-box count. The 04 first parse (tsv without
comment handling) returned rows=0 for these VizieR-comment files; this
reparse supersedes it (same flaw disclosed by muse_pfaceclipse)."""
import os
for _k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"): os.environ[_k]="1"
import glob, pandas as pd
ROOT="."; lines=[]
def say(s): print(s,flush=True); lines.append(str(s))
say("CORRECTED VSX on-disk PFAC-box count (comment-aware reparse; supersedes rows=0 above)")
tot=0; totin=0
for fn in sorted(glob.glob(f"{ROOT}/work/bulge/ext/vsx_*.tsv")+glob.glob(f"{ROOT}/work/lmcvar/ext/vsx.tsv")):
    try:
        df=pd.read_csv(fn,sep="\t",comment="#",low_memory=False)
        cols={c.lower():c for c in df.columns}
        ra=cols.get("raj2000"); dec=cols.get("dej2000")
        if ra is None: say(f"{fn}: cols={list(df.columns)[:10]} no RAJ2000"); continue
        inb=int(((pd.to_numeric(df[ra],errors='coerce')>=263.0)&(pd.to_numeric(df[ra],errors='coerce')<=265.6)&(pd.to_numeric(df[dec],errors='coerce')>=72.8)&(pd.to_numeric(df[dec],errors='coerce')<=73.6)).sum()); tot+=len(df); totin+=inb
        say(f"{fn}: rows={len(df)} cols_ra={ra} cols_dec={dec} in_PFAC_box={inb}")
    except Exception as e: say(f"{fn}: UNREADABLE {type(e).__name__}: {e}")
say(f"TOTAL bulge+LMC VSX on-disk rows={tot} in PFAC box (263.0-265.6,72.8-73.6)={totin}")
say("VSX per-object for PFAC passers: NOT CHECKED (on-disk tables do not cover PFAC; no rows in box)" if totin==0 else "VSX rows exist in box; see counts")
with open(f"{ROOT}/work/muse_microlens/results/catalogue_checks.log","a") as f: f.write("\n".join(lines)+"\n")
