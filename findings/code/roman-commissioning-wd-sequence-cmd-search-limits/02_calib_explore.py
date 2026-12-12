import os
for _k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_k]="1"
import numpy as np, pandas as pd, pyarrow.parquet as pq, glob
def mag(f): return 31.4-2.5*np.log10(f)
def load(prog, filts):
    cols=["ra","dec","cell"]+[f"{p}_{f}" for f in filts for p in ("psf","f2","e2","ext","flag","ndet","ncov","snmax","r50")]
    cols=[c for c in cols if c in pq.ParquetFile(sorted(glob.glob(f"work/highz/master/{prog}_*.parquet"))[0]).schema_arrow.names]
    dfs=[]
    for fn in sorted(glob.glob(f"work/highz/master/{prog}_*.parquet")):
        dfs.append(pq.read_table(fn, columns=cols).to_pandas())
    d=pd.concat(dfs, ignore_index=True)
    print(prog, "rows", len(d), "cells", d.cell.nunique(), "ra", d.ra.min(), d.ra.max(), "dec", d.dec.min(), d.dec.max(), flush=True)
    return d
for prog, filts, blue in [(1062,["f062","f087","f106","f129","f158","f184"],"f062"),(1084,["f087","f106","f129","f158","f184"],"f087")]:
    d=load(prog, filts)
    for f in filts:
        d[f"m_{f}"]=mag(d[f"psf_{f}"].values)
        d[f"sn_{f}"]=d[f"f2_{f}"].values/d[f"e2_{f}"].values
    # bright calibration: ext157 small, sn>=20 both, mag158 18-22
    print(f"--- {prog} ext_f158 quantiles", np.nanquantile(d.ext_f158,[0,.5,.8,.9,.95,.99,1]))
    for lo,hi in [(17,19),(19,21),(21,23),(23,25),(25,27)]:
        m=(d.m_f158>=lo)&(d.m_f158<hi)&(d.ext_f158<0.2)&(d[f"sn_{blue}"]>=10)&(d.sn_f158>=10)&(d[f"psf_{blue}"]>0)
        s=d[m]
        if len(s)==0: print(prog,lo,hi,"n=0"); continue
        c=s[f"m_{blue}"]-s.m_f158; c2=s.m_f106-s.m_f158
        print(f"{prog} mag158 {lo}-{hi} n={len(s)} col_{blue}-f158 q05/25/50/75/95={np.round(np.quantile(c,[.05,.25,.5,.75,.95]),2)} col_f106-f158={np.round(np.quantile(c2,[.05,.25,.5,.75,.95]),2)} ext_med={s.ext_f158.median():.3f}")
    # flag bit costs in bright sample
    m=(d.m_f158>=19)&(d.m_f158<24)&(d.ext_f158<0.2)
    s=d[m]; print(prog,"bright flag_bit30_frac", float(np.mean((s.flag_f158.values.astype(np.int64)>>30)&1)), "bit0", float(np.mean(s.flag_f158.values.astype(np.int64)&1)), "n", len(s))
    d.to_parquet(f"work/muse_wdseq/results/calib_{prog}.parquet", index=False)
