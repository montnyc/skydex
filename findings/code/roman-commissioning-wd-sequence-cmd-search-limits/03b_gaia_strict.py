import os
for _k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_k]="1"
import numpy as np, pandas as pd
for prog in (1062,1084):
    o=pd.read_csv(f"work/muse_wdseq/results/gaia_wd_calib_{prog}.csv")
    print(prog, list(o.columns)[:40])
    s=o[(o.MG>9.5)&(o.bp_rp<1.0)&(o.parallax>3)].copy()
    print(f"{prog} strict GaiaWD matched n={len(s)}")
    if len(s):
        for a in ["f062","f087","f106"]:
            if f"m_{a}" in s:
                c=s[f"m_{a}"]-s["m_f158"]
                print(f" {a}-f158 finite={int(np.isfinite(c).sum())} q0/25/50/75/100={np.round(np.nanquantile(c,[0,.25,.5,.75,1]),2) if np.isfinite(c).sum() else 'na'}")
        cols=[c for c in ["phot_g_mean_mag","bp_rp","MG","parallax","m_f158","ext_f158","m_f062","m_f087","m_f106"] if c in s.columns]
        print(s[cols].to_string())
