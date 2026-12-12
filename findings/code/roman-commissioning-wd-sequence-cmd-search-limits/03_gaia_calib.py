import os
for _k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_k]="1"
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
def sph(ra,dec):
    r=np.radians(ra); d=np.radians(dec); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
for prog in (1062,1084):
    d=pd.read_parquet(f"work/muse_wdseq/results/calib_{prog}.parquet")
    # clean point subset for locus stats
    blue="f062" if prog==1062 else "f087"
    print(f"=== {prog} locus nanquantile point ext_f158<0.2 sn_blue>=10 sn158>=10 finite")
    for lo,hi in [(18,20),(20,22),(22,24),(24,26)]:
        m=(d.m_f158>=lo)&(d.m_f158<hi)&(d.ext_f158<0.2)&(d[f"sn_{blue}"]>=10)&(d.sn_f158>=10)&np.isfinite(d[f"m_{blue}"])&np.isfinite(d.m_f106)
        s=d[m]
        if len(s)<20: print(prog,lo,hi,len(s)); continue
        for nm,c in [(f"{blue}-f158",s[f"m_{blue}"]-s.m_f158),("f106-f158",s.m_f106-s.m_f158),("f129-f158",s.m_f129-s.m_f158)]:
            print(f" {prog} {lo}-{hi} n={len(s)} {nm} q01/05/25/50/75/95={np.round(np.nanquantile(c,[.01,.05,.25,.5,.75,.95]),2)}")
    # Gaia WD subset
    g=pd.read_csv(f"work/muse_gaiaorphans/gaia/gaia_{prog}.csv")
    g=g[np.isfinite(g.parallax)&(g.parallax>2)&(g.parallax/g.parallax_error>5)&(g.phot_g_mean_mag<21)].copy()
    g["bp_rp"]=g.phot_bp_mean_mag-g.phot_rp_mean_mag
    g["MG"]=g.phot_g_mean_mag+5*np.log10(g.parallax/1000.0)+5
    wd=g[(g.MG>7)&(g.bp_rp<1.5)&(g.bp_rp>-1)].copy()
    print(f"{prog} Gaia plx>2 snr>5 G<21 n={len(g)} probableWD MG>7 BP-RP<1.5 n={len(wd)}")
    print(wd[["phot_g_mean_mag","bp_rp","MG","parallax"]].describe().round(2).to_string())
    # propagate Gaia 2016.0 -> 2026.75 approx Roman epoch (use 2026.8)
    dt=10.8
    wd["ra26"]=wd.ra + (wd.pmra*dt/3.6e6)/np.cos(np.radians(wd.dec))
    wd["dec26"]=wd.dec + wd.pmdec*dt/3.6e6
    # match to parent (all rows with finite m158)
    dd=d[np.isfinite(d.m_f158)].reset_index(drop=True)
    tree=cKDTree(sph(dd.ra.values,dd.dec.values))
    dist,idx=tree.query(sph(wd.ra26.values,wd.dec26.values),k=1)
    sep=dist*206265
    wd["sep_arcsec"]=sep; wd["roman_idx"]=idx
    m=wd[sep<2.0].copy()
    print(f"{prog} GaiaWD matched <2arcsec (PM-propagated) n={len(m)}")
    r=dd.iloc[m.roman_idx.values].reset_index(drop=True)
    out=pd.concat([m.reset_index(drop=True),r],axis=1)
    out.to_csv(f"work/muse_wdseq/results/gaia_wd_calib_{prog}.csv",index=False)
    if len(out):
        for f in ["f062","f087","f106","f129","f158","f184"]:
            col=f"m_{f}"
            if col in out: print(f"  {prog} GaiaWD matched m_{f} finite={np.isfinite(out[col]).sum()} median={np.nanmedian(out[col]):.2f}")
        if prog==1062:
            c=out.m_f062-out.m_f158; print("  col f062-f158 q05/25/50/75/95",np.round(np.nanquantile(c,[.05,.25,.5,.75,.95]),2))
            c=out.m_f106-out.m_f158; print("  col f106-f158 q",np.round(np.nanquantile(c,[.05,.25,.5,.75,.95]),2))
        else:
            c=out.m_f087-out.m_f158; print("  col f087-f158 q",np.round(np.nanquantile(c,[.05,.25,.5,.75,.95]),2))
            c=out.m_f106-out.m_f158; print("  col f106-f158 q",np.round(np.nanquantile(c,[.05,.25,.5,.75,.95]),2))
        print(out[["ra","dec","phot_g_mean_mag","bp_rp","MG","parallax","sep_arcsec","m_f158","ext_f158"]].head(20).to_string())
