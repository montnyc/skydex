import os
for _k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_k]="1"
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
rng=np.random.default_rng(20261212)
OUT="work/muse_wdseq/results"
def sph(ra,dec):
    r=np.radians(ra); d=np.radians(dec); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
def tier(m):
    return np.where((m>=18)&(m<23),"A",np.where((m>=23)&(m<25),"B",np.where((m>=25)&(m<26.5),"C","out")))
rows=[]; cutflow=[]
for prog in (1062,1084):
    d=pd.read_parquet(f"{OUT}/calib_{prog}.parquet")
    if prog==1062:
        req=[("f062",10),("f158",10),("f106",8)]; c1f,c2f="f062","f106"; box1=(-2.0,0.30); box2hi=0.10
    else:
        req=[("f106",10),("f158",10)]; c1f,c2f="f106","f087"; box1=(-1.5,0.10); box2hi=None
    m = np.isfinite(d.m_f158.values) & (d.m_f158.values>=15) & (d.m_f158.values<28)
    for f,snmin in req:
        m &= np.isfinite(d[f"m_{f}"].values) & (d[f"psf_{f}"].values>0) & (d[f"sn_{f}"].values>=snmin) & (d[f"ndet_{f}"].values>=1)
    m &= (d.ext_f158.values<0.20) & (d[f"ext_{c1f}"].values<0.20)
    s=d[m].copy()
    s["tier"]=tier(s.m_f158.values)
    s["C1"]=s[f"m_{c1f}"].values-s.m_f158.values
    s["C2"]=s[f"m_{c2f}"].values-s.m_f158.values if f"m_{c2f}" in s else np.nan
    cutflow.append(dict(prog=prog,parent_rows=len(d),clean_rows=len(s),
        frac_flag158_nonzero=float(np.mean(s.flag_f158.values!=0)),frac_bit30=float(np.mean(((s.flag_f158.values.astype(np.int64)>>30)&1)==1)),frac_bit0=float(np.mean((s.flag_f158.values.astype(np.int64)&1)==1))))
    print(prog,"parent",len(d),"clean",len(s),cutflow[-1],flush=True)
    for t in "ABC":
        st=s[s.tier==t]
        def inbox(c1,c2):
            b=(c1>=box1[0])&(c1<=box1[1])
            if prog==1062: b &= (c2<=0.10)&(c2>=-1.5)
            else: b &= ~np.isfinite(c2) | (c2<=0.30)
            return b
        real=inbox(st.C1.values,st.C2.values)
        ctrls={}
        for sh in (+0.7,-0.7,+1.4):
            ctrls[f"shift{sh:+.1f}"]=int(inbox(st.C1.values+sh,st.C2.values).sum()) if False else int(inbox(st.C1.values-sh,st.C2.values).sum())
            # NOTE: shifting box by +sh in colour == evaluating sources at C1-sh; labelled by box shift
        scr=[]
        c1v=st.C1.values.copy(); c2v=st.C2.values.copy()
        for i in range(20):
            p=rng.permutation(len(st)); scr.append(int(inbox(c1v[p],c2v).sum()))
        print(f" {prog} tier{t} clean_n={len(st)} real={int(real.sum())} ctrls={ctrls} scramble20_mean={np.mean(scr):.1f} std={np.std(scr):.1f} min={min(scr)} max={max(scr)}",flush=True)
        rows.append(dict(prog=prog,tier=t,clean_n=len(st),real=int(real.sum()),shift_p07=ctrls["shift+0.7"],shift_m07=ctrls["shift-0.7"],shift_p14=ctrls["shift+1.4"],scramble_mean=float(np.mean(scr)),scramble_std=float(np.std(scr))))
    # extended-source gauge (same colours, ext_f158>=0.5, sn cuts only)
    me=np.isfinite(d.m_f158.values)&(d.ext_f158.values>=0.5)
    for f,snmin in req:
        me &= np.isfinite(d[f"m_{f}"].values)&(d[f"psf_{f}"].values>0)&(d[f"sn_{f}"].values>=snmin)
    e=d[me].copy(); e["tier"]=tier(e.m_f158.values); e["C1"]=e[f"m_{c1f}"].values-e.m_f158.values; e["C2"]=e[f"m_{c2f}"].values-e.m_f158.values
    for t in "ABC":
        et=e[e.tier==t]
        b=(et.C1.values>=box1[0])&(et.C1.values<=box1[1])
        if prog==1062: b&=(et.C2.values<=0.10)
        else: b&=~np.isfinite(et.C2.values)|(et.C2.values<=0.30)
        print(f" {prog} EXTGAUGE tier{t} n={len(et)} inbox={int(b.sum())}",flush=True)
        rows[-1] if False else None
        cutflow.append(dict(prog=prog,kind="extgauge",tier=t,n=len(et),inbox=int(b.sum())))
    # passers all tiers
    b=(s.C1.values>=box1[0])&(s.C1.values<=box1[1])
    if prog==1062: b&=(s.C2.values<=0.10)&(s.C2.values>=-1.5)
    else: b&=~np.isfinite(s.C2.values)|(s.C2.values<=0.30)
    p=s[b].copy()
    p["prog"]=prog
    # nn distance in parent (finite m158)
    dd=d[np.isfinite(d.m_f158.values)].reset_index(drop=True)
    tree=cKDTree(sph(dd.ra.values,dd.dec.values))
    dist,_idx=tree.query(sph(p.ra.values,p.dec.values),k=2)
    p["nn_parent_arcsec"]=dist[:,1]*206265
    p.to_parquet(f"{OUT}/passers_{prog}.parquet",index=False)
    print(prog,"passers",len(p),p.tier.value_counts().to_dict(),flush=True)
    # Gaia strict control recovery (from calib file, strict def in RULES sec5)
    gw=pd.read_csv(f"{OUT}/gaia_wd_calib_{prog}.csv")
    gw=gw[(gw.MG>9.5)&(gw.bp_rp<1.0)&(gw.parallax>3)]
    # check inbox using roman cols in gw (m_*)
    if len(gw):
        c1=gw[f"m_{c1f}"].values-gw.m_f158.values; c2=gw[f"m_{c2f}"].values-gw.m_f158.values
        bb=(c1>=box1[0])&(c1<=box1[1])&np.isfinite(c1)
        if prog==1062: bb&=(c2<=0.10)
        else: bb&=~np.isfinite(c2)|(c2<=0.30)
        # also clean? ext<0.2 and tier in ABC and m>=18
        bb&=(gw.ext_f158.values<0.2)&(gw.m_f158.values>=18)
        print(f" {prog} GAIASTRICT matched={len(gw)} inbox_clean={int(bb.sum())} ids={gw.source_id.values[bb].tolist()}",flush=True)
        cutflow.append(dict(prog=prog,kind="gaia_strict",matched=len(gw),inbox=int(bb.sum())))
pd.DataFrame(rows).to_csv(f"{OUT}/counts_by_tier.csv",index=False)
pd.DataFrame(cutflow).to_csv(f"{OUT}/cutflow.csv",index=False)
print("DONE04")
