import os
for _k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_k]="1"
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
OUT="work/muse_wdseq/results"
def sph(ra,dec):
    r=np.radians(np.asarray(ra,float)); d=np.radians(np.asarray(dec,float)); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(dec)]
for prog in (1062,1084):
    p=pd.read_parquet(f"{OUT}/passers_{prog}.parquet")
    p=p[p.tier.isin(["A","B"])].copy()
    g=pd.read_csv(f"work/muse_gaiaorphans/gaia/gaia_{prog}.csv")
    dt=10.8
    pmra=np.nan_to_num(g.pmra.values); pmdec=np.nan_to_num(g.pmdec.values)
    ra26=g.ra.values+(pmra*dt/3.6e6)/np.cos(np.radians(g.dec.values)); dec26=g.dec.values+pmdec*dt/3.6e6
    tree=cKDTree(sph(ra26,dec26))
    dist,idx=tree.query(sph(p.ra.values,p.dec.values),k=1)
    sep=dist*206265
    hit=sep<2.0
    gg=g.iloc[idx].reset_index(drop=True)
    p["gaia_sep"]=np.where(hit,sep,np.nan); p["gaia_source_id"]=np.where(hit,gg.source_id.values,np.nan)
    p["gaia_G"]=np.where(hit,gg.phot_g_mean_mag.values,np.nan)
    p["gaia_plx"]=np.where(hit,gg.parallax.values,np.nan); p["gaia_plxerr"]=np.where(hit,gg.parallax_error.values,np.nan)
    p["gaia_pmra"]=np.where(hit,gg.pmra.values,np.nan); p["gaia_pmdec"]=np.where(fill=np.nan_to_num(gg.pmra.values),dec=np.nan_to_num(gg.pmdec.values)) if False else np.where(hit,gg.pmdec.values,np.nan)
    p["gaia_pmdec"]=np.where(hit,gg.pmdec.values,np.nan)
    p["gaia_bp_rp"]=np.where(hit,(gg.phot_bp_mean_mag-gg.phot_rp_mean_mag).values,np.nan)
    plx=p.gaia_plx.values; G=p.gaia_G.values
    with np.errstate(invalid="ignore",divide="ignore"):
        MG=G+5*np.log10(plx/1000.0)+5
    p["gaia_MG"]=MG
    snr=plx/p.gaia_plxerr.values
    support=np.zeros(len(p),bool); refute=np.zeros(len(p),bool)
    mhit=hit&np.isfinite(plx)&(p.gaia_plxerr.values>0)
    support[mhit]=(snr[mhit]>3)&(MG[mhit]>9.5)&(p.gaia_bp_rp.values[mhit]<1.0)&(plx[mhit]>3)
    refute[mhit]=(((MG[mhit]<6)&(p.gaia_bp_rp.values[mhit]<0.8))|((p.gaia_bp_rp.values[mhit]>1.2)&(MG[mhit]<8)))&(snr[mhit]>3)
    p["gaia_support"]=support; p["gaia_refute"]=refute
    p.to_parquet(f"{OUT}/passers_gaia_{prog}.parquet",index=False)
    print(prog,"TierAB passers",len(p),"gaia_match<2as",int(hit.sum()),"support",int(support.sum()),"refute",int(refute.sum()))
    for t in "AB":
        q=p[p.tier==t]; print(f"  tier{t} n={len(q)} match={int((q.gaia_sep.notna()).sum())} support={int(q.gaia_support.sum())} refute={int(q.gaia_refute.sum())} nn<1as={int((q.nn_parent_arcsec<1.0).sum())}")
    sup=p[p.gaia_support]
    if len(sup):
        print(sup[["ra","dec","m_f158","C1","C2","tier","gaia_G","gaia_bp_rp","gaia_MG","gaia_plx","nn_parent_arcsec"]].to_string())
print("DONE06")
