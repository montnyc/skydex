import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
"""Frozen controls (RULES 2026-12-12): (a) uniform shuffle, (b) depth-stratified shuffle,
(c) random-field apertures, (d) magnitude shuffle. Seed 20261212. usage: 02_controls.py <prog>"""
import sys, json, warnings
warnings.simplefilter("ignore")
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
prog=sys.argv[1]; R=4.0; THR=0.60
rng=np.random.default_rng(20261212)
summ=json.load(open(f"work/muse_voids/census_{prog}.json"))
ra0,dec0=summ["ra0"],summ["dec0"]; cosd=np.cos(np.radians(dec0))
def xy(ra,dec): return np.column_stack([(np.asarray(ra)-ra0)*cosd*60.,(np.asarray(dec)-dec0)*60.])
G=pd.read_parquet(f"work/muse_mergers/parent_{prog}.parquet")
XY=xy(G.ra.values,G.dec.values)
cent=pd.read_csv(f"work/muse_voids/centres_{prog}.csv")
C=cent[["x","y"]].values; elig=cent.eligible.values.astype(bool)
fp=np.load(f"work/muse_voids/footprint_{prog}.npz")
SXY=fp["sxy"]; strat_s=fp["strat"]
cell_xy=fp["cell_xy"]; cell_nvis=fp["cell_nvis"].astype(int)
ctree=cKDTree(cell_xy)
_,ic_g=ctree.query(XY,k=1); strat_g=cell_nvis[ic_g]
def void_frac(xy_pts):
    t=cKDTree(xy_pts)
    N=np.array([len(q) for q in t.query_ball_point(C[elig],r=R)],dtype=float)
    med=np.median(N)
    return float(np.mean(N<=THR*med)), float(med), int(np.sum(N<=THR*med))
real_frac,real_med,real_n=void_frac(XY)
print(prog,"real voidfrac",real_frac,"n",real_n,"Nmed",real_med,flush=True)
def draw_uniform(stratified):
    if not stratified:
        idx=rng.integers(0,len(SXY),size=len(XY))
        pts=SXY[idx]+rng.uniform(-0.25,0.25,size=(len(XY),2))
        return pts
    pts=np.empty_like(XY)
    for s in np.unique(strat_g):
        mg=strat_g==s; ms=strat_s==s
        pool=SXY[ms]
        if len(pool)==0: raise RuntimeError("empty stratum")
        idx=rng.integers(0,len(pool),size=int(mg.sum()))
        pts[mg]=pool[idx]+rng.uniform(-0.25,0.25,size=(int(mg.sum()),2))
    return pts
out=dict(prog=prog,real=dict(void_frac=real_frac,n_void=real_n,Nmed=real_med))
for name,stratified in [("uniform",False),("stratified",True)]:
    fr=[]; nn=[]
    for i in range(20):
        f,m,n=void_frac(draw_uniform(stratified)); fr.append(f); nn.append(n)
        print(prog,name,i,round(f,5),n,flush=True)
    out[name]=dict(void_frac_mean=float(np.mean(fr)),void_frac_sd=float(np.std(fr)),
                   void_frac_list=fr,n_void_mean=float(np.mean(nn)),n_void_sd=float(np.std(nn)))
tree=cKDTree(XY)
Nall=np.array([len(q) for q in tree.query_ball_point(C,r=R)],dtype=float)
eidx=np.where(elig)[0]; nvoid=int(cent.void_full.sum())
draws=[]
for i in range(200):
    sel=rng.choice(eidx,size=max(nvoid,1),replace=False)
    draws.append(float(np.mean(Nall[sel])))
voidmean=float(np.mean(Nall[cent.void_full.values.astype(bool)])) if nvoid else None
out["random_apertures"]=dict(n_void_apertures=nvoid,n_draws=200,mean_count_mean=float(np.mean(draws)),
    mean_count_sd=float(np.std(draws)),void_mean_count=voidmean,
    eligible_median=float(np.median(Nall[elig])))
try:
    vg=pd.read_parquet(f"work/muse_voids/void_galaxies_{prog}.parquet") if nvoid else pd.DataFrame(columns=["m158"])
except Exception:
    vg=pd.DataFrame(columns=["m158"])
if len(vg):
    gt=cKDTree(XY); _,ii=gt.query(xy(vg.ra.values,vg.dec.values),k=1)
    allm=G.m158.values; meds=[]
    for i in range(100):
        perm=rng.permutation(allm); meds.append(float(np.median(perm[ii])))
    out["mag_shuffle"]=dict(n_void_gal=int(len(vg)),median_m_void=float(np.median(vg.m158.values)),
        shuffled_median_mean=float(np.mean(meds)),shuffled_median_sd=float(np.std(meds)))
else:
    out["mag_shuffle"]=dict(n_void_gal=0)
json.dump(out,open(f"work/muse_voids/controls_{prog}.json","w"),indent=1)
print(json.dumps(out,indent=1)[:2500],flush=True)
