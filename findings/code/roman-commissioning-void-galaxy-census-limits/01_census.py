import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
"""Frozen 2D projected-underdensity census. RULES.md in work/muse_voids/ (frozen 2026-12-12
BEFORE this script was run). Reads muse_mergers parent galaxies + highz meta read-only.
usage: 01_census.py <prog>"""
import sys, glob, json, warnings
warnings.simplefilter("ignore")
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy import ndimage
from scipy.stats import ks_2samp

prog=sys.argv[1]
R_ARCMIN=4.0; GRID=1.0; SUB=0.5; COV_RAD=2.5; COV_MIN=0.90; THR=0.60; BRIGHT_M=18.5; BRIGHT_R=2.0
rng=np.random.default_rng(20261212)
os.makedirs("work/muse_voids",exist_ok=True)

G=pd.read_parquet(f"work/muse_mergers/parent_{prog}.parquet")
print(prog,"parent",len(G),flush=True)
ra0=float(np.median(G.ra.values)); dec0=float(np.median(G.dec.values))
cosd=np.cos(np.radians(dec0))
def xy_arcmin(ra,dec):
    return np.column_stack([(np.asarray(ra)-ra0)*cosd*60.0,(np.asarray(dec)-dec0)*60.0])
def inv_xy(x,y):
    return ra0+np.asarray(x)/(cosd*60.0), dec0+np.asarray(y)/60.0
XY=xy_arcmin(G.ra.values,G.dec.values)
G["x"]=XY[:,0]; G["y"]=XY[:,1]

# sky cells (F158 present) + visits per cell
meta=pd.concat([pd.read_csv(f,dtype={"visit":str}) for f in sorted(glob.glob(f"work/highz/cat/{prog}/meta_*.csv"))],ignore_index=True)
meta["filt"]=meta.filt.astype(str).str.lower()
f158=meta[meta.filt=="f158"]
cells=f158.drop_duplicates("cell")[["cell","ra_c","dec_c"]].astype({"ra_c":float,"dec_c":float})
nvis_cell=f158.groupby("cell")["visit"].nunique().rename("nvis_f158")
cells=cells.merge(nvis_cell,on="cell",how="left")
CXY=xy_arcmin(cells.ra_c.values,cells.dec_c.values)
qual=cells.nvis_f158.values>=2
ctree=cKDTree(CXY[qual])
print("cells f158",len(cells),"nvis dist",cells.nvis_f158.value_counts().sort_index().to_dict(),flush=True)

xmin,xmax=np.floor(XY[:,0].min()),np.ceil(XY[:,0].max())
ymin,ymax=np.floor(XY[:,1].min()),np.ceil(XY[:,1].max())
gx=np.arange(xmin,xmax+1e-9,GRID); gy=np.arange(ymin,ymax+1e-9,GRID)
# coverage sample points 0.5 arcmin
sx=np.arange(xmin, xmax+1e-9, SUB); sy=np.arange(ymin, ymax+1e-9, SUB)
SX,SY=np.meshgrid(sx,sy); SXY=np.column_stack([SX.ravel(),SY.ravel()])
dcell,icellq=ctree.query(SXY,k=1)
covered=dcell<=COV_RAD
SXYc=SXY[covered]
_,icell_all=cKDTree(CXY).query(SXYc,k=1)
print(f"grid {len(gx)}x{len(gy)} centres, covered sample pts {covered.sum()}/{len(SXY)}",flush=True)
# stratum of covered sample points = nvis of nearest cell
strat_s=cells.nvis_f158.values[icell_all].astype(int)
np.savez_compressed(f"work/muse_voids/footprint_{prog}.npz",sxy=SXYc,strat=strat_s,ra0=ra0,dec0=dec0,
                    cell_xy=CXY,cell_nvis=cells.nvis_f158.values,cell_ra=cells.ra_c.values,cell_dec=cells.dec_c.values)

GX,GY=np.meshgrid(gx,gy); C=np.column_stack([GX.ravel(),GY.ravel()])
stree=cKDTree(SXYc)
cov_counts=np.array([len(q) for q in stree.query_ball_point(C,r=R_ARCMIN)],dtype=float)
tot_counts=np.array([len(q) for q in stree.query_ball_point(C,r=R_ARCMIN,return_length=True)],dtype=float) if False else None
# coverage fraction: covered sample pts within R / all 0.5arcmin grid pts within R (analytic approx by subgrid count)
alltree=cKDTree(SXY[::1])
# use SXY (all sample pts) tree for denominator
atree=cKDTree(SXY)
den=np.array([len(q) for q in atree.query_ball_point(C,r=R_ARCMIN)],dtype=float)
covfrac=np.where(den>0,cov_counts/np.maximum(den,1),0.0)

bright=G[G.m158.values<BRIGHT_M]
btree=cKDTree(xy_arcmin(bright.ra.values,bright.dec.values)) if len(bright) else None
if btree is not None:
    db,_=btree.query(C,k=1)
else:
    db=np.full(len(C),np.inf)
eligible=(covfrac>=COV_MIN)&(db>BRIGHT_R)
print("eligible",int(eligible.sum()),"/",len(C),"bright excluded",int((db<=BRIGHT_R).sum()),"nbright",len(bright),flush=True)

def counts_in(xy, centres):
    t=cKDTree(xy)
    return np.array([len(q) for q in t.query_ball_point(centres,r=R_ARCMIN)],dtype=float), t

def analyse(xy_sub, label):
    N,tree=counts_in(xy_sub,C)
    Nmed=float(np.median(N[eligible])) if eligible.any() else np.nan
    void_centre=eligible&(N<=THR*Nmed)
    # bootstrap median
    vals=N[eligible]; boots=[np.median(rng.choice(vals,size=len(vals),replace=True)) for _ in range(1000)]
    bmed_sd=float(np.std(boots))
    grid_shape=(len(gy),len(gx))
    vgrid=void_centre.reshape(grid_shape)
    lab,nlab=ndimage.label(vgrid,structure=np.ones((3,3),int))
    regions=[]
    for i in range(1,nlab+1):
        msk=lab==i; ncell=int(msk.sum())
        if ncell<5: continue
        yy,xx=np.where(msk)
        cx=float(gx[xx].mean()); cy=float(gy[yy].mean())
        cra,cdec=inv_xy(cx,cy)
        idx=np.where(msk.ravel())[0]
        # union galaxies for this region
        mem=set()
        for q in tree.query_ball_point(C[idx],r=R_ARCMIN): mem.update(q)
        regions.append(dict(region_id=i,n_cells=ncell,centre_ra=float(cra),centre_dec=float(cdec),
                            mean_ratio=float(np.mean(N[idx]/Nmed)),min_ratio=float(np.min(N[idx]/Nmed)),
                            n_gal_union=len(mem)))
    # all void galaxies union
    vidx=np.where(void_centre)[0]
    mem=set()
    if len(vidx):
        for q in tree.query_ball_point(C[vidx],r=R_ARCMIN): mem.update(q)
    mem=np.array(sorted(mem),dtype=int) if mem else np.array([],dtype=int)
    return dict(label=label,N=N,Nmed=Nmed,Nmed_boot_sd=bmed_sd,void_centre=void_centre,regions=regions,member_local_idx=mem,tree=tree)

full=analyse(XY,"m<=24 parent")
sub_mask=G.m158.values<=22.0
brightlim=analyse(XY[sub_mask],"m<=22 subset")
# map brightlim members (local to subset) back to G index
bmem_global=np.where(sub_mask)[0][brightlim["member_local_idx"]] if len(brightlim["member_local_idx"]) else np.array([],dtype=int)

def magstats(idx_global):
    if len(idx_global)==0: return dict(n=0)
    vg=G.m158.values[idx_global]; allm=G.m158.values
    ks=ks_2samp(vg,allm)
    return dict(n=int(len(vg)),median_m=float(np.median(vg)),field_median_m=float(np.median(allm)),
                ks_stat=float(ks.statistic),ks_p=float(ks.pvalue),
                frac_m_le_20=float(np.mean(vg<=20)),field_frac_m_le_20=float(np.mean(allm<=20)),
                frac_m_22_24=float(np.mean((vg>22)&(vg<=24))),field_frac_22_24=float(np.mean((allm>22)&(allm<=24))))

# colour diagnostic: match to muse_clusters sample2 (all-source, deduped) within 0.6 arcsec
colour={}
try:
    S=pd.read_parquet(f"work/muse_clusters/cat/sample2_{prog}.parquet",columns=["ra","dec","C1","m158"])
    sxy=xy_arcmin(S.ra.values,S.dec.values); st2=cKDTree(sxy)
    dd,ii=st2.query(XY,k=1); ok=dd*60<=0.6
    cvals=np.where(ok,S.C1.values[ii],np.nan)
    for nm,idxg in [("full",full["member_local_idx"]),("brightlim",bmem_global)]:
        cv=cvals[idxg]; cv=cv[np.isfinite(cv)]; ca=cvals[np.isfinite(cvals)]
        colour[nm]=dict(n_matched_void=int(len(cv)),n_matched_field=int(len(ca)),
                        median_C1_void=float(np.median(cv)) if len(cv) else None,
                        median_C1_field=float(np.median(ca)) if len(ca) else None,
                        ks=float(ks_2samp(cv,ca).statistic) if len(cv) and len(ca) else None)
    print("colour match ok",colour,flush=True)
except Exception as e:
    colour=dict(error=str(e)); print("colour match failed",e,flush=True)

summ=dict(prog=prog,ra0=ra0,dec0=dec0,n_parent=int(len(G)),n_cells_f158=int(len(cells)),
    grid_nx=int(len(gx)),grid_ny=int(len(gy)),eligible=int(eligible.sum()),total_centres=int(len(C)),
    R_arcmin=R_ARCMIN,thr=THR,
    full=dict(Nmed=full["Nmed"],Nmed_boot_sd=full["Nmed_boot_sd"],n_void=int(full["void_centre"].sum()),
              void_frac_eligible=float(full["void_centre"].sum()/max(eligible.sum(),1)),
              regions=full["regions"],mag=magstats(full["member_local_idx"])),
    brightlim=dict(n_sub=int(sub_mask.sum()),Nmed=brightlim["Nmed"],Nmed_boot_sd=brightlim["Nmed_boot_sd"],
              n_void=int(brightlim["void_centre"].sum()),
              void_frac_eligible=float(brightlim["void_centre"].sum()/max(eligible.sum(),1)),
              regions=brightlim["regions"],mag=magstats(bmem_global)),
    colour=colour)
json.dump(summ,open(f"work/muse_voids/census_{prog}.json","w"),indent=1)

cent=pd.DataFrame(dict(x=C[:,0],y=C[:,1],ra=inv_xy(C[:,0],C[:,1])[0],dec=inv_xy(C[:,0],C[:,1])[1],
    covfrac=covfrac,bright_dist_arcmin=db,N_full=full["N"],N_bright=brightlim["N"],
    eligible=eligible,void_full=full["void_centre"],void_bright=brightlim["void_centre"]))
cent.to_csv(f"work/muse_voids/centres_{prog}.csv",index=False)
if True:
    G.iloc[full["member_local_idx"]].to_parquet(f"work/muse_voids/void_galaxies_{prog}.parquet",index=False)
pd.DataFrame(full["regions"]).to_csv(f"work/muse_voids/regions_{prog}.csv",index=False)
pd.DataFrame(brightlim["regions"]).to_csv(f"work/muse_voids/regions_bright_{prog}.csv",index=False)
print(json.dumps({k:summ[k] for k in ("prog","n_parent","eligible")}),flush=True)
print("full Nmed",full["Nmed"],"void",int(full["void_centre"].sum()),"regions>=5",len(full["regions"]),"voidgal",len(full["member_local_idx"]),flush=True)
print("bright Nmed",brightlim["Nmed"],"void",int(brightlim["void_centre"].sum()),"regions>=5",len(brightlim["regions"]),"voidgal",len(bmem_global),flush=True)
