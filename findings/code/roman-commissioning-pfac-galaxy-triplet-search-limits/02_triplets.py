import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import numpy as np, pandas as pd, json
from scipy.spatial import cKDTree
from astropy.cosmology import FlatLambdaCDM
cosmo=FlatLambdaCDM(H0=70,Om0=0.3)
NMAD=0.086
Pdat=pd.read_parquet('work/muse_photoz/sample_photoz.parquet')
ra_all=Pdat.ra.values; dec_all=Pdat.dec.values; z_all=Pdat.z_phot.values
dec0=np.median(dec_all); cosd=np.cos(np.radians(dec0)); ra0=np.median(ra_all)
Xall=(ra_all-ra0)*cosd*3600; Yall=(dec_all-dec0)*3600
def tier_mask(name):
    z=z_all; m=Pdat.m_f158.values
    outl=Pdat.is_outlier.fillna(False).values.astype(bool); ncol=Pdat.ncol.values
    if name=='P21': return (z>=0.06)&(z<=0.49)&(m<=21)&(ncol>=3)&(~outl)
    if name=='P22': return (z>=0.06)&(z<=0.49)&(m<=22)&(ncol>=3)&(~outl)
    raise ValueError(name)
# DA interpolation table for controls (validated vs astropy below)
zg=np.arange(0.0,0.6001,0.001)
DAg=cosmo.angular_diameter_distance(zg).to('kpc').value
def DA_interp(z): return np.interp(z,zg,DAg)
sel=zg>0.01
err=float(np.max(np.abs(DA_interp(zg[sel])-DAg[sel])/DAg[sel])); print('DA interp max rel err (z>0.01)',err,flush=True)
assert err<2e-3
def exact_theta(gi,gj,ra,dec):
    return 3600*np.hypot((ra[gi]-ra[gj])*np.cos(np.radians(dec[gj])),dec[gi]-dec[gj])
def dedupe(idx):
    """collapse theta<0.5as components within tier idx (global row positions) to smallest sid representative.
    Returns (gidx_global_rows_of_reps, rep_sid_array, ngroups_gt1, nmembers_in_gt1)"""
    xy=np.c_[Xall[idx],Yall[idx]]
    tree=cKDTree(xy); pairs=tree.query_pairs(0.5)
    parent={}
    def find(x):
        parent.setdefault(x,x)
        while parent[x]!=x:
            parent[x]=parent[parent[x]]; x=parent[x]
        return x
    def union(a,b):
        ra_,rb_=find(a),find(b)
        if ra_!=rb_: parent[max(ra_,rb_)]=min(ra_,rb_)
    sids=Pdat.sid.values
    npairs05=0
    for a,b in pairs:
        gi,gj=idx[a],idx[b]
        th=float(exact_theta(gi,gj,ra_all,dec_all))
        if th<0.5:
            npairs05+=1; union(int(sids[gi]),int(sids[gj]))
    # representative sid per member sid
    from collections import defaultdict
    groups=defaultdict(list)
    for gi in idx:
        s=int(sids[gi]); groups[find(s)].append(int(gi))
    rep_gidx=[]; ngt=0; nmem=0
    sid_to_gidx={int(sids[g]):g for g in idx}
    for root,mems in groups.items():
        r_sid=min(int(sids[g]) for g in mems)
        rep_gidx.append(sid_to_gidx[r_sid])
        if len(mems)>1: ngt+=1; nmem+=len(mems)
    rep_gidx=np.array(sorted(rep_gidx))
    return rep_gidx, npairs05, ngt, nmem
def spatial_pairs_exact(gidx, rmax=40.0):
    xy=np.c_[Xall[gidx],Yall[gidx]]
    tree=cKDTree(xy); pairs=tree.query_pairs(45.0)
    if not pairs: return np.zeros((0,2),int), np.zeros(0)
    a=np.array(sorted(pairs))
    th=exact_theta(gidx[a[:,0]],gidx[a[:,1]],ra_all,dec_all)
    keep=th<rmax
    return a[keep], th[keep]
def triangles_from_pairs(pairs, thetas, n):
    adj=[set() for _ in range(n)]; eth={}
    for (a,b),t in zip(pairs,thetas):
        adj[a].add(int(b)); adj[b].add(int(a)); eth[(int(a),int(b))]=float(t); eth[(int(b),int(a))]=float(t)
    tris=[]
    for a in range(n):
        nb=sorted(x for x in adj[a] if x>a)
        for ii,b in enumerate(nb):
            for c in nb[ii+1:]:
                if c in adj[b]: tris.append((a,b,c))
    if not tris: return np.zeros((0,3),int), np.zeros((0,3))
    T=np.array(tris)
    th=np.c_[ [eth[(int(a),int(b))] for a,b in T[:,:2]],
              [eth[(int(a),int(c))] for a,c in zip(T[:,0],T[:,2])],
              [eth[(int(b),int(c))] for a,b,c in T] ]
    return T, th
def primary_flags(T,th,zvals,use_interp=False):
    """T Mx3 local indices, th Mx3 (ab,ac,bc), zvals per member. Returns bool M (all 3 edges primary)."""
    if len(T)==0: return np.zeros(0,bool)
    flags=np.ones(len(T),bool)
    for (i,j,k) in [(0,1,0),(0,2,1),(1,2,2)]:
        zi=zvals[T[:,i]]; zj=zvals[T[:,j]]; zm=0.5*(zi+zj)
        DA=DA_interp(zm) if use_interp else cosmo.angular_diameter_distance(zm).to('kpc').value
        rp=th[:,k]*DA/206265.0
        flags &= (th[:,k]>=1.5)&(th[:,k]<=20)&(np.abs(zi-zj)<=2*NMAD*(1+zm))&(rp<=100)
    return flags
MAXB=[1.5,5,10,20,40]; DZB=[0,1,2,4]; ZB=[0.06,0.20,0.35,0.49]
def grid_counts_tri(T,th,zvals):
    """36 cells for triangles with min_theta>=1.5. Returns count array 36 (maxb*9+dzb*3+zb) and validity mask."""
    if len(T)==0: return np.zeros(36,int), np.zeros(0,bool)
    zz=zvals[T]; zm=zz.mean(axis=1); dzr=zz.max(axis=1)-zz.min(axis=1); Ut=NMAD*(1+zm)
    ok=(th.min(axis=1)>=1.5)
    tb=np.digitize(th.max(axis=1),MAXB)-1; db=np.digitize(dzr/Ut,DZB)-1; zb=np.digitize(zm,ZB)-1
    cell=tb*9+db*3+zb
    counts=np.zeros(36,int)
    sel=ok&(tb>=0)&(tb<4)&(db>=0)&(db<3)&(zb>=0)&(zb<3)
    np.add.at(counts, cell[sel], 1)
    return counts, ok
def isolated_flags(T, XY):
    if len(T)==0: return np.zeros(0,bool)
    tree=cKDTree(XY); cen=XY[T].mean(axis=1)
    lists=tree.query_ball_point(cen,40.0)
    return np.array([len(x)<=3 for x in lists])
results={}
tierdata={}
for tier in ['P21','P22']:
    idx=np.where(tier_mask(tier))[0]
    gidx,np05,ngt,nmem_gt=dedupe(idx)
    sids=Pdat.sid.values[gidx]; ra=ra_all[gidx]; dec=dec_all[gidx]; zvals=z_all[gidx]
    XY=np.c_[Xall[gidx],Yall[gidx]]
    pairs,thetas=spatial_pairs_exact(gidx,40.0)
    T,th=triangles_from_pairs(pairs,thetas,len(gidx))
    prim=primary_flags(T,th,zvals,use_interp=False)
    prim_i=primary_flags(T,th,zvals,use_interp=True)
    print(tier,'rawN',len(idx),'dedupN',len(gidx),'pairs<0.5raw',np05,'dupgroups>1',ngt,'members_in_dupgroups',nmem_gt,
          'spatialpairs<40 dedup',len(pairs),'triangles<40',len(T),'primary(real,astropy)',int(prim.sum()),'interp',int(prim_i.sum()),flush=True)
    iso=isolated_flags(T,XY)
    zz=zvals[T] if len(T) else np.zeros((0,3)); zm=zz.mean(axis=1) if len(T) else np.zeros(0)
    dzr=(zz.max(axis=1)-zz.min(axis=1)) if len(T) else np.zeros(0); Ut=NMAD*(1+zm)
    df=pd.DataFrame(dict(a=T[:,0] if len(T) else [],b=T[:,1] if len(T) else [],c=T[:,2] if len(T) else [],
        sid_a=sids[T[:,0]] if len(T) else [],sid_b=sids[T[:,1]] if len(T) else [],sid_c=sids[T[:,2]] if len(T) else [],
        theta_ab=th[:,0] if len(T) else [],theta_ac=th[:,1] if len(T) else [],theta_bc=th[:,2] if len(T) else [],
        min_theta=th.min(axis=1) if len(T) else [],max_theta=th.max(axis=1) if len(T) else [],
        zmean_t=zm,dzrange=dzr,dzrange_Ut=dzr/Ut if len(T) else [],primary=prim,isolated=iso))
    df.to_parquet(f'work/muse_triplets/triples_{tier}.parquet',index=False)
    gcounts,okgrid=grid_counts_tri(T,th,zvals)
    diag=int(((df.min_theta>=0.5)&(df.min_theta<1.5)).sum()) if len(df) else 0
    # primary pair graph components size>=3 containing a primary triangle
    # build components from pairs satisfying primary edge criteria (deduped catalogue)
    za=zvals[pairs[:,0]]; zb=zvals[pairs[:,1]]; zmp=0.5*(za+zb)
    DAp=cosmo.angular_diameter_distance(zmp).to('kpc').value; rpp=thetas*DAp/206265.0
    emask=(thetas>=1.5)&(thetas<=20)&(np.abs(za-zb)<=2*NMAD*(1+zmp))&(rpp<=100)
    par={}
    def find(x):
        par.setdefault(x,x)
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for a,b in pairs[emask]:
        ra_,rb_=find(int(a)),find(int(b))
        if ra_!=rb_: par[ra_]=rb_
    from collections import defaultdict
    comp=defaultdict(list)
    for x in list(par.keys()): comp[find(x)].append(x)
    primT=T[prim] if len(T) else T
    ncomp_with_tri=0
    if len(primT):
        roots=set(find(int(a)) for a in primT[:,0].ravel())
        ncomp_with_tri=int(sum(1 for r in roots if len(comp.get(r,[]))>=3))
    results[tier]=dict(Nraw=int(len(idx)),Ndedup=int(len(gidx)),pairs05_raw=int(np05),dup_groups_gt1=int(ngt),
        spatial_pairs_lt40_dedup=int(len(pairs)),primary_pairs_dedup=int(emask.sum()),
        triangles_lt40=int(len(T)),diag_min05_15=diag,primary_triples=int(prim.sum()),
        primary_triples_isolated=int((prim&iso).sum()),components_ge3_with_triangle=ncomp_with_tri,
        DA_interp_max_rel_err=err)
    print(tier,'primary isolated',int((prim&iso).sum()),'components>=3 w/ triangle',ncomp_with_tri,'diag',diag,flush=True)
    # grid real csv rows appended later
    tierdata[tier]=dict(gidx=gidx,sids=sids,zvals=zvals,XY=XY,T=T,th=th,prim=prim,iso=iso,gcounts=gcounts)
    grows=[]
    for tb in range(4):
        for db in range(3):
            for zb in range(3):
                grows.append(dict(tier=tier,max_theta_bin=f'{MAXB[tb]}-{MAXB[tb+1]}',dz_bin=f'{DZB[db]}-{DZB[db+1]}Ut',z_bin=f'{ZB[zb]}-{ZB[zb+1]}',count=int(gcounts[tb*9+db*3+zb])))
    pd.DataFrame(grows).to_csv(f'work/muse_triplets/grid_real_{tier}.csv',index=False)
# ---- C1 randomised-z x200 (primary + isolated + grid) ----
for tier in ['P21','P22']:
    d=tierdata[tier]; T,th,zvals=d['T'],d['th'],d['zvals']
    rng=np.random.RandomState(20261212); prim_arr=[]; iso_arr=[]; gridmat=np.zeros((200,36),int)
    for k in range(200):
        zp=rng.permutation(zvals)
        f=primary_flags(T,th,zp,use_interp=True)
        prim_arr.append(int(f.sum())); iso_arr.append(int((f&d['iso']).sum()))
        gc,_=grid_counts_tri(T,th,zp); gridmat[k]=gc
    prim_arr=np.array(prim_arr)
    results[tier]['C1_primary_mean']=float(prim_arr.mean()); results[tier]['C1_primary_sd']=float(prim_arr.std(ddof=1))
    results[tier]['C1_primary_p95']=float(np.percentile(prim_arr,95)); results[tier]['C1_primary_max']=int(prim_arr.max())
    results[tier]['C1_isolated_mean']=float(np.mean(iso_arr)); results[tier]['C1_isolated_sd']=float(np.std(iso_arr,ddof=1))
    np.savez(f'work/muse_triplets/C1_{tier}.npz',primary=prim_arr,isolated=np.array(iso_arr),grid=gridmat)
    print(tier,'C1 primary mean/sd/max',prim_arr.mean(),prim_arr.std(ddof=1),prim_arr.max(),'isolated mean',np.mean(iso_arr),flush=True)
# ---- C2a displaced x20 ----
for tier in ['P21','P22']:
    d=tierdata[tier]; XY=d['XY']; zvals=d['zvals']
    rng=np.random.RandomState(20261214); prims=[]; tris=[]
    for k in range(20):
        ang=rng.uniform(0,2*np.pi,len(XY)); XY2=XY+300*np.c_[np.cos(ang),np.sin(ang)]
        tree=cKDTree(XY2); pp=np.array(sorted(tree.query_pairs(40.0))) if len(XY) else np.zeros((0,2),int)
        if len(pp)==0: prims.append(0); tris.append(0); continue
        tt=np.hypot(*(XY2[pp[:,0]]-XY2[pp[:,1]]).T)
        T2,th2=triangles_from_pairs(pp,tt,len(XY))
        tris.append(len(T2)); prims.append(int(primary_flags(T2,th2,zvals,use_interp=True).sum()) if len(T2) else 0)
    prims=np.array(prims)
    results[tier]['C2a_primary_mean']=float(prims.mean()); results[tier]['C2a_primary_sd']=float(prims.std(ddof=1)); results[tier]['C2a_primary_max']=int(prims.max())
    results[tier]['C2a_triangles_mean']=float(np.mean(tris)); results[tier]['C2a_values']=prims.tolist()
    print(tier,'C2a prims',prims.tolist(),flush=True)
# ---- C3 scatter perturbation P21 x200 ----
for sig in [0.086,0.093]:
    d=tierdata['P21']; T,th,zvals=d['T'],d['th'],d['zvals']
    rng=np.random.RandomState(20261213); arr=[]; isoarr=[]
    for k in range(200):
        zp=np.clip(zvals+rng.normal(0,sig,len(zvals)),0.0,0.6)
        f=primary_flags(T,th,zp,use_interp=True); arr.append(int(f.sum())); isoarr.append(int((f&d['iso']).sum()))
    arr=np.array(arr)
    key=f'C3_sigma{sig}'
    results['P21'][key+'_mean']=float(arr.mean()); results['P21'][key+'_sd']=float(arr.std(ddof=1))
    results['P21'][key+'_p16']=float(np.percentile(arr,16)); results['P21'][key+'_p84']=float(np.percentile(arr,84))
    results['P21'][key+'_isolated_mean']=float(np.mean(isoarr))
    print('P21',key,arr.mean(),arr.std(ddof=1),flush=True)
json.dump(results,open('work/muse_triplets/triplet_summary.json','w'),indent=1)
print(json.dumps(results,indent=1))
