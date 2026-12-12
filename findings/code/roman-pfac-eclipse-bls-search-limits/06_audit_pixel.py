"""Audit (2026-12-12) same-filter + same-pixel-cluster pixel re-check for the
3 frozen BLS passers. Test A: primary-filter (deepest in point filter) 2 deepest
in vs 2 typical out (|y| smallest, distinct dates), frozen 50% agreement.
Test B: each of up to 3 deepest in points vs nearest out point same det/filter
within 10 px detector distance (same position cluster) - pixel ratio vs
catalogue ratio at that cluster. L2 ranged reads via calio, nothing retained."""
import os
for _k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"): os.environ[_k]="1"
import sys
import numpy as np, pandas as pd
sys.path.insert(0, "./code/muse_pfaceclipse")
import calio
ROOT="."; SRC=f"{ROOT}/work/muse_deepvar/results"; OUT=f"{ROOT}/work/muse_pfaceclipse/results"
lc=pd.read_parquet(f"{SRC}/lightcurves.parquet")
off=pd.read_csv(f"{SRC}/ensemble_offsets.csv")
corr={(r.date,r.filt):(r.offset if abs(r.offset)>=0.02 else 0.0) for r in off.itertuples()}
lc["c"]=[corr.get((d,f),0.0) for d,f in zip(lc.date.values,lc.filt.values)]
lc["fluxc"]=lc.flux.values/(1+lc.c.values); lc["errc"]=lc.err.values/(1+lc.c.values)
med=lc.groupby(["rid","filt"],observed=True)["fluxc"].transform("median")
lc["medf"]=med.values; lc["y"]=lc.fluxc.values/med.values-1.0
bls=pd.read_csv(f"{OUT}/bls_real.csv"); passers=bls[bls.screen_pass==1]
_cache={}
def aperture(exp,det,filt,x,y):
    key_e=(exp,int(det),str(filt).lower(),int(round(x)),int(round(y)))
    if key_e in _cache: return _cache[key_e]
    key=f"roman/public/1084/L2/{exp}_wfi{int(det):02d}_{str(filt).lower()}_cal.asdf"
    arr,meta=calio.read_cal(key,names=("data","dq"),nchunk=1)
    img=arr["data"].astype(np.float64)*meta["njy_per_pix"]
    xi,yi=int(round(x)),int(round(y)); r=4
    box=img[yi-r:yi+r+1,xi-r:xi+r+1]; big=img[yi-12:yi+13,xi-12:xi+13]
    border=np.concatenate([big[:3].ravel(),big[-3:].ravel(),big[:,:3].ravel(),big[:,-3:].ravel()])
    bg=float(np.median(border)); ap=float(np.sum(box-bg))
    sub=np.clip(box-bg,0,None); tot=sub.sum()
    yy,xx=np.mgrid[yi-r:yi+r+1,xi-r:xi+r+1]
    cx=float((sub*xx).sum()/tot) if tot>0 else np.nan; cy=float((sub*yy).sum()/tot) if tot>0 else np.nan
    _cache[key_e]=(ap,cx,cy); return ap,cx,cy
rows=[]
for r in passers.itertuples():
    rid=int(r.rid); g=lc[lc.rid==rid].copy()
    cen=((g.mjd.values-float(r.transit_time)+0.5*float(r.P_best))%float(r.P_best))-0.5*float(r.P_best)
    g["in_ecl"]=np.abs(cen)<=0.5*float(r.duration)
    gi=g[g.in_ecl].sort_values("y")
    filt0=str(gi.iloc[0].filt)
    gif=gi[gi.filt==filt0]
    # Test A in: 2 deepest filt0 distinct dates if possible
    ain=[]; seen=set()
    for _,rr in gif.iterrows():
        if rr.date not in seen or len(ain)==0: ain.append(rr)
        seen.add(rr.date)
        if len(ain)>=2: break
    go=g[(~g.in_ecl)&(g.filt==filt0)].copy(); go["absy"]=np.abs(go.y.values); go=go.sort_values("absy")
    aout=[]; seen=set()
    for _,rr in go.iterrows():
        if rr.date not in seen: aout.append(rr)
        seen.add(rr.date)
        if len(aout)>=2: break
    ain_ap=[]; aout_ap=[]
    for lab,sel,acc in [("A_in",ain,ain_ap),("A_out",aout,aout_ap)]:
        for rr in sel:
            ap,cx,cy=aperture(str(rr.exp),int(rr.det),str(rr.filt),float(rr.x_psf),float(rr.y_psf))
            acc.append(ap); rows.append(dict(rid=rid,test=lab,exp=str(rr.exp),date=str(rr.date),filt=str(rr.filt),det=int(rr.det),x_psf=float(rr.x_psf),y_psf=float(rr.y_psf),cat_fluxc=float(rr.fluxc),y=float(rr.y),aper_nJy=ap))
            print(rid,lab,rr.exp,rr.filt,round(ap,1),flush=True)
    dipA=1.0-np.median(ain_ap)/np.median(aout_ap) if ain_ap and aout_ap else np.nan
    passA=int(np.isfinite(dipA) and np.sign(dipA)==np.sign(float(r.depth)) and abs(dipA-float(r.depth))<=0.5*abs(float(r.depth)))
    print(f"rid {rid} TestA filt0={filt0} dip={dipA:.3f} catdepth={float(r.depth):.3f} passA={passA}",flush=True)
    # Test B same cluster
    for _,rr in gi.head(3).iterrows():
        cand=g[(~g.in_ecl)&(g.filt==str(rr.filt))&(g.det==int(rr.det))].copy()
        if not len(cand): print(rid,"B none same det/filt for",rr.exp,flush=True); continue
        cand["dist"]=np.hypot(cand.x_psf.values-float(rr.x_psf),cand.y_psf.values-float(rr.y_psf))
        cand=cand.sort_values("dist"); o=cand.iloc[0]
        if float(o.dist)>10: print(rid,"B nearest cluster dist",round(float(o.dist),1),"exp",rr.exp,o.exp,flush=True); continue
        ap_in,_,_=aperture(str(rr.exp),int(rr.det),str(rr.filt),float(rr.x_psf),float(rr.y_psf))
        ap_out,_,_=aperture(str(o.exp),int(o.det),str(o.filt),float(o.x_psf),float(o.y_psf))
        rows.append(dict(rid=rid,test="B_in",exp=str(rr.exp),date=str(rr.date),filt=str(rr.filt),det=int(rr.det),x_psf=float(rr.x_psf),y_psf=float(rr.y_psf),cat_fluxc=float(rr.fluxc),y=float(rr.y),aper_nJy=ap_in))
        rows.append(dict(rid=rid,test="B_out_cluster",exp=str(o.exp),date=str(o.date),filt=str(o.filt),det=int(o.det),x_psf=float(o.x_psf),y_psf=float(o.y_psf),cat_fluxc=float(o.fluxc),y=float(o.y),aper_nJy=ap_out))
        print(f"rid {rid} TestB in {rr.exp} cat={float(rr.fluxc):.0f} aper={ap_in:.0f} vs outcluster {o.exp} {o.date} dist={float(o.dist):.1f}px cat={float(o.fluxc):.0f} aper={ap_out:.0f} catratio={float(rr.fluxc)/float(o.fluxc):.3f} aparratio={ap_in/ap_out:.3f}",flush=True)
pd.DataFrame(rows).to_csv(f"{OUT}/audit_pixel.csv",index=False)
print("DONE audit pixel")
