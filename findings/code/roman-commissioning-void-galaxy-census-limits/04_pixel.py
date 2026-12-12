import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
"""Pixel-verify the 15 highlighted void galaxies (5 brightest per field, frozen in RULES).
Copied stamp logic from code/muse_mergers/02_stamps.py (photlib copied into this folder).
PASS (frozen): finite frac>=0.80, r=0.50 arcsec aperture >=5 sigma vs empty apertures,
flux(r<=0.11)/flux(r<=0.50) < 0.70 (not single-pixel). usage: 04_pixel.py"""
import sys, glob, warnings, os.path
warnings.simplefilter("ignore")
import numpy as np, pandas as pd
sys.path.insert(0,"code/muse_voids")
import photlib as P
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from concurrent.futures import ThreadPoolExecutor
os.makedirs("work/muse_voids/pixel",exist_ok=True); os.makedirs("work/muse_voids/chain",exist_ok=True)
PS=0.055/3600.0; HALF=90; MAXVIS=3

def load_cells(prog):
    m=pd.concat([pd.read_csv(f,dtype={"visit":str}) for f in sorted(glob.glob(f"work/highz/cat/{prog}/meta_*.csv"))],ignore_index=True)
    m=m.drop_duplicates("cell").set_index("cell")[["ra_ref","dec_ref","x_ref","y_ref","ra_c","dec_c"]].astype(float)
    a0,d0=np.radians(m.ra_ref),np.radians(m.dec_ref); a,d=np.radians(m.ra_c),np.radians(m.dec_c)
    cosc=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(a-a0)
    xi=np.degrees(np.cos(d)*np.sin(a-a0)/cosc)/PS
    fam=np.where(abs(m.x_ref.values-xi.values-2499.5)<3,"L",np.where(abs(m.x_ref.values+xi.values-2499.5)<3,"R","?"))
    m["family"]=fam; return m[m.family=="L"]

def sky2pix(C,cell,ra,dec):
    c=C.loc[cell]; a0,d0=np.radians(c.ra_ref),np.radians(c.dec_ref)
    a,d=np.radians(np.asarray(ra,float)),np.radians(np.asarray(dec,float))
    cosc=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(a-a0)
    xi=np.cos(d)*np.sin(a-a0)/cosc; eta=(np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(a-a0))/cosc
    return float(c.x_ref-np.degrees(xi)/PS), float(c.y_ref+np.degrees(eta)/PS)

def find_cell(C,ra,dec):
    d2=((C.ra_c-ra)*np.cos(np.radians(dec)))**2+(C.dec_c-dec)**2
    for cell in d2.nsmallest(6).index:
        x,y=sky2pix(C,cell,ra,dec)
        if 100<=x<4900 and 100<=y<4900: return cell,x,y
    return None

def meta_map(prog,cells_index):
    m=pd.concat([pd.read_csv(f,dtype={"visit":str}) for f in sorted(glob.glob(f"work/highz/cat/{prog}/meta_*.csv"))],ignore_index=True)
    m=m.drop_duplicates(["cell","visit","filt"]); m=m[m.cell.isin(cells_index)]
    m["ckey"]=m.key.str.replace("/L4/","/L3/",regex=False).str.replace("_cat.parquet","_coadd.asdf",regex=False)
    m["filt"]=m.filt.astype(str).str.lower(); m["visit"]=m.visit.astype(str)
    return {(r.cell,r.visit,r.filt):r for r in m.itertuples()}

def cut_one(args):
    key,x,y=args
    try:
        xi,yi=int(round(x)),int(round(y)); arr,ya=P.read_rows(key,yi-HALF,yi+HALF)
        st=np.full((2*HALF+1,2*HALF+1),np.nan,"f4")
        xa,xb=max(0,xi-HALF),min(P.NX-1,xi+HALF)
        st[ya-(yi-HALF):ya-(yi-HALF)+arr.shape[0],xa-(xi-HALF):xb-(xi-HALF)+1]=arr[:,xa:xb+1]
        return st
    except Exception as e:
        print("cut fail",key,repr(e)[:120],flush=True); return None

def combine(cuts):
    arrs=[c-np.nanmedian(c) for c in cuts if c is not None and np.isfinite(c).mean()>0.5]
    if not arrs: return None,0
    cube=np.array(arrs); sig=np.array([1.4826*np.nanmedian(np.abs(a)) for a in arrs])
    sig[sig<=0]=np.nanmedian(sig[sig>0]) if np.any(sig>0) else 1.0
    w=(1.0/sig**2)[:,None,None]*np.isfinite(cube)
    with np.errstate(invalid="ignore",divide="ignore"):
        out=np.nansum(cube*w,axis=0)/np.where(w.sum(axis=0)>0,w.sum(axis=0),np.nan)
    return out.astype("f4"),len(arrs)

def apsum(stamp,r_arcsec):
    yy,xx=np.mgrid[0:stamp.shape[0],0:stamp.shape[1]]
    r=np.hypot(xx-HALF,yy-HALF)*0.055
    bg=np.nanmedian(stamp[(r>=3.0)&(r<=4.9)]); I=stamp-bg
    m=r<=r_arcsec
    flux=float(np.nansum(I[m]))
    # empty apertures: centres on a grid step 2r, at least 2 arcsec from centre
    sums=[]
    step=max(3,int(round(2*r_arcsec/0.055)))
    rad=int(np.ceil(r_arcsec/0.055))
    for gy in range(rad,HALF*2-rad,step):
        for gx in range(rad,HALF*2-rad,step):
            if np.hypot(gx-HALF,gy-HALF)*0.055<2.0: continue
            patch=I[gy-rad:gy+rad+1,gx-rad:gx+rad+1]
            yy2,xx2=np.mgrid[-rad:rad+1,-rad:rad+1]
            mm=np.hypot(xx2,yy2)*0.055<=r_arcsec
            sums.append(float(np.nansum(patch[mm])))
    sums=np.array(sums); sig=1.4826*np.median(np.abs(sums-np.median(sums))) if len(sums)>5 else np.nan
    return flux,sig,len(sums)

targets=[]
for prog in ["1049","1062","1084"]:
    try: vg=pd.read_parquet(f"work/muse_voids/void_galaxies_{prog}.parquet")
    except Exception as e:
        print(prog,"no void galaxies",e); continue
    vg=vg.sort_values("m158").head(5).copy(); vg["prog"]=prog
    vg["code"]=[f"VOID-{prog}-{i+1:02d}" for i in range(len(vg))]
    targets.append(vg)
T=pd.concat(targets,ignore_index=True) if targets else pd.DataFrame()
T.to_csv("work/muse_voids/highlighted.csv",index=False)
print("highlighted",len(T),flush=True)
cells_by={p:load_cells(p) for p in ["1049","1062","1084"]}
meta_by={p:meta_map(p,cells_by[p].index) for p in cells_by}
cat_cache={}
def visits_for(prog,cell,x,y,filt):
    ck=(prog,cell)
    if ck not in cat_cache:
        d=pd.read_parquet(f"work/highz/cat/{prog}/{cell}.parquet",columns=["x_centroid","y_centroid","visit","filt"])
        d["visit"]=d.visit.astype(str); d["filt"]=d.filt.astype(str).str.lower(); cat_cache[ck]=d
    d=cat_cache[ck]; d=d[d.filt==filt]
    if len(d)==0: return []
    dist=np.hypot(d.x_centroid.values-x,d.y_centroid.values-y); ok=d[dist<=9.0]
    out=[]
    for v in sorted(ok.visit.unique()):
        mm=meta_by[prog].get((cell,v,filt))
        if mm is not None: out.append((str(v),float(mm.exptime) if pd.notna(mm.exptime) else 0.0,str(mm.ckey)))
    out.sort(key=lambda t:-t[1]); return out[:MAXVIS]

rows=[]; stamps={}
for t in T.itertuples():
    prog=t.prog
    rep_ok=isinstance(t.rep_cell,str) and t.rep_cell not in ("nan","") and np.isfinite(t.rep_x)
    if rep_ok: cell,x,y=t.rep_cell,float(t.rep_x),float(t.rep_y); how="rep"
    else:
        fc=find_cell(cells_by[prog],float(t.ra),float(t.dec))
        if fc is None:
            rows.append(dict(code=t.code,prog=prog,status="NO_CELL",ra=t.ra,dec=t.dec,m158=t.m158)); continue
        cell,x,y=fc; how="find_cell"
    jobs=[]; labels=[]
    for filt in ("f158",):
        vs=visits_for(prog,cell,x,y,filt)
        if not vs:
            cand=[(str(vv),float(mm.exptime) if pd.notna(mm.exptime) else 0.0,str(mm.ckey)) for (cc,vv,ff),mm in meta_by[prog].items() if cc==cell and ff==filt]
            cand.sort(key=lambda tt:-tt[1]); vs=cand[:MAXVIS]
        for v,ex,key in vs: jobs.append((key,x,y)); labels.append(filt)
    with ThreadPoolExecutor(4) as ex: cuts=list(ex.map(cut_one,jobs))
    comb,nvis=combine(cuts)
    if comb is None:
        rows.append(dict(code=t.code,prog=prog,status="NO_STAMP",ra=t.ra,dec=t.dec,m158=t.m158,rep_how=how,cell=cell,nvis158=0)); continue
    stamps[t.code]=comb
    fin=float(np.isfinite(comb).mean())
    f05,s05,nempty=apsum(comb,0.50); f011,_,_=apsum(comb,0.11)
    snr05=f05/s05 if s05 and np.isfinite(s05) and s05>0 else np.nan
    ratio=f011/f05 if f05 else np.nan
    passed=bool(fin>=0.80 and np.isfinite(snr05) and snr05>=5 and np.isfinite(ratio) and ratio<0.70)
    rows.append(dict(code=t.code,prog=prog,status="OK",ra=float(t.ra),dec=float(t.dec),m158=float(t.m158),
                     rep_how=how,cell=cell,nvis158=int(nvis),finite_frac=fin,flux_r05=f05,sig_r05=float(s05),
                     snr_r05=float(snr05),ratio_r011_r05=float(ratio),pixel_pass=passed))
    print(t.code,prog,"nvis",nvis,"fin %.2f"%fin,"SNR %.1f"%snr05,"ratio %.3f"%ratio,"PASS",passed,flush=True)
R=pd.DataFrame(rows); R.to_csv("work/muse_voids/pixel_verdicts.csv",index=False)
print(R.to_string(index=False),flush=True)
# montage (all highlighted with stamps)
codes=[c for c in T.code if c in stamps]
if codes:
    ncol=5; nrow=int(np.ceil(len(codes)/ncol))
    fig,axes=plt.subplots(nrow,ncol,figsize=(15,3.0*nrow))
    axes=np.atleast_2d(axes)
    for ax in axes.flat: ax.axis("off")
    for j,code in enumerate(codes):
        ax=axes[j//ncol,j%ncol]; st=stamps[code]
        sg=1.4826*np.nanmedian(np.abs(st-np.nanmedian(st)))
        ax.imshow(st,origin="lower",cmap="gray_r",vmin=-2*sg,vmax=10*sg,interpolation="nearest")
        ax.add_patch(plt.Circle((HALF,HALF),0.5/0.055,fill=False,color="tab:red",lw=1.0))
        ax.set_title(f"{code} m158={float(T[T.code==code].m158.iloc[0]):.2f}",fontsize=9); ax.axis("on"); ax.set_xticks([]); ax.set_yticks([])
    fig.suptitle("Highlighted void galaxies: L3 F158 stamps (9.96 arcsec, red circle = 0.5 arcsec radius; N up E left)",fontsize=11)
    fig.tight_layout(); fig.savefig("work/muse_voids/figs/pixel_montage.png",dpi=120); plt.close(fig)
    print("montage done",flush=True)
