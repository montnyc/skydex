import os
for _k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_k]="1"
import sys
sys.path.insert(0,"code/muse_wdseq"); sys.path.insert(0,"code")
import numpy as np, pandas as pd, pyarrow.dataset as ds
from scipy.spatial import cKDTree
import calio, s3util
OUT="work/muse_wdseq/results"; SCR="work/muse_wdseq/scratch_pix"; os.makedirs(SCR,exist_ok=True)
prog=int(sys.argv[1]); LIMIT=int(sys.argv[2]) if len(sys.argv)>2 else 999
def sph(ra,dec):
    r=np.radians(np.asarray(ra,float)); d=np.radians(np.asarray(dec,float)); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
p=pd.read_parquet(f"{OUT}/passers_gaia_{prog}.parquet")
sup=p[p.gaia_support].drop_duplicates("gaia_source_id").copy(); sup["sample_kind"]="gaia_supported"
bright=p[(p.tier=="A")&(~p.gaia_support)&(~p.gaia_refute)].sort_values("m_f158").head(5).copy(); bright["sample_kind"]="brightest_tierA_demo"
S=pd.concat([sup,bright],ignore_index=True).head(LIMIT)
S.to_csv(f"{OUT}/pixel_sample_{prog}.csv",index=False)
print(f"{prog} pixel sample n={len(S)} kinds={S.sample_kind.value_counts().to_dict()}",flush=True)
# master match
if prog==1062:
    mast=pd.read_parquet("work/pm/edfs1062/roman_master.parquet",columns=["rid","ra","dec"])
    detpath="work/pm/edfs1062/roman_det.parquet"; exppath="work/pm/edfs1062/exposures.csv"
else:
    mast=pd.read_parquet("work/ucd/p1084_p00/master.parquet",columns=["rid","ra","dec"])
    detpath="work/ucd/p1084_p00/det.parquet"; exppath="work/ucd/p1084_p00/exposures.csv"
tree=cKDTree(sph(mast.ra.values,mast.dec.values)); dist,idx=tree.query(sph(S.ra.values,S.dec.values),k=1)
S["master_rid"]=mast.rid.values[idx]; S["master_sep"]=dist*206265
S=S[S.master_sep<1.0].reset_index(drop=True)
print(f" matched to master <1as n={len(S)}",flush=True)
rids=sorted(S.master_rid.astype(int).unique().tolist())
cols=["lab","ie","det","filt","x_psf","y_psf","sn","nn_distance"]
if prog==1084: cols+=["psf_flux","psf_flux_err"]
else: cols+=["mag"]
tab=ds.dataset(detpath).scanner(columns=cols,filter=ds.field("lab").isin(rids)).to_table()
det=tab.to_pandas(); print(f"{prog} det rows for sample rids={len(det)} filt vals={det.filt.astype(str).unique()[:10]}",flush=True)
expdf=pd.read_csv(exppath)
def exp_name(ie,filt):
    r=expdf.iloc[int(ie)]; e=str(r.exp)
    return e, str(r.filt).lower()
def l4key(exp,detn,filt):
    base=exp.rsplit("_",1)[0] if exp.rsplit("_",1)[-1].lower() in ("f062","f087","f106","f129","f158","f184","f146","f213") else exp
    return f"roman/public/{prog}/L4/{base}_wfi{detn:02d}_{filt.lower()}_cat.parquet", base
def l2key(exp,detn,filt):
    base=exp.rsplit("_",1)[0] if exp.rsplit("_",1)[-1].lower() in ("f062","f087","f106","f129","f158","f184","f146","f213") else exp
    return f"roman/public/{prog}/L2/{base}_wfi{detn:02d}_{filt.lower()}_cal.asdf"
def aper(img,x,y,r):
    xi,yi=int(round(x)),int(round(y))
    if xi-r<13 or yi-r<13 or xi+r>=img.shape[1]-13 or yi+r>=img.shape[0]-13: return np.nan,np.nan,np.nan,np.nan
    big=img[yi-12:yi+13,xi-12:xi+13]
    border=np.concatenate([big[:3].ravel(),big[-3:].ravel(),big[:,:3].ravel(),big[:,-3:].ravel()])
    bg=float(np.nanmedian(border))
    yy,xx=np.mgrid[yi-r:yi+r+1,xi-r:xi+r+1]; box=img[yi-r:yi+r+1,xi-r:xi+r+1]-bg
    flux=float(np.nansum(box)); peak=float(np.nanmax(box))
    w=np.clip(np.nan_to_num(box),0,None)
    if w.sum()>0: cx=float((w*xx).sum()/w.sum()); cy=float((w*yy).sum()/w.sum())
    else: cx,cy=np.nan,np.nan
    return flux,peak,cx,cy
rows=[]; latrows=[]
# full exposure order for latent predecessors (field index)
fullexp=pd.read_csv(f"data/index/exposures_{prog}.csv").sort_values("mjd_mid").reset_index(drop=True)
for _,s in S.iterrows():
    g=det[(det.lab==s.master_rid)&(det.filt.astype(str).str.lower()=="f158")].copy()
    g=g[np.isfinite(g.x_psf.values)&np.isfinite(g.y_psf.values)]
    if not len(g):
        print(f" {prog} rid{s.master_rid} NO F158 det row",flush=True); rows.append(dict(prog=prog,ra=s.ra,dec=s.dec,sample_kind=s.sample_kind,status="no_det_f158")); continue
    g=g.sort_values("ie"); row=g.iloc[0]
    ie=int(row.ie); detn=int(row.det); x=float(row.x_psf); y=float(row.y_psf)
    exp,filt=exp_name(ie,"f158")
    rec=dict(prog=prog,ra=float(s.ra),dec=float(s.dec),sample_kind=s.sample_kind,m_f158=float(s.m_f158),C1=float(s.C1),tier=s.tier,master_rid=int(s.master_rid),master_sep=float(s.master_sep),ie=ie,det=detn,x=x,y=y,exp=exp,det_sn=float(row.sn) if np.isfinite(row.sn) else np.nan,det_nn=float(row.nn_distance) if "nn_distance" in row and np.isfinite(row.nn_distance) else np.nan)
    # L4 verify + comparison star positions
    l4k,base=l4key(exp,detn,filt); dest=f"{SCR}/l4cat.parquet"; cat=None
    try:
        s3util.get(l4k,dest); cat=pd.read_parquet(dest)
        dd=np.hypot(cat.x_psf.values-x,cat.y_psf.values-y); k=int(np.nanargmin(dd))
        rec["l4_sep_px"]=float(dd[k]); rec["l4_psf_flux"]=float(cat.psf_flux.values[k])
        rec["l4_mag"]=float(31.4-2.5*np.log10(cat.psf_flux.values[k])) if cat.psf_flux.values[k]>0 else np.nan
        rec["l4_dmag_vs_parent"]=rec["l4_mag"]-float(s.m_f158)
        rec["l4_image_flags"]=int(cat.image_flags.values[k]) if "image_flags" in cat else -1
    except Exception as e:
        rec["l4_status"]=f"FAILED {type(e).__name__}: {e}"
    finally:
        if os.path.exists(dest): os.remove(dest)
    # L2 pixel
    try:
        arr,meta=calio.read_cal(l2key(exp,detn,filt),names=("data","dq"),nchunk=4)
        img=arr["data"].astype(np.float64)*meta["njy_per_pix"]
        f2,_,_,_=aper(img,x,y,2); f4,pk,cx,cy=aper(img,x,y,4); f6,_,_,_=aper(img,x,y,6)
        rec.update(pixel_f2=f2,pixel_f4=f4,pixel_f6=f6,pixel_peak=pk,centroid_off_px=float(np.hypot(cx-x,cy-y)) if np.isfinite(cx) else np.nan,growth=f6/f2 if f2 and np.isfinite(f2) and f2!=0 else np.nan)
        # comparison stars: brightest L4 rows in same cat, away from edges, use their positions
        if cat is not None and "psf_flux" in cat:
            cmag=31.4-2.5*np.log10(np.where(cat.psf_flux.values>0,cat.psf_flux.values,np.nan))
            selc=np.isfinite(cat.x_psf.values)&np.isfinite(cat.psf_flux.values)&(cmag>=19)&(cmag<=22.5)
            cc=cat[selc].copy(); cc['_cmag']=cmag[selc]; cc=cc.sort_values('_cmag').head(80)
            ratios=[]
            for _,cr in cc.iterrows():
                if 30<cr.x_psf<4000 and 30<cr.y_psf<4000 and np.hypot(cr.x_psf-x,cr.y_psf-y)>40:
                    cf2,_,_,_=aper(img,float(cr.x_psf),float(cr.y_psf),2); cf6,_,_,_=aper(img,float(cr.x_psf),float(cr.y_psf),6)
                    if np.isfinite(cf2) and cf2>0 and np.isfinite(cf6): ratios.append(cf6/cf2)
                if len(ratios)>=5: break
            rec["growth_stars_median"]=float(np.median(ratios)) if ratios else np.nan; rec["growth_stars_n"]=len(ratios)
            rec["growth_ratio_to_stars"]=rec["growth"]/rec["growth_stars_median"] if rec.get("growth_stars_median") else np.nan
        # second peak test: brightest other local max approx via pixels in 25x25 box excluding central r4
        xi,yi=int(round(x)),int(round(y)); big=img[yi-12:yi+13,xi-12:xi+13].copy(); big[8:17,8:17]=np.nan
        rec["second_peak_flux"]=float(np.nanmax(big)) if np.isfinite(big).any() else np.nan
        rec["status"]="ok"
    except Exception as e:
        rec["status"]=f"PIXEL FAILED {type(e).__name__}: {e}"
    rows.append(rec)
    print(f" {prog} {s.sample_kind} ra={s.ra:.5f} m158={s.m_f158:.2f} exp={exp} det{detn} x={x:.1f} y={y:.1f} growth={rec.get('growth')} starmed={rec.get('growth_stars_median')} ratio={rec.get('growth_ratio_to_stars')} centoff_px={rec.get('centroid_off_px')} status={rec.get('status')}",flush=True)
    # latent predecessors: previous 2 exposures in full field order on same detector (L4 cats)
    try:
        emjd=float(expdf.iloc[ie].mjd) if 'mjd' in expdf else np.nan
        kk=int(np.argmin(np.abs(fullexp.mjd_mid.values-emjd))) if np.isfinite(emjd) else -1
        pos=fullexp.iloc[[kk]] if kk>=0 and abs(float(fullexp.mjd_mid.values[kk])-emjd)<0.05 else fullexp.iloc[[]]
        if len(pos):
            k0=int(pos.index[0]); est=0.0; latinfo=[]
            for back in (1,2):
                if k0-back<0: continue
                pr=fullexp.iloc[k0-back]; pexp=str(pr.exp); pfilt=str(pr.filt).lower()
                pk,pbase=l4key(pexp,detn,pfilt); pdest=f"{SCR}/latcat.parquet"; bf=np.nan
                try:
                    s3util.get(pk,pdest); pc=pd.read_parquet(pdest)
                    ddx=np.hypot(pc.x_psf.values-x,pc.y_psf.values-y); sel=(ddx<6)&np.isfinite(pc.psf_flux.values)
                    if sel.any(): bf=float(np.max(pc.psf_flux.values[sel]))
                except Exception as e:
                    bf=np.nan; latinfo.append(f"back{back} FAILED {e}")
                finally:
                    if os.path.exists(pdest): os.remove(pdest)
                if np.isfinite(bf): est+=(1.2e-4*bf)*(1.0 if back==1 else 0.19)
                latrows.append(dict(prog=prog,ra=float(s.ra),dec=float(s.dec),sample_kind=s.sample_kind,back=back,prev_exp=pexp,prev_filt=pfilt,bright6=bf))
            rec["latent_est_flux"]=est
            rec["latent_frac_of_pixel_f4"]=est/rec["pixel_f4"] if rec.get("pixel_f4") else np.nan
            rows[-1]=rec
            print(f"   latent est={est:.1f} frac_f4={rec['latent_frac_of_pixel_f4']}",flush=True)
    except Exception as e:
        print(f"   latent FAILED {type(e).__name__}: {e}",flush=True)
pd.DataFrame(rows).to_csv(f"{OUT}/pixel_{prog}.csv",index=False)
pd.DataFrame(latrows).to_csv(f"{OUT}/pixel_latent_{prog}.csv",index=False)
print(f"DONE07 {prog}")
