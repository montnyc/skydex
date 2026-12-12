import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import sys, glob, warnings, numpy as np, pandas as pd
warnings.simplefilter("ignore")
try:
    import pyarrow as pa; pa.set_cpu_count(1); pa.set_io_thread_count(1)
except Exception: pass
from scipy.spatial import cKDTree
sys.path.insert(0,"code/highz"); import cellwcs

TARGETS={
 "NGC1433":dict(prog="1089",ra=55.506354,dec=-47.222014,dist=9.04,
   visits=dict(f158="05033001001001",f062="05033001005001",f087="05033001003001",f106="05033001006001",f129="05033001007001",f184="05033001002001",f213="05033001004001")),
 "NGC3213":dict(prog="1020",ra=155.322197,dec=19.651721,dist=21.984,
   visits=dict(f213="03002001001001",f062="03002001002001",f106="03002001003001",f129="03002001004001",f158="03002001005001",f184="03002001006001",f087="03002001007001")),
 "NGC7145":dict(prog="1020",ra=328.334196,dec=-47.882563,dist=23.60,
   visits=dict(f158="05017001001001",f184="05018001001001",f087="05037001001001",f213="05038001001001",f062="05057001001001",f106="05058001001001",f129="05077001001001")),
 "PGC028923":dict(prog="1049",ra=150.043203,dec=2.155949,dist=27.79,
   visits=dict(f062="01001001001001",f158="01001001002002")),
}
COLS=["ra","dec","x_centroid","y_centroid","fwhm","ellipticity","nn_distance","sharpness","fluxfrac_radius_50",
 "aper02_flux","aper02_flux_err","psf_flux","psf_flux_err","is_extended","image_flags","psf_flags","visit","filt"]
def angsep_arcsec(ra,dec,ra0,dec0):
    return 3600*np.hypot((ra-ra0)*np.cos(np.radians(dec0)),dec-dec0)
def build(name,cfg):
    prog=cfg["prog"]; ra0,dec0=cfg["ra"],cfg["dec"]
    # build radius: 90 kpc angle, at least 55 arcmin, plus margin for offsets (cap 75')
    kpc_arcsec=206265.0/(cfg["dist"]*1e3)
    r90=90*kpc_arcsec; r35=35*kpc_arcsec
    Rbuild=450*kpc_arcsec+6*60
    fam=cellwcs.family(prog)
    cellsmeta=cellwcs.cells(prog).reset_index()
    dra=(cellsmeta.ra_c-ra0)*np.cos(np.radians(dec0)); ddec=cellsmeta.dec_c-dec0
    sep_c=3600*np.hypot(dra,ddec)
    cand=cellsmeta[(cellsmeta.family=="L")&(sep_c<Rbuild+360)]
    print(name,"familyL cells near:",len(cand),"Rbuild_arcmin",Rbuild/60,"r90arcmin",r90/60,"r35arcmin",r35/60,flush=True)
    matched=[]; f158pos=[]; calib=[]
    for _,cm in cand.iterrows():
        cell=cm.cell; fn=f"work/highz/cat/{prog}/{cell}.parquet"
        if not os.path.exists(fn): continue
        try: D=pd.read_parquet(fn,columns=COLS)
        except Exception as e: print("read fail",cell,e); continue
        D["visit"]=D.visit.astype(str); D["filt"]=D.filt.astype(str)
        keep=[]
        for f,v in cfg["visits"].items():
            g=D[(D.visit==v)&(D.filt==f)]
            if len(g): keep.append(g)
        if not keep: continue
        D=pd.concat(keep,ignore_index=True)
        # within build radius (source-level, generous)
        sep=angsep_arcsec(D.ra.values,D.dec.values,ra0,dec0)
        D=D[sep<Rbuild]; 
        if not len(D): continue
        # calibration rows: bright in f158 (any radius in build area)
        g158=D[D.filt=="f158"]
        if len(g158):
            f158pos.append(pd.DataFrame(dict(ra=g158.ra.values,dec=g158.dec.values)))
        # seeds: f158 unique area
        seed=g158[(g158.x_centroid>=100)&(g158.x_centroid<4900)&(g158.y_centroid>=100)&(g158.y_centroid<4900)].copy()
        if not len(seed): continue
        out=pd.DataFrame(dict(ra=seed.ra.values,dec=seed.dec.values,cell=cell,
            sep_arcsec=angsep_arcsec(seed.ra.values,seed.dec.values,ra0,dec0)))
        # tangent coords arcsec rel target
        def xy(ra,dec): return np.c_[ (ra-ra0)*np.cos(np.radians(dec0))*3600,(dec-dec0)*3600]
        sxy=xy(seed.ra.values,seed.dec.values)
        for f in cfg["visits"]:
            g=D[D.filt==f]
            suf=f[1:]  # 062 etc
            for col in ["aper02_flux","aper02_flux_err","psf_flux","fluxfrac_radius_50","sharpness","ellipticity","nn_distance","is_extended"]:
                out[f"{col}_{suf}"]=np.nan
            out[f"sn_{suf}"]=np.nan; out[f"mag_{suf}"]=np.nan; out[f"match_{suf}"]=0
            if not len(g): continue
            gxy=xy(g.ra.values,g.dec.values); tr=cKDTree(gxy)
            d,idx=tr.query(sxy,distance_upper_bound=0.35)
            ok=np.isfinite(d)&(idx<len(g))
            # resolve duplicates: keep nearest seed per detection
            if ok.sum():
                det=idx[ok]; dd=d[ok]; si=np.where(ok)[0]
                order=np.argsort(dd); seen=set(); keepmask=np.zeros(len(si),bool)
                for o in order:
                    if det[o] not in seen: seen.add(det[o]); keepmask[o]=True
                si=si[keepmask]; det=det[keepmask]; ok=np.zeros(len(seed),bool); ok[si]=True; idx2=np.full(len(seed),-1); idx2[si]=det; idx=idx2
            j=np.where(ok)[0]; gj=g.iloc[idx[j]]
            out.loc[j,f"aper02_flux_{suf}"]=gj.aper02_flux.values
            out.loc[j,f"aper02_flux_err_{suf}"]=gj.aper02_flux_err.values
            out.loc[j,f"psf_flux_{suf}"]=gj.psf_flux.values
            out.loc[j,f"fluxfrac_radius_50_{suf}"]=gj.fluxfrac_radius_50.values
            out.loc[j,f"sharpness_{suf}"]=gj.sharpness.values
            out.loc[j,f"ellipticity_{suf}"]=gj.ellipticity.values
            out.loc[j,f"nn_distance_{suf}"]=gj.nn_distance.values
            out.loc[j,f"is_extended_{suf}"]=gj.is_extended.values.astype(float)
            fl=gj.aper02_flux.values.astype(float); er=gj.aper02_flux_err.values.astype(float)
            out.loc[j,f"sn_{suf}"]=np.where(er>0,fl/er,np.nan)
            out.loc[j,f"mag_{suf}"]=np.where(fl>0,31.4-2.5*np.log10(np.where(fl>0,fl,np.nan)),np.nan)
            out.loc[j,f"match_{suf}"]=1
        matched.append(out)
    M=pd.concat(matched,ignore_index=True) if matched else pd.DataFrame()
    P=pd.concat(f158pos,ignore_index=True) if f158pos else pd.DataFrame(columns=["ra","dec"])
    os.makedirs("work/muse_gc_outer/sample",exist_ok=True)
    M.to_parquet(f"work/muse_gc_outer/sample/{name}_matched.parquet",index=False)
    P.to_parquet(f"work/muse_gc_outer/sample/{name}_f158pos.parquet",index=False)
    print(name,"matched seeds",len(M),"f158pos",len(P),flush=True)
    # calibration: bright f158 sources from matched (17.5-21 AB, sn>=20)
    lines=[f"CALIBRATION {name} (bright-star morphology, computed before radial counts)"]
    if len(M) and "mag_158" in M:
        b=M[(M.mag_158>=17.5)&(M.mag_158<=21.0)&(M.sn_158>=20)]
        lines.append(f"bright sample n={len(b)}")
        for suf in ["158","062","106","129","184"]:
            c=f"fluxfrac_radius_50_{suf}"
            if c in b and b[c].notna().sum()>10:
                v=b[c].dropna().values
                lines.append(f" r50_{suf}: median={np.median(v):.4f} p16={np.percentile(v,16):.4f} p84={np.percentile(v,84):.4f} p95={np.percentile(v,95):.4f} (units as catalogue)")
            c2=f"sharpness_{suf}"
            if c2 in b and b[c2].notna().sum()>10:
                v=b[c2].dropna().values
                lines.append(f" sharpness_{suf}: median={np.median(v):.3f} p16={np.percentile(v,16):.3f} p84={np.percentile(v,84):.3f} p5={np.percentile(v,5):.3f} p95={np.percentile(v,95):.3f}")
            c3=f"ellipticity_{suf}"
            if c3 in b and b[c3].notna().sum()>10:
                v=b[c3].dropna().values
                lines.append(f" ellipticity_{suf}: median={np.median(v):.3f} p84={np.percentile(v,84):.3f} p95={np.percentile(v,95):.3f}")
            c4=f"is_extended_{suf}"
            if c4 in b and b[c4].notna().sum()>10:
                lines.append(f" is_extended frac_{suf}={b[c4].mean():.3f}")
        # error vs flux (f158, f062): binned median err
        for suf in ["158","062"]:
            fc=f"aper02_flux_{suf}"; ec=f"aper02_flux_err_{suf}"
            if fc in M:
                sub=M[np.isfinite(M[fc])&(M[fc]>0)&np.isfinite(M[ec])]
                bins=np.array([0,10,30,100,300,1000,3000,10000,1e9])
                rows=[]
                for lo,hi in zip(bins[:-1],bins[1:]):
                    s=sub[(sub[fc]>=lo)&(sub[fc]<hi)]
                    if len(s)>20: rows.append((lo,hi,len(s),float(np.median(s[ec]))))
                lines.append(f" err_vs_flux_{suf} (lo,hi,n,median_err_nJy): {rows}")
    txt="\n".join(lines)+"\n"; print(txt)
    open(f"work/muse_gc_outer/sample/{name}_calibration.txt","w").write(txt)
    return M
if __name__=="__main__":
    names=sys.argv[1:] or list(TARGETS)
    for n in names: build(n,TARGETS[n])
    print("done")
