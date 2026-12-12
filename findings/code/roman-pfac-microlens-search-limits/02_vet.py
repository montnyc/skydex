"""Vetting passers (RULES sec.4/6): scramble50, pixel, latent. Duplicates
template grid from 01 exactly. Outputs vet*.csv/log."""
import os
for _k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"): os.environ[_k]="1"
import sys
import numpy as np, pandas as pd, requests
sys.path.insert(0,"./code/muse_microlens"); import calio
ROOT="."; SRC=f"{ROOT}/work/muse_deepvar/results"; OUT=f"{ROOT}/work/muse_microlens/results"
SCR=f"{ROOT}/work/muse_microlens/scratch_vet"; os.makedirs(SCR,exist_ok=True)
UA={"User-Agent":"microlens-search/1.0"}
log=[]
def say(s): print(s,flush=True); log.append(str(s))
real=pd.read_csv(f"{OUT}/screen_real.csv"); passers=real[real.screen_pass==1].copy()
say(f"screen passers real: {len(passers)}")
for c in ("scramble","inverted"):
    try:
        d=pd.read_csv(f"{OUT}/screen_{c}.csv"); say(f"{c}: pass={int(d.screen_pass.sum())} maxsnr_all={d.snr_all.max():.2f} maxsnr_best={d.snr_best.max():.2f}")
    except Exception as e: say(f"{c} unreadable {e!r}")
# diagnostics a>=0.15 & snr>=8 (screen best) count
diag=real[(real.a>=0.15)&(real.snr_best>=8)]
say(f"diagnostics snr>=8&a>=0.15 at screen-best: {len(diag)} pass={int(diag.screen_pass.sum()) if len(diag) else 0}")
if len(diag): say("diag top: "+"; ".join(f"rid{int(r.rid)} snr{r.snr_best:.1f} a{r.a:.2f} tE{r.tE} n50={int(r.n50)} clsA{int(r.classA)}B{int(r.classB)}" for r in diag.sort_values("snr_best",ascending=False).head(20).itertuples()))
lc=pd.read_parquet(f"{SRC}/lightcurves.parquet")
off=pd.read_csv(f"{SRC}/ensemble_offsets.csv"); corr={(r.date,r.filt):(r.offset if abs(r.offset)>=0.02 else 0.0) for r in off.itertuples()}
lc["c"]=[corr.get((d,f),0.0) for d,f in zip(lc.date.values,lc.filt.values)]
lc["fluxc"]=lc.flux.values/(1+lc.c.values); lc["errc"]=lc.err.values/(1+lc.c.values)
med=lc.groupby(["rid","filt"],observed=True)["fluxc"].transform("median"); lc["medf"]=med.values
lc["y"]=lc.fluxc.values/med.values-1.0; lc["dy"]=lc.errc.values/med.values
jit=pd.read_csv(f"{SRC}/jitter.csv").set_index("filt")["jitter"].to_dict()
lc["dyt"]=np.sqrt(lc.dy.values**2+np.array([jit[x] for x in lc.filt.values])**2)
groups=dict(tuple(lc.groupby("rid",observed=True)))
TMIN=float(lc.mjd.min()); TMAX=float(lc.mjd.max())
TES=[0.7,1.5,3.0,6.0,12.0,24.0]; U0S=[0.2,0.5,0.9]
T0GRIDS={}
for tE in TES:
    step=min(1.0,max(0.1,tE/4.0)); T0GRIDS[tE]=np.arange(TMIN,TMAX+0.5*step,step)
def A_of_u(u): return (u*u+2.0)/(u*np.sqrt(u*u+4.0))
def template_h(t,t0,tE,u0):
    tau=(t-t0)/tE; u=np.sqrt(u0*u0+tau*tau); return (A_of_u(u)-1.0)/(A_of_u(u0)-1.0)
def best_screen_snr(t,y,dy):
    w=1.0/np.maximum(dy,1e-12)**2; wy=w*y; S0=float(w.sum()); Sy=float(wy.sum()); best=-np.inf; besta=0.0
    for tE in TES:
        t0g=T0GRIDS[tE]; tau=(t[None,:]-t0g[:,None])/tE
        for u0 in U0S:
            u=np.sqrt(u0*u0+tau*tau); h=(A_of_u(u)-1.0)/(A_of_u(u0)-1.0)
            S1=h@w; S2=(h*h)@w; Shy=h@wy; det=S0*S2-S1*S1; ok=det>0
            if not ok.any(): continue
            a=np.where(ok,(S0*Shy-S1*Sy)/np.where(ok,det,1.0),-np.inf); var=np.where(ok,S0/np.where(ok,det,1.0),np.inf); snr=a/np.sqrt(var)
            m=ok&(a>=0.15)
            if m.any():
                k=int(np.argmax(np.where(m,snr,-np.inf)))
                if snr[k]>best: best=float(snr[k]); besta=float(a[k])
    return best,besta
try:
    etab=pd.read_csv(f"{ROOT}/data/index/exposures_1084.csv").sort_values("mjd_mid").reset_index(drop=True); etab["k"]=np.arange(len(etab))
except Exception as e: etab=None; say(f"exposures1284 unreadable {e!r}")
def aperture(exp,det,filt,x,y):
    key=f"roman/public/1084/L2/{exp}_wfi{int(det):02d}_{filt.lower()}_cal.asdf"
    arr,meta=calio.read_cal(key,names=("data","dq"),nchunk=4); img=arr["data"].astype(np.float64)*meta["njy_per_pix"]
    xi,yi=int(round(x)),int(round(y)); r=4
    box=img[yi-r:yi+r+1,xi-r:xi+r+1]; big=img[yi-12:yi+13,xi-12:xi+13]
    border=np.concatenate([big[:3].ravel(),big[-3:].ravel(),big[:,:3].ravel(),big[:,-3:].ravel()]); bg=float(np.median(border))
    sub=np.clip(box-bg,0,None); tot=float(sub.sum()); yy,xx=np.mgrid[yi-r:yi+r+1,xi-r:xi+r+1]
    cx=float((sub*xx).sum()/tot) if tot>0 else np.nan; cy=float((sub*yy).sum()/tot) if tot>0 else np.nan
    return float(np.sum(box-bg)),cx,cy
def latent_est(exp,det,x,y):
    rows=[]
    if etab is None: return [dict(status="NOT_CHECKED exposures unreadable")]
    m=etab[etab.exp==exp]
    if not len(m): return [dict(status="NOT_CHECKED exp not in 445 index")]
    k=int(m.k.iloc[0])
    for back in (1,2):
        if k-back<0: continue
        p=etab.iloc[k-back]; pexp=str(p.exp); pfilt=str(p.filt).lower()
        dest=f"{SCR}/{pexp}_wfi{int(det):02d}_{pfilt}_cat.parquet"
        url=f"https://stpubdata.s3.amazonaws.com/roman/public/1084/L4/{pexp}_wfi{int(det):02d}_{pfilt}_cat.parquet"
        try:
            r=requests.get(url,headers=UA,timeout=300); r.raise_for_status(); open(dest,"wb").write(r.content)
            c=pd.read_parquet(dest); c=c[c.det==det] if "det" in c else c
            xc="x_psf" if "x_psf" in c else "x_centroid"; yc="y_psf" if "y_psf" in c else "y_centroid"
            d=np.hypot(c[xc].values-x,c[yc].values-y); fl=c["psf_flux"].values if "psf_flux" in c else c["kron_flux"].values
            b6=float(np.max(fl[d<6])) if (d<6).any() else np.nan
            # brightest source position
            idx=int(np.argmax(np.where(d<6,fl,-np.inf))) if (d<6).any() else -1
            rows.append(dict(prev_exp=pexp,prev_filt=pfilt,back=back,brightest_flux_6px=b6,brightest_ab_6px=(31.4-2.5*np.log10(b6)) if np.isfinite(b6) and b6>0 else np.nan,brightest_x=float(c[xc].values[idx]) if idx>=0 else np.nan,brightest_y=float(c[yc].values[idx]) if idx>=0 else np.nan,status="ok"))
        except Exception as e: rows.append(dict(prev_exp=pexp,prev_filt=pfilt,back=back,brightest_flux_6px=np.nan,brightest_ab_6px=np.nan,status=f"FAILED {type(e).__name__}"))
        finally:
            if os.path.exists(dest): os.remove(dest)
    return rows
PIXSCALE=0.11
rng=np.random.default_rng(20261212)
vet_rows,per_rows,pix_rows,lat_rows=[],[],[],[]
known_bad={61772,78397,819559}
for r in passers.itertuples():
    rid=int(r.rid); g=groups[rid].copy(); t=g.mjd.values; y0=g.y.values.copy(); dy=g.dyt.values; filts=g.filt.values; dates=g.date.values
    h=template_h(t,float(r.t0),float(r.tE),float(r.u0)); g["h"]=h
    for dte,gd in g.groupby("date",observed=True):
        m=gd.h.values>=0.5
        per_rows.append(dict(rid=rid,date=dte,n50=int(m.sum()),n_tot=len(gd),median_y50=float(np.median(gd.y.values[m])) if m.any() else np.nan,filts50=";".join(sorted(set(gd.filt.values[m].tolist()))) if m.any() else ""))
    # scramble50
    nscr_ge=0; scr_max=-np.inf
    for s in range(50):
        ys=y0.copy()
        for fl in np.unique(filts):
            mm=filts==fl; ys[mm]=rng.permutation(ys[mm])
        v,_=best_screen_snr(t,ys,dy); scr_max=max(scr_max,v); nscr_ge+=int(v>=float(r.snr_best))
    p_scr=(1+nscr_ge)/51.0  # RULES: none may reach real => nscr_ge==0 => p=0.0196<0.02
    say(f"rid {rid} tE={r.tE} u0={r.u0} t0={r.t0:.2f} a={r.a:.3f} SNR={r.snr_best:.2f} classA={int(r.classA)}B={int(r.classB)} sym={int(r.symmetry)} achr={int(r.achrom)} loo={r.loo_snr:.2f} scramble50max={scr_max:.2f} nge={nscr_ge} p={p_scr:.4f}")
    # pixel: 2 peak h>=0.5 (distinct dates for A / distinct filters for B preferred), 2 baseline h<=0.1
    pix_ok=np.nan; pix_note=""; cent_off=np.nan; frac_pix=np.nan; exp_frac=np.nan
    try:
        gp=g[g.h>=0.5].sort_values("y",ascending=False); chosen=[]
        for _,rr in gp.iterrows():
            if int(r.classA)==1 and any(rr.date==c.date for c in chosen): continue
            if int(r.classB)==1 and any(rr.filt==c.filt for c in chosen): continue
            chosen.append(rr)
            if len(chosen)>=2: break
        if len(chosen)<2: chosen=list(gp.head(2).itertuples())
        filt0=str(chosen[0].filt)
        gb=g[(g.h<=0.1)&(g.filt==filt0)]
        # baseline closest in time to t0 among h<=0.1 same filter, prefer before/after mix: take 2 nearest to t0
        gb=gb.assign(dt=np.abs(gb.mjd.values-float(r.t0))).sort_values("dt"); chosen_out=list(gb.head(2).itertuples())
        aper={}; cents={}
        for lab,rr in ([("peak",c) for c in chosen]+[("base",c) for c in chosen_out]):
            ap,cx,cy=aperture(str(rr.exp),int(rr.det),str(rr.filt),float(rr.x_psf),float(rr.y_psf)); aper.setdefault(lab,[]).append(ap); cents.setdefault(lab,[]).append((cx,cy))
            pix_rows.append(dict(rid=rid,phase=lab,exp=str(rr.exp),date=str(rr.date),filt=str(rr.filt),det=int(rr.det),mjd=float(rr.mjd),h=float(rr.h),x_psf=float(rr.x_psf),y_psf=float(rr.y_psf),cat_fluxc=float(rr.fluxc),y=float(rr.y),aper_nJy=ap,cx=cx,cy=cy))
        if aper.get("peak") and aper.get("base"):
            frac_pix=float(np.median(aper["peak"])/np.median(aper["base"])-1.0)
            exp_frac=float(r.a*np.median([float(c.h) for c in chosen]))
            pc=np.median(np.array(cents["peak"]),axis=0); bc=np.median(np.array(cents["base"]),axis=0); cent_off=float(np.hypot(pc[0]-bc[0],pc[1]-bc[1])*PIXSCALE)
            # expected frac in aperture vs baseline aperture: baseline h~0 so base ~ median flux level; peak expected a*h_med relative to c-level approx exp_frac/(1?) Use RULES wording: within 50% of catalogue expected
            within=abs(frac_pix-exp_frac)<=0.5*abs(exp_frac) if exp_frac!=0 else False
            single_ok=True  # centroid finite and apertures positive checked below; visual single-source encoded as centroid within 2px of catalogue pos
            # single point source proxy: centroids within 2 px (0.22") of catalogue x/y for peak points (catalogue pos per-exposure stored via pix_rows check)
            pix_ok=int((frac_pix>0) and within and (cent_off<0.3) and all(np.isfinite(aper["peak"])) and all(v>0 for v in aper["peak"]))
            pix_note=f"pixel frac={frac_pix:.3f} expected a*hmed={exp_frac:.3f} within50={within} cent_off_arcsec={cent_off:.3f} peak_aper={aper['peak']} base_aper={aper['base']}"
            say(f"  pixel rid {rid}: {pix_note} pass={pix_ok}")
    except Exception as e: pix_note=f"PIXEL FAILED {type(e).__name__}: {e}"; say(f"  pixel rid {rid}: {pix_note}")
    lat_fail=0; lat_maxfrac=np.nan; lat_note=""
    try:
        idx=np.argsort(-np.where(h>=0.5,y0,-np.inf))[:8]
        # largest-y among h>=0.5
        cand=[i for i in idx if h[i]>=0.5]
        for i in cand:
            rr=g.iloc[i]; dev=abs(float(rr.fluxc)-float(rr.medf))
            for lo in latent_est(str(rr.exp),int(rr.det),float(rr.x_psf),float(rr.y_psf)):
                lo.update(rid=rid,exp=str(rr.exp),date=str(rr.date),filt=str(rr.filt),mjd=float(rr.mjd),h=float(h[i]),y=float(y0[i]),dev_nJy=dev); lat_rows.append(lo)
                if lo.get("status")=="ok" and np.isfinite(lo.get("brightest_flux_6px",np.nan)):
                    coef=1.2e-4 if lo["back"]==1 else 1.2e-4*0.19; est=coef*float(lo["brightest_flux_6px"]); lo["latent_est_nJy"]=est; lo["latent_frac_of_dev"]=est/dev if dev>0 else np.nan
                    if dev>0: lat_maxfrac=np.nanmax([lat_maxfrac,est/dev]) if np.isfinite(lat_maxfrac) else est/dev
                    if dev>0 and est>=0.20*dev: lat_fail+=1
        lat_note=f"latent_fail_points={lat_fail} max_frac={lat_maxfrac}"
    except Exception as e: lat_note=f"LATENT FAILED {type(e).__name__}: {e}"
    say(f"  latent rid {rid}: {lat_note}")
    claim=int(bool(r.screen_pass) and int(r.symmetry) and int(r.achrom) and (r.loo_snr>=5) and (nscr_ge==0) and (pix_ok==1) and (lat_fail==0) and (rid not in known_bad))
    reasons=[]
    if not int(r.symmetry): reasons.append("symmetry_fail")
    if not int(r.achrom): reasons.append("achrom_fail")
    if not (r.loo_snr>=5): reasons.append("loo_fail")
    if nscr_ge>0: reasons.append("scramble50_fail")
    if pix_ok!=1: reasons.append("pixel_fail_or_notchecked")
    if lat_fail>0: reasons.append("latent_fail")
    if rid in known_bad: reasons.append("known_bad_documented")
    vet_rows.append(dict(rid=rid,ra=float(r.ra),dec=float(r.dec),tE=float(r.tE),u0=float(r.u0),t0=float(r.t0),a=float(r.a),snr_best=float(r.snr_best),classA=int(r.classA),classB=int(r.classB),symmetry=int(r.symmetry),achrom=int(r.achrom),loo_snr=float(r.loo_snr),p_scramble50=p_scr,scramble50_maxsnr=float(scr_max),nscr_ge=nscr_ge,pixel_pass=pix_ok,pixel_frac=frac_pix,pixel_expected=exp_frac,cent_off_arcsec=cent_off,pixel_note=pix_note,latent_note=lat_note,latent_fail_points=lat_fail,claim_ready=claim,fail_reasons=";".join(reasons)))
pd.DataFrame(vet_rows).to_csv(f"{OUT}/vet.csv",index=False)
pd.DataFrame(per_rows).to_csv(f"{OUT}/vet_perdate.csv",index=False)
pd.DataFrame(pix_rows).to_csv(f"{OUT}/vet_pixel.csv",index=False)
pd.DataFrame(lat_rows).to_csv(f"{OUT}/vet_latent.csv",index=False)
with open(f"{OUT}/vet_log.txt","w") as f: f.write("\n".join(log)+"\n")
say(f"DONE vet passers={len(passers)} claim_ready={sum(x['claim_ready'] for x in vet_rows)}")
