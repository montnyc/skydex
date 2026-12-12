import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import sys, warnings, numpy as np, pandas as pd
warnings.simplefilter("ignore")
from scipy.spatial import cKDTree
TARGETS={
 "NGC1433":dict(ra=55.506354,dec=-47.222014,dist=9.04),
 "NGC3213":dict(ra=155.322197,dec=19.651721,dist=21.984),
 "NGC7145":dict(ra=328.334196,dec=-47.882563,dist=23.60),
 "PGC028923":dict(ra=150.043203,dec=2.155949,dist=27.79),
}
for v in TARGETS.values(): v["peak"]=5*np.log10(v["dist"]*1e6/10)-8.5
def point_mask(M):
    m=np.ones(len(M),bool)
    m&=np.isfinite(M.sn_158.values)&(M.sn_158.values>=8)
    m&=np.isfinite(M.sn_062.values)&(M.sn_062.values>=5)
    m&=np.isfinite(M.fluxfrac_radius_50_158.values)&(M.fluxfrac_radius_50_158.values<=0.22)
    m&=np.isfinite(M.fluxfrac_radius_50_062.values)&(M.fluxfrac_radius_50_062.values<=0.20)
    m&=np.isfinite(M.sharpness_158.values)&(np.abs(M.sharpness_158.values)<=2.0)
    m&=np.isfinite(M.ellipticity_158.values)&(M.ellipticity_158.values<=0.5)
    m&=np.isfinite(M.is_extended_158.values)&(M.is_extended_158.values==0)
    m&=np.isfinite(M.nn_distance_158.values)&(M.nn_distance_158.values>=0.8)
    return m
def annulus_cov(tree,cx,cy,r_in,r_out,step):
    xs=np.arange(cx-r_out,cx+r_out+step,step); ys=np.arange(cy-r_out,cy+r_out+step,step)
    XX,YY=np.meshgrid(xs,ys); XX=XX.ravel(); YY=YY.ravel()
    rr=np.hypot(XX-cx,YY-cy); sel=(rr>=r_in)&(rr<r_out); XX,YY=XX[sel],YY[sel]
    if not len(XX): return 0.0,0.0
    d,_=tree.query(np.c_[XX,YY],k=2)
    frac=float(np.sum(d[:,1]<=20.0))/len(XX)
    return frac*np.pi*(r_out**2-r_in**2), frac
def analyse(name):
    cfg=TARGETS[name]; ra0,dec0=cfg["ra"],cfg["dec"]; ka=206265.0/(cfg["dist"]*1e3)
    step=max(8.0,ka)
    M=pd.read_parquet(f"work/muse_gc_outer/sample/{name}_matched.parquet")
    P=pd.read_parquet(f"work/muse_gc_outer/sample/{name}_f158pos.parquet")
    print(f"\n=== {name} dist={cfg["dist"]} peak={cfg["peak"]:.2f} ka={ka:.2f} as/kpc step={step:.1f} matched={len(M)} f158pos={len(P)}",flush=True)
    M["r_kpc"]=M.sep_arcsec.values/ka
    M["x_as"]=(M.ra.values-ra0)*np.cos(np.radians(dec0))*3600
    M["y_as"]=(M.dec.values-dec0)*3600
    M["col_062_158"]=M.mag_062.values-M.mag_158.values
    pm=point_mask(M)
    gcmag=(M.mag_158.values>=cfg["peak"]-1.5)&(M.mag_158.values<=cfg["peak"]+1.5)
    gccol=(M.col_062_158.values>=0.7)&(M.col_062_158.values<=2.8)
    gc=pm&gcmag&gccol
    print(f" point={int(pm.sum())} gcbox_allbuild={int(gc.sum())} max_r_kpc_sample={M.r_kpc.max():.1f}",flush=True)
    px=(P.ra.values-ra0)*np.cos(np.radians(dec0))*3600; py=(P.dec.values-dec0)*3600
    tree=cKDTree(np.c_[px,py])
    R=450*ka
    xs=np.arange(-R,R+step,step); ys=np.arange(-R,R+step,step)
    XX,YY=np.meshgrid(xs,ys); XX=XX.ravel(); YY=YY.ravel()
    d,_=tree.query(np.c_[XX,YY],k=2)
    covered=d[:,1]<=20.0
    rgrid=np.hypot(XX,YY)/ka
    def covbin(lo,hi):
        sel=(rgrid>=lo)&(rgrid<hi); n=int(sel.sum()); c=int(covered[sel].sum())
        frac=c/n if n else 0.0; geom=np.pi*((hi*ka)**2-(lo*ka)**2)
        return frac*geom, frac, geom
    A_ctrl,f_ctrl,G_ctrl=covbin(300,450)
    n_ctrl=int((gc&(M.r_kpc.values>=300)&(M.r_kpc.values<450)).sum())
    print(f" CTRL 300-450: n={n_ctrl} covfrac={f_ctrl:.3f} A_cov={A_ctrl:.3e}",flush=True)
    bins=[(35,70),(70,120),(120,180),(180,250),(250,300),(35,120),(35,250)]
    rows=[]
    for lo,hi in bins:
        Ab,fb,Gb=covbin(lo,hi)
        n=int((gc&(M.r_kpc.values>=lo)&(M.r_kpc.values<hi)).sum())
        scale=Ab/A_ctrl if A_ctrl>0 else np.nan
        exp=n_ctrl*scale; exc=n-exp; sig=np.sqrt(n+scale**2*n_ctrl) if np.isfinite(scale) else np.nan
        rows.append(dict(target=name,bin_kpc=f"{lo}-{hi}",lo=lo,hi=hi,n=n,covfrac=fb,A_cov=Ab,A_geom=Gb,n_ctrl=n_ctrl,A_ctrl=A_ctrl,expected=exp,excess=exc,sigma=sig,nsig=exc/sig if sig and sig>0 else np.nan))
        print(f"  bin {lo}-{hi}: n={n} covfrac={fb:.3f} exp={exp:.1f} excess={exc:.1f} +- {sig:.1f} ({exc/sig if sig>0 else 0:.2f}s)",flush=True)
    B=pd.DataFrame(rows); B.to_csv(f"work/muse_gc_outer/results/{name}_outer_bins.csv",index=False)
    def get(lo,hi):
        r=B[(B.lo==lo)&(B.hi==hi)].iloc[0]; return r
    prim=get(35,250); core=get(35,120)
    sig70=get(35,70); ctrl70=get(70,120)
    n_ctrl_A2=int(ctrl70.n); A_ctrl_A2=float(ctrl70.A_cov); cov_ctrl_A2=float(ctrl70.covfrac)
    scale_A2=float(sig70.A_cov)/A_ctrl_A2 if A_ctrl_A2>0 else np.nan
    exp_A2=n_ctrl_A2*scale_A2; exc_A2=float(sig70.n)-exp_A2
    sig_A2=float(np.sqrt(float(sig70.n)+scale_A2**2*n_ctrl_A2)) if np.isfinite(scale_A2) else np.nan
    use_fallback=bool((f_ctrl<0.10) or (n_ctrl<20))
    print(" A2: use_fallback=",use_fallback,"n35-70=",int(sig70.n),"nctrl70-120=",n_ctrl_A2,"scale=",scale_A2,"excess=",exc_A2,"+-",sig_A2,flush=True)
    # searched radius: largest bin edge with covfrac>=0.5 among signal sub-bins in order
    searched=35.0
    for lo,hi in [(35,70),(70,120),(120,180),(180,250)]:
        if get(lo,hi).covfrac>=0.5: searched=float(hi)
    # peak+-1 mag in 35-250
    pkad=(M.mag_158.values>=cfg["peak"]-1.0)&(M.mag_158.values<=cfg["peak"]+1.0)
    gpk=pm&pkad&gccol
    npk=int((gpk&(M.r_kpc.values>=35)&(M.r_kpc.values<250)).sum()); npka=int((gpk&(M.r_kpc.values>=300)&(M.r_kpc.values<450)).sum())
    sc=prim.A_cov/A_ctrl; epk=npk-npka*sc; spk=np.sqrt(npk+sc**2*npka)
    print(f" PEAK1 35-250: n={npk} exp={npka*sc:.1f} excess={epk:.1f} +- {spk:.1f} ({epk/spk if spk>0 else 0:.2f}s)",flush=True)
    npk2=int((gpk&(M.r_kpc.values>=35)&(M.r_kpc.values<70)).sum()); npka2=int((gpk&(M.r_kpc.values>=70)&(M.r_kpc.values<120)).sum())
    epk2=npk2-npka2*scale_A2; spk2=float(np.sqrt(npk2+scale_A2**2*npka2)) if np.isfinite(scale_A2) else np.nan
    print(" PEAK1-A2 35-70 vs 70-120: n=",npk2,"exp=",npka2*scale_A2,"excess=",epk2,"+-",spk2,flush=True)
    # sidebands D
    sb={}
    for lab,lo_m,hi_m in [("bright",cfg["peak"]-3.0,cfg["peak"]-1.5),("faint",cfg["peak"]+1.5,cfg["peak"]+3.0)]:
        mb=(M.mag_158.values>=lo_m)&(M.mag_158.values<hi_m); mm=pm&mb&gccol
        n1=int((mm&(M.r_kpc.values>=35)&(M.r_kpc.values<250)).sum()); na=int((mm&(M.r_kpc.values>=300)&(M.r_kpc.values<450)).sum())
        e=n1-na*sc; s=np.sqrt(n1+sc**2*na); sb[lab]=(n1,na*sc,e,s)
        print(f" SIDEBAND {lab}: n={n1} exp={na*sc:.1f} excess={e:.1f} +- {s:.1f}",flush=True)
    # B-prime offsets: 35-120 annulus, displacement 370-600 kpc, seed 20261212
    rng=np.random.default_rng(20261212); off=[]; offrows=[]; tries=0
    gx=M.x_as.values; gy=M.y_as.values
    geom_core=np.pi*((120*ka)**2-(35*ka)**2)
    while len(off)<12 and tries<300 and not use_fallback:
        tries+=1
        ang=rng.uniform(0,2*np.pi); rad=rng.uniform(370*ka,600*ka)
        cx,cy=rad*np.cos(ang),rad*np.sin(ang)
        Aa,fa=annulus_cov(tree,cx,cy,35*ka,120*ka,step)
        if fa<0.8: continue
        rr=np.hypot(gx-cx,gy-cy)/ka
        n1=int((gc&(rr>=35)&(rr<120)).sum())
        ncorr=n1*(geom_core/Aa) if Aa>0 else np.nan
        off.append(ncorr); offrows.append(dict(cx_kpc=cx/ka,cy_kpc=cy/ka,covfrac=fa,n=n1,ncorr=ncorr))
        print(f"  offsetB {len(off)}: ({cx/ka:.0f},{cy/ka:.0f})kpc cov={fa:.2f} n={n1} ncorr={ncorr:.1f}",flush=True)
    off=np.array(off,float)
    off_mean=float(off.mean()) if len(off) else np.nan
    off_sd=float(off.std(ddof=1)) if len(off)>1 else np.nan
    real_core_corr=float(core.n*(np.pi*((250*ka)**2-(35*ka)**2)/(prim.A_cov)) ) if False else float(core.n*(geom_core/core.A_cov)) if core.A_cov>0 else np.nan
    print(f" OFFSETB: n={len(off)} tries={tries} mean={off_mean:.1f} sd={off_sd:.1f} real35-120_corr={real_core_corr:.1f} raw={int(core.n)}",flush=True)
    pd.DataFrame(offrows,columns=["cx_kpc","cy_kpc","covfrac","n","ncorr"]).to_csv(f"work/muse_gc_outer/results/{name}_offsets_outer.csv",index=False)
    offF=[]; offF_rows=[]; triesF=0
    if use_fallback:
        rngF=np.random.default_rng(20261212)
        geom_F=np.pi*((70*ka)**2-(35*ka)**2)
        while len(offF)<12 and triesF<150:
            triesF+=1
            ang=rngF.uniform(0,2*np.pi); rad=rngF.uniform(140*ka,220*ka)
            cx,cy=rad*np.cos(ang),rad*np.sin(ang)
            Aa,fa=annulus_cov(tree,cx,cy,35*ka,70*ka,step)
            if fa<0.5: continue
            rr=np.hypot(gx-cx,gy-cy)/ka
            n1=int((gc&(rr>=35)&(rr<70)).sum())
            ncorr=n1*(geom_F/Aa) if Aa>0 else np.nan
            offF.append(ncorr); offF_rows.append(dict(cx_kpc=cx/ka,cy_kpc=cy/ka,covfrac=fa,n=n1,ncorr=ncorr))
            print("  offsetF",len(offF),"cov=",fa,"n=",n1,"ncorr=",ncorr,flush=True)
    offF=np.array(offF,float)
    offF_mean=float(offF.mean()) if len(offF) else np.nan
    offF_sd=float(offF.std(ddof=1)) if len(offF)>1 else np.nan
    real_F_corr=float(sig70.n*(np.pi*((70*ka)**2-(35*ka)**2)/sig70.A_cov)) if sig70.A_cov>0 else np.nan
    pd.DataFrame(offF_rows,columns=["cx_kpc","cy_kpc","covfrac","n","ncorr"]).to_csv(f"work/muse_gc_outer/results/{name}_offsetsF_outer.csv",index=False)
    print(" OFFSETF: n=",len(offF),"tries=",triesF,"mean=",offF_mean,"sd=",offF_sd,"real35-70_corr=",real_F_corr,flush=True)
    crit_i_A2=bool(exc_A2>=5*sig_A2) if np.isfinite(sig_A2) and sig_A2>0 else False
    crit_ii_A2=bool(epk2>=3*spk2) if np.isfinite(spk2) and spk2>0 else False
    crit_iii_A2=bool(len(offF)>=8 and real_F_corr>offF_mean+3*offF_sd) if len(offF)>=8 else False
    passed_A2=bool(crit_i_A2 and crit_ii_A2 and crit_iii_A2)
    # colour scramble diagnostic C
    pool=pm&(M.r_kpc.values<450)&np.isfinite(M.col_062_158.values)&np.isfinite(M.mag_158.values)
    idx=np.where(pool)[0]; cols=M.col_062_158.values[idx]
    inprim=(M.r_kpc.values[idx]>=35)&(M.r_kpc.values[idx]<250); inmag=gcmag[idx]
    rng2=np.random.default_rng(20261212); scr=[]
    for it in range(50):
        pc=rng2.permutation(cols); scr.append(int((inprim&inmag&(pc>=0.7)&(pc<=2.8)).sum()))
    scr=np.array(scr,float)
    print(f" SCRAMBLE-C: mean={scr.mean():.1f} sd={scr.std(ddof=1):.1f} max={scr.max():.0f} vs real={int(prim.n)}",flush=True)
    cand=M[gc&(M.r_kpc.values>=35)&(M.r_kpc.values<250)].copy(); cand["target"]=name
    cand.to_csv(f"work/muse_gc_outer/results/{name}_gcbox_35_250.csv",index=False)
    crit_i = bool(prim.excess>=5*prim.sigma) if prim.sigma>0 else False
    crit_ii = bool(epk>=3*spk) if spk>0 else False
    crit_iii = bool(len(off)>=8 and real_core_corr>off_mean+3*off_sd)
    info=dict(target=name,dist_mpc=cfg["dist"],peak=cfg["peak"],ka_arcsec_per_kpc=ka,
      n_point=int(pm.sum()),n_gcbox_all=int(gc.sum()),max_r_kpc_sample=float(M.r_kpc.max()),
      searched_radius_kpc=searched,
      cov_35_250=float(prim.covfrac),A_35_250=float(prim.A_cov),n_35_250=int(prim.n),
      cov_35_120=float(core.covfrac),A_35_120=float(core.A_cov),n_35_120=int(core.n),
      cov_ctrl=float(f_ctrl),A_ctrl=float(A_ctrl),n_ctrl=n_ctrl,
      expected_35_250=float(prim.expected),excess_35_250=float(prim.excess),sigma_35_250=float(prim.sigma),nsig_35_250=float(prim.nsig),
      expected_35_120=float(core.expected),excess_35_120=float(core.excess),sigma_35_120=float(core.sigma),
      n_peak1=npk,excess_peak1=float(epk),sigma_peak1=float(spk),
      sb_bright_excess=float(sb["bright"][2]),sb_faint_excess=float(sb["faint"][2]),
      offsetB_n=int(len(off)),offsetB_tries=int(tries),offsetB_mean=off_mean,offsetB_sd=off_sd,
      real_core_corr=real_core_corr,scramble_mean=float(scr.mean()),scramble_sd=float(scr.std(ddof=1)),
      use_fallback=use_fallback,n_35_70=int(sig70.n),cov_35_70=float(sig70.covfrac),A_35_70=float(sig70.A_cov),n_ctrl_A2=n_ctrl_A2,A_ctrl_A2=A_ctrl_A2,cov_ctrl_A2=cov_ctrl_A2,expected_A2=float(exp_A2),excess_A2=float(exc_A2),sigma_A2=float(sig_A2),n_peak1_A2=int(npk2),excess_peak1_A2=float(epk2),sigma_peak1_A2=float(spk2),offsetF_n=int(len(offF)),offsetF_tries=int(triesF),offsetF_mean=offF_mean,offsetF_sd=offF_sd,real_F_corr=real_F_corr,crit_i_A2=crit_i_A2,crit_ii_A2=crit_ii_A2,crit_iii_A2=crit_iii_A2,passed_A2=passed_A2,crit_i=crit_i,crit_ii=crit_ii,crit_iii=crit_iii,passed_all=bool(crit_i and crit_ii and crit_iii))
    pd.DataFrame([info]).to_csv(f"work/muse_gc_outer/results/{name}_summary_outer.csv",index=False)
    print(" summary:",info,flush=True)
    return info
if __name__=="__main__":
    names=sys.argv[1:] or list(TARGETS)
    infos=[analyse(n) for n in names]
    pd.concat([pd.read_csv(f"work/muse_gc_outer/results/{n}_summary_outer.csv") for n in names],ignore_index=True).to_csv("work/muse_gc_outer/results/summary_outer_all.csv",index=False)
    print("done")
