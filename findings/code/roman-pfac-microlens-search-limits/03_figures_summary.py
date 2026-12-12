"""Figures+summary (RULES sec.8): screen plane, injection recovery, event curves."""
import os
for _k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"): os.environ[_k]="1"
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
ROOT="."; SRC=f"{ROOT}/work/muse_deepvar/results"; OUT=f"{ROOT}/work/muse_microlens/results"; FIG=f"{ROOT}/work/muse_microlens/figs"; os.makedirs(FIG,exist_ok=True)
lines=[]
def say(s): print(s,flush=True); lines.append(str(s))
real=pd.read_csv(f"{OUT}/screen_real.csv"); scr=pd.read_csv(f"{OUT}/screen_scramble.csv"); inv=pd.read_csv(f"{OUT}/screen_inverted.csv"); inj=pd.read_csv(f"{OUT}/injections_microlens.csv")
for nm,d in [("real",real),("scramble",scr),("inverted",inv)]:
    say(f"{nm}: n={len(d)} pass={int(d.screen_pass.sum())} A={int(d.classA.sum())} B={int(d.classB.sum())} vet234={int(d.vet234.sum())} max_snr_all={d.snr_all.max():.2f} max_snr_best={d.snr_best.max():.2f} n_snr8_a015={int(((d.snr_best>=8)&(d.a>=0.15)).sum())}")
    if int(d.screen_pass.sum()): say(" passers: "+"; ".join(f"rid{int(r.rid)}({r.ra:.5f},{r.dec:.5f}) tE{r.tE} u0{r.u0} t0{r.t0:.2f} a{r.a:.3f} SNR{r.snr_best:.1f} A{int(r.classA)}B{int(r.classB)} sym{int(r.symmetry)} achr{int(r.achrom)} loo{r.loo_snr:.1f} n50={int(r.n50)} dates={r.dates50} filts={r.filts50}" for r in d[d.screen_pass==1].itertuples()))
# injection recovery
g=inj.groupby(["tE_inj","u0_inj","a_inj"]).agg(n=("screen_pass","size"),npass=("screen_pass","sum"),nA=("classA","sum"),nB=("classB","sum"),nvet=("vet234","sum"),nprecvet=("precise","sum")).reset_index()
# precise&vet separately
inj["prec_vet"]=((inj.vet234==1)&(inj.precise==1)).astype(int)
gp=inj.groupby(["tE_inj","u0_inj","a_inj"])["prec_vet"].sum().reset_index().rename(columns={"prec_vet":"nprec_vet"})
g=g.merge(gp,on=["tE_inj","u0_inj","a_inj"]); g["eff_pass"]=g.npass/g.n; g["eff_vet234"]=g.nvet/g.n; g["eff_prec_vet"]=g.nprec_vet/g.n
g.to_csv(f"{OUT}/injection_recovery.csv",index=False); say("\nINJECTION RECOVERY:"); say(g.to_string(index=False))
# limits
nclaim=0
try:
    v=pd.read_csv(f"{OUT}/vet.csv"); nclaim=int(v.claim_ready.sum()) if len(v) else 0; say(f"\nvet claim_ready={nclaim}"); 
    if len(v): say(v.to_string(index=False))
except Exception as e: say(f"vet unreadable {e!r}")
if nclaim==0:
    say("\n95% upper limits (0 claim-ready): 1-0.05^(1/(2649*eff_headline)), eff_headline=vet234 fraction; eff=0 => no finite limit")
    for r in g.itertuples():
        eff=r.eff_vet234
        lim=(1-0.05**(1/(2649*eff))) if eff>0 else np.inf
        say(f" tE={r.tE_inj} u0={r.u0_inj} a={r.a_inj}: eff_screen={r.eff_pass:.3f} eff_vet234={eff:.3f} eff_precvet={r.eff_prec_vet:.3f} limit_frac={lim:.6f} ({lim*100:.3f}%)")
# figs
fig,ax=plt.subplots(figsize=(7,5))
for d,lab,col,mk in [(scr,"scrambled","tab:orange","x"),(inv,"inverted","tab:green","^"),(real,"real","tab:blue",".")]:
    dd=d[np.isfinite(d.a)&(d.a<3)]
    ax.scatter(dd.a,dd.snr_best,s=28 if lab!="real" else 12,c=col,marker=mk,alpha=0.6,label=f"{lab} pass={int(d.screen_pass.sum())}")
ax.axhline(8,color="k",ls="--",lw=1); ax.axvline(0.15,color="k",ls="--",lw=1); ax.set_xlabel("screen-best peak amplitude a (a<3 shown)"); ax.set_ylabel("screen-best SNR")
ax.set_title("Microlens screen plane: real vs controls (cuts dashed)"); ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(f"{FIG}/screen_plane.png",dpi=150); plt.close(fig)
fig,axes=plt.subplots(1,2,figsize=(10,4),sharey=True)
for ax,a_true in zip(axes,[0.2,0.5]):
    for u0,col in [(0.3,"tab:blue"),(0.7,"tab:orange")]:
        sub=g[(g.a_inj==a_true)&(g.u0_inj==u0)].sort_values("tE_inj")
        ax.plot(sub.tE_inj,sub.eff_pass,"o-",color=col,label=f"u0={u0} screen"); ax.plot(sub.tE_inj,sub.eff_vet234,"s--",color=col,label=f"u0={u0} +vet234")
    ax.set_xscale("log"); ax.set_xlabel("injected tE (d)"); ax.set_title(f"a_true={a_true}"); ax.set_ylim(-0.05,1.05); ax.grid(alpha=0.3); ax.legend(fontsize=7)
axes[0].set_ylabel("fraction of 150 injections"); fig.suptitle("Microlens injection recovery vs tE"); fig.tight_layout(); fig.savefig(f"{FIG}/injection_recovery.png",dpi=150); plt.close(fig)
# light curves
lc=pd.read_parquet(f"{SRC}/lightcurves.parquet"); off=pd.read_csv(f"{SRC}/ensemble_offsets.csv")
corr={(r.date,r.filt):(r.offset if abs(r.offset)>=0.02 else 0.0) for r in off.itertuples()}
lc["c"]=[corr.get((d,f),0.0) for d,f in zip(lc.date.values,lc.filt.values)]; lc["fluxc"]=lc.flux.values/(1+lc.c.values)
med=lc.groupby(["rid","filt"],observed=True)["fluxc"].transform("median"); lc["y"]=lc.fluxc.values/med.values-1.0
def A(u): return (u*u+2)/(u*np.sqrt(u*u+4))
def hfun(t,t0,tE,u0): return (A(np.sqrt(u0*u0+((t-t0)/tE)**2))-1)/(A(u0)-1)
show=real[real.screen_pass==1].sort_values("snr_best",ascending=False); lab="passer"
if len(show)==0: show=real[(real.a>=0.15)&(real.snr_best>=8)].sort_values("snr_best",ascending=False).head(6); lab="DIAGNOSTIC snr>=8 a>=0.15 (not passer)"
say(f"\nevent figure: {len(show)} curves ({lab})")
if len(show):
    cols={"f087":"tab:blue","f106":"tab:orange","f129":"tab:green","f158":"tab:red","f184":"tab:purple"}
    fig,axes=plt.subplots(len(show),1,figsize=(9,2.8*len(show)),squeeze=False)
    for ax,r in zip(axes[:,0],show.itertuples()):
        gg=lc[lc.rid==r.rid].sort_values("mjd"); t=gg.mjd.values
        for f,sub in gg.groupby("filt"):
            ax.scatter(sub.mjd,sub.y,s=10,c=cols.get(str(f),"k"),alpha=0.7,label=str(f))
        ts=np.linspace(t.min(),t.max(),500); ax.plot(ts,r.c+r.a*hfun(ts,r.t0,r.tE,r.u0),color="k",lw=1.2,label="best microlens")
        # zoom inset span around t0 +-3tE if within data
        ax.set_xlim(max(t.min(),r.t0-4*r.tE-2),min(t.max(),r.t0+4*r.tE+2)); ax.set_xlabel("MJD"); ax.set_ylabel("y=flux/med-1")
        ax.set_title(f"rid {int(r.rid)} tE={r.tE} u0={r.u0} t0={r.t0:.2f} a={r.a:.3f} SNR={r.snr_best:.1f} A{int(r.classA)}B{int(r.classB)} [{lab}]",fontsize=9); ax.legend(fontsize=7,ncol=3)
    fig.tight_layout(); fig.savefig(f"{FIG}/event_lightcurves.png",dpi=150); plt.close(fig)
with open(f"{OUT}/summary.txt","w") as f: f.write("\n".join(lines)+"\n")
say("DONE03")
