import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import numpy as np, pandas as pd
MB={"NGC1433":-19.06,"NGC3213":-17.728,"NGC7145":-20.037,"PGC028923":-17.594}
S=pd.read_csv("work/muse_gc_outer/results/summary_outer_all.csv")
I=pd.read_csv("work/muse_gc/results/injection_summary.csv").set_index("target")
rows=[]
for _,r in S.iterrows():
    rec=float(I.loc[r.target,"recovery_window"]); conv=10**(0.4*(MB[r.target]+15))
    fb=bool(r.use_fallback)
    if not fb:
        if int(r.offsetB_n)>=8 and np.isfinite(r.offsetB_sd):
            sd_scaled=float(r.offsetB_sd)*np.sqrt(r.A_35_250/r.A_35_120) if r.A_35_120>0 else 0.0
            sig_cons=max(float(r.sigma_35_250),sd_scaled)
        else:
            sd_scaled=np.nan; sig_cons=float(r.sigma_35_250)
        denom_ext=rec*float(r.cov_35_250)*0.789
        n95_ext=(max(float(r.excess_35_250),0)+1.645*sig_cons)/denom_ext if denom_ext>0 else np.nan
        n95_cov=(max(float(r.excess_35_250),0)+1.645*sig_cons)/(rec*0.789)
        headline_cov=float(r.cov_35_250)<0.3
        n_head=n95_cov if headline_cov else n95_ext
        rows.append(dict(target=r.target,dist_mpc=r.dist_mpc,peak=r.peak,use_fallback=False,control_used="300-450kpc A-prime",signal_range="35-250 kpc",
          searched_radius_kpc=float(r.searched_radius_kpc),cov_signal=float(r.cov_35_250),cov_ctrl=float(r.cov_ctrl),
          n_signal=int(r.n_35_250),expected_signal=float(r.expected_35_250),excess_signal=float(r.excess_35_250),sigma_pois=float(r.sigma_35_250),
          offset_n=int(r.offsetB_n),offset_sd=float(r.offsetB_sd) if np.isfinite(r.offsetB_sd) else np.nan,sigma_cons=sig_cons,recovery_window=rec,
          N_95_headline=float(n_head),SN_95_headline=float(n_head*conv),N_95_coveredarea=float(n95_cov),N_95_extrap=float(n95_ext),
          SN_95_coveredarea=float(n95_cov*conv),SN_95_extrap=float(n95_ext*conv),headline_is_coveredarea=bool(headline_cov),
          crit_i=bool(r.crit_i),crit_ii=bool(r.crit_ii),crit_iii=bool(r.crit_iii),passed_all=bool(r.passed_all),
          excess_35_250=float(r.excess_35_250),sigma_35_250=float(r.sigma_35_250),excess_A2=float(r.excess_A2),sigma_A2=float(r.sigma_A2)))
    else:
        if int(r.offsetF_n)>=8 and np.isfinite(r.offsetF_sd):
            sig_cons=max(float(r.sigma_A2),float(r.offsetF_sd))
        else:
            sig_cons=float(r.sigma_A2)
        n95_cov=(max(float(r.excess_A2),0)+1.645*sig_cons)/(rec*0.789)
        denom_ext=rec*float(r.cov_35_70)*0.789
        n95_ext=(max(float(r.excess_A2),0)+1.645*sig_cons)/denom_ext if denom_ext>0 else np.nan
        rows.append(dict(target=r.target,dist_mpc=r.dist_mpc,peak=r.peak,use_fallback=True,control_used="70-120kpc A2 fallback",signal_range="35-70 kpc",
          searched_radius_kpc=float(r.searched_radius_kpc),cov_signal=float(r.cov_35_70),cov_ctrl=float(r.cov_ctrl_A2),
          n_signal=int(r.n_35_70),expected_signal=float(r.expected_A2),excess_signal=float(r.excess_A2),sigma_pois=float(r.sigma_A2),
          offset_n=int(r.offsetF_n),offset_sd=float(r.offsetF_sd) if np.isfinite(r.offsetF_sd) else np.nan,sigma_cons=sig_cons,recovery_window=rec,
          N_95_headline=float(n95_cov),SN_95_headline=float(n95_cov*conv),N_95_coveredarea=float(n95_cov),N_95_extrap=float(n95_ext),
          SN_95_coveredarea=float(n95_cov*conv),SN_95_extrap=float(n95_ext*conv),headline_is_coveredarea=True,
          crit_i=bool(r.crit_i_A2),crit_ii=bool(r.crit_ii_A2),crit_iii=bool(r.crit_iii_A2),passed_all=bool(r.passed_A2),
          excess_35_250=float(r.excess_35_250) if np.isfinite(r.excess_35_250) else np.nan,sigma_35_250=float(r.sigma_35_250) if np.isfinite(r.sigma_35_250) else np.nan,
          excess_A2=float(r.excess_A2),sigma_A2=float(r.sigma_A2)))
    print(rows[-1],flush=True)
L=pd.DataFrame(rows); L.to_csv("work/muse_gc_outer/results/limits_outer.csv",index=False)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig,axes=plt.subplots(2,2,figsize=(10,7),sharex=True,sharey=True)
for ax,name in zip(axes.ravel(),["NGC1433","NGC3213","NGC7145","PGC028923"]):
    B=pd.read_csv("work/muse_gc_outer/results/"+name+"_outer_bins.csv")
    srow=S[S.target==name].iloc[0]; fb=bool(srow.use_fallback)
    B=B[B.bin_kpc.isin(["35-70","70-120","120-180","180-250"])]
    if fb:
        dens=float(srow.n_ctrl_A2)/float(srow.A_ctrl_A2) if srow.A_ctrl_A2>0 else np.nan
        expv=dens*B.A_cov.values; y=B.n.values-expv; e=np.sqrt(B.n.values+(B.A_cov.values/float(srow.A_ctrl_A2))**2*float(srow.n_ctrl_A2))
        ttl=name+": vs A2 70-120 ctrl (fallback)"
    else:
        y=B.excess.values; e=B.sigma.values; ttl=name+": vs 300-450 ctrl"
    x=(B.lo.values+B.hi.values)/2
    m=np.isfinite(y)&np.isfinite(e)
    ax.errorbar(x[m],y[m],yerr=e[m],fmt="o",ms=5,capsize=3)
    ax.axhline(0,color="k",lw=0.8)
    ax.set_title(ttl+" searched to "+format(float(srow.searched_radius_kpc),".0f")+" kpc",fontsize=10)
    ax.set_xlabel("Annulus centre (kpc)"); ax.set_ylabel("GC-box excess vs control")
    ax.set_xticks([50,100,150,200,250])
fig.tight_layout(); fig.savefig("work/muse_gc_outer/results/outer_radial_excess.png",dpi=110)
print("fig bytes",os.path.getsize("work/muse_gc_outer/results/outer_radial_excess.png"))
