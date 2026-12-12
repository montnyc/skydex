import os
for _k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_k]="1"
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
OUT="work/muse_wdseq/results"; FIG="work/muse_wdseq/figs"; os.makedirs(FIG,exist_ok=True)
lines=[]
def say(s=""):
    print(s,flush=True); lines.append(str(s))
cnt=pd.read_csv(f"{OUT}/counts_by_tier.csv")
say("COUNTS BY TIER (real vs shifted controls; frozen sec7 excess = real-mean(+-0.7 control) >=3 sigma_poisson AND real/mean>=1.5)")
for _,r in cnt.iterrows():
    mc=(r.shift_p07+r.shift_m07)/2; sig=np.sqrt(max(r.real+mc,1)); z=(r.real-mc)/sig; ratio=r.real/mc if mc>0 else np.nan
    ok=(z>=3)&(ratio>=1.5)
    say(f" prog{int(r.prog)} tier{r.tier} clean_n={int(r.clean_n)} real={int(r.real)} shift+0.7={int(r.shift_p07)} shift-0.7={int(r.shift_m07)} shift+1.4(red gauge)={int(r.shift_p14)} scramble_mean={r.scramble_mean:.1f} excess_z={z:.2f} ratio_vs_meanctrl={ratio:.2f} TIER_EXCESS_PASS={ok}")
cf=pd.read_csv(f"{OUT}/cutflow.csv"); say("\nCUTFLOW / extgauge / gaia strict rows:"); say(cf.to_string(index=False))
for fn in ["pixel_1062.csv","pixel_1084.csv"]:
    px=pd.read_csv(f"{OUT}/{fn}")
    say(f"\n{fn} n={len(px)} status={px.status.value_counts(dropna=False).to_dict()}")
    say(f" growth quantiles={np.round(np.nanquantile(px.growth,[0,.25,.5,.75,1]),3)} centroid_off_px max={px.centroid_off_px.max():.3f} ({px.centroid_off_px.max()*0.11:.3f} arcsec)")
    say(f" growth/stars ratio quantiles={np.round(np.nanquantile(px.growth_ratio_to_stars,[0,.25,.5,.75,1]),3)}")
    say(f" L4 dmag vs parent: n={px.l4_dmag_vs_parent.notna().sum()} median={px.l4_dmag_vs_parent.median():.3f} p90={px.l4_dmag_vs_parent.quantile(.9):.3f} max={px.l4_dmag_vs_parent.max():.3f}; L4 sep px max={px.l4_sep_px.max():.2f}")
    say(f" latent_frac_of_pixel_f4 max={px.latent_frac_of_pixel_f4.max():.2e}; latent_est max={px.latent_est_flux.max():.1f} nJy")
    fail=px[(px.growth>1.30)|(px.centroid_off_px>2.7)]
    say(f" pixel growth/centroid outliers (growth>1.30 or cent>2.7px): n={len(fail)}")
    if len(fail): say(fail[["ra","dec","sample_kind","growth","centroid_off_px","growth_ratio_to_stars"]].to_string(index=False))
for prog in (1062,1084):
    p=pd.read_parquet(f"{OUT}/passers_gaia_{prog}.parquet")
    say(f"\nGAIA prog{prog} TierAB n={len(p)} nn<0.5as(duplicate-ish)={int((p.nn_parent_arcsec<0.5).sum())} nn<1as={int((p.nn_parent_arcsec<1).sum())} gaia_support_rows={int(p.gaia_support.sum())} unique_gaia_ids={p[p.gaia_support].gaia_source_id.nunique()} gaia_refute={int(p.gaia_refute.sum())} gaia_match={int(p.gaia_sep.notna().sum())}")
    sk=pd.read_csv(f"{OUT}/skydex_{prog}.csv") if os.path.exists(f"{OUT}/skydex_{prog}.csv") else pd.DataFrame()
    if len(sk): say(f" SKYDEX TierA 2as matches rows={len(sk)} distinct_queries={sk['query'].nunique()} by_finding={sk.finding_id.value_counts().to_dict()}")
sb=pd.read_csv(f"{OUT}/simbad_pixel_sample.csv")
say(f"\nSIMBAD pixel sample n={len(sb)} with_row={int((sb.simbad_n5>0).sum())} by_kind={sb.groupby('sample_kind').simbad_n5.apply(lambda x:(x>0).sum()).to_dict()}")
say(sb.to_string(index=False))
# pm comparison read-only (1062 only): edfs candidates vs box
try:
    ed=pd.read_csv("work/pm/edfs1062/products/edfs_candidates.csv")
    say(f"\npm edfs1062 candidates rows={len(ed)} cols={list(ed.columns)[:20]}")
    say(ed.head(3).to_string(index=False))
except Exception as e:
    say(f"pm edfs candidates read FAILED {e}")
# figures
for prog,blue,box1 in [(1062,"f062",(-2.0,0.30)),(1084,"f106",(-1.5,0.10))]:
    d=pd.read_parquet(f"{OUT}/calib_{prog}.parquet")
    m=(d.m_f158>=17)&(d.m_f158<27)&np.isfinite(d[f"m_{blue}"].values)&(d.ext_f158<0.2)&(d[f"sn_{blue}"]>=8)&(d.sn_f158>=10)
    s=d[m]
    if len(s)>250000: s=s.sample(250000,random_state=1)
    gw=pd.read_csv(f"{OUT}/gaia_wd_calib_{prog}.csv"); gw=gw[(gw.MG>9.5)&(gw.bp_rp<1.0)&(gw.parallax>3)]
    fig,ax=plt.subplots(figsize=(7,5))
    H,xe,ye,im=ax.hist2d(s[f"m_{blue}"]-s.m_f158,s.m_f158,bins=[90,90],cmap="viridis",norm=matplotlib.colors.LogNorm())
    ax.set_xlabel(f"colour {blue}-f158 (AB mag)"); ax.set_ylabel("m_F158 (AB)")
    ax.set_xlim(-2.5,3.5); ax.set_ylim(27,17)
    for sh,ls in [(0,"red"),(0.7,"orange"),(-0.7,"cyan")]:
        ax.plot([box1[0]+sh,box1[1]+sh,box1[1]+sh,box1[0]+sh,box1[0]+sh],[23,23,18,18,23],color=ls,lw=1.2,ls="-" if sh==0 else "--")
    ax.scatter(gw[f"m_{blue}"]-gw.m_f158,gw.m_f158,marker="*",s=180,edgecolors="k",facecolors="red",label="strict Gaia WD matched")
    ax.legend(fontsize=8); ax.set_title(f"Program {prog} CMD: point-source sample, frozen box (red) + shifted controls (dashed)")
    fig.tight_layout(); fp=f"{FIG}/cmd_{prog}.png"; fig.savefig(fp,dpi=110); plt.close(fig)
    say(f"FIG {fp} bytes={os.path.getsize(fp)} clean_subsample={len(s)}")
open(f"{OUT}/summary.txt","w").write("\n".join(lines)+"\n")
print("DONE09")
