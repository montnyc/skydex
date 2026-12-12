import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
"""Density-map and summary figures. usage: 03_figs.py"""
import json, warnings
warnings.simplefilter("ignore")
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
os.makedirs("work/muse_voids/figs",exist_ok=True)
for prog in ["1049","1062","1084"]:
    summ=json.load(open(f"work/muse_voids/census_{prog}.json"))
    cent=pd.read_csv(f"work/muse_voids/centres_{prog}.csv")
    xs=np.sort(cent.x.unique()); ys=np.sort(cent.y.unique())
    def grid(col):
        g=np.full((len(ys),len(xs)),np.nan)
        xi=np.searchsorted(xs,cent.x.values); yi=np.searchsorted(ys,cent.y.values)
        g[yi,xi]=cent[col].values; return g
    Nmed=summ["full"]["Nmed"]
    ratio=grid("N_full")/Nmed; elig=grid("eligible").astype(bool); void=grid("void_full").astype(bool)
    cov=grid("covfrac")
    fig,axes=plt.subplots(1,3,figsize=(15,4.6))
    im=axes[0].imshow(np.where(elig,ratio,np.nan),origin="lower",extent=[xs.min(),xs.max(),ys.min(),ys.max()],
                      cmap="viridis",vmin=0.3,vmax=1.6,aspect="equal")
    axes[0].contour(xs,ys,np.where(void,1.0,np.nan),levels=[0.5],colors="red",linewidths=1.2)
    axes[0].set_title(f"{prog} density ratio N/Nmed (R=4 arcmin)\nred = void apertures (<=0.60)")
    axes[0].set_xlabel("x (arcmin)"); axes[0].set_ylabel("y (arcmin)"); fig.colorbar(im,ax=axes[0],shrink=0.85)
    im=axes[1].imshow(cov,origin="lower",extent=[xs.min(),xs.max(),ys.min(),ys.max()],cmap="gray_r",vmin=0,vmax=1,aspect="equal")
    axes[1].set_title(f"{prog} coverage fraction (sky-cell proxy)\neligible >=0.90")
    axes[1].set_xlabel("x (arcmin)"); fig.colorbar(im,ax=axes[1],shrink=0.85)
    G=pd.read_parquet(f"work/muse_mergers/parent_{prog}.parquet")
    try: vg=pd.read_parquet(f"work/muse_voids/void_galaxies_{prog}.parquet")
    except Exception: vg=pd.DataFrame(columns=["m158"])
    bins=np.linspace(18,24,25)
    axes[2].hist(G.m158.values,bins=bins,density=True,color="0.7",label=f"field (n={len(G)})")
    if len(vg): axes[2].hist(vg.m158.values,bins=bins,density=True,histtype="step",color="darkred",lw=1.8,label=f"void union (n={len(vg)})")
    axes[2].axvline(22,color="k",ls="--",lw=1); axes[2].set_title(f"{prog} m158: void galaxies vs field\ndashed = bright-limit cut 22")
    axes[2].set_xlabel("m158"); axes[2].legend(fontsize=8); axes[2].grid(alpha=0.3)
    fig.suptitle(f"muse_voids {prog}: projected density (NOT 3D voids; most sources have no redshift)",fontsize=11)
    fig.tight_layout(); fig.savefig(f"work/muse_voids/figs/density_{prog}.png",dpi=130); plt.close(fig)
    print(prog,"fig done",flush=True)
fig,ax=plt.subplots(figsize=(8,4.2))
labels=[]; vals=[]; errs=[]; cols=[]
for prog in ["1049","1062","1084"]:
    c=json.load(open(f"work/muse_voids/controls_{prog}.json"))
    for nm in ["real","uniform","stratified"]:
        v=c[nm].get("void_frac",c[nm].get("void_frac_mean",0.0)); e=c[nm].get("void_frac_sd",0.0)
        labels.append(f"{prog} {nm}"); vals.append(v); errs.append(e); cols.append("tab:blue" if nm=="real" else "tab:orange")
x=np.arange(len(vals))
ax.bar(x,vals,yerr=errs,color=cols,capsize=2)
ax.set_xticks(x); ax.set_xticklabels(labels,fontsize=7,rotation=30,ha="left")
ax.set_ylabel("void-aperture fraction of eligible centres")
ax.set_title("Void fraction real vs shuffled-position controls (frozen 0.60x median, R=4 arcmin)")
ax.grid(alpha=0.3,axis="y"); fig.tight_layout(); fig.savefig("work/muse_voids/figs/controls_voidfrac.png",dpi=130); plt.close(fig)
print("controls fig done")
