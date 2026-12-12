import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"): os.environ[_v]="1"
import sys
sys.path.insert(0,"code/muse_tidalhosts")
import numpy as np, pandas as pd
from tidal_lib import SPS
man=pd.read_csv("work/muse_tidalhosts/results/manifest_f158.csv")
insp=pd.read_csv("work/muse_tidalhosts/results/inspection_log.csv")
discs=pd.read_csv("work/muse_tidalhosts/results/discs.csv")
rows=[]
for _,m in man.iterrows():
    d=discs[discs.disc_id==m.disc_id].iloc[0]
    sub=insp[insp.disc_id==m.disc_id]
    tidal=int(sub["class"].isin(["stream","shell","plume","tail"]).sum())
    arte=int(sub["class"].astype(str).str.startswith("artefact").sum())
    neigh=int((sub["class"]=="neighbour-galaxy").sum())
    area=np.pi*d.R_arcsec**2/3600.0; covarea=area*m["cov"]
    z=np.load(f"work/muse_tidalhosts/mosaics/{m.disc_id}__f158.npz")
    mos=z["mos"]; H=int(z["H"]); bg=float(z["bg"]); S0u=float(z["S0"])
    yy,xx=np.mgrid[-H:H+1,-H:H+1]; rr=np.hypot(xx*SPS,yy*SPS)
    inside=(rr<=d.R_arcsec)&(rr>0.15*d.R_arcsec)&np.isfinite(mos)
    vals=mos[inside]
    rows.append(dict(disc_id=m.disc_id,kind=m.kind,host=m.host,R_arcsec=d.R_arcsec,cov=m["cov"],
        area_arcmin2=round(area,1),covered_arcmin2=round(covarea,1),
        tidal_recorded=tidal,artefact_recorded=arte,neighbour_recorded=neigh,
        tidal_per100arcmin2=round(tidal/covarea*100,3) if covarea>0 else np.nan,
        bg_nJy=bg,S0_nJy=S0u,med_excess_over_bg_nJy=float(np.median(vals)-bg) if vals.size else np.nan,
        p90_excess_nJy=float(np.percentile(vals,90)-bg) if vals.size else np.nan,
        frac_gt_bg_plus_2S0=float((vals>bg+2*S0u).mean()) if vals.size else np.nan,
        frac_gt_bg_plus_S0=float((vals>bg+S0u).mean()) if vals.size else np.nan))
Q=pd.DataFrame(rows).sort_values(["host","kind","disc_id"])
Q.to_csv("work/muse_tidalhosts/results/quant_summary.csv",index=False)
print(Q.to_string(index=False))
print("\nHost vs control totals:")
for h,g in Q.groupby("host"):
    print(h,"hosts tidal",g[g.kind=="host"].tidal_recorded.sum(),"controls tidal",g[g.kind=="control"].tidal_recorded.sum(),
          "host covarea",g[g.kind=="host"].covered_arcmin2.sum(),"ctrl covarea",round(g[g.kind=="control"].covered_arcmin2.sum(),1))
# Injection recovery: agent visual judgement on crop pairs (orig vs INJ) 2026-12-12 continuation.
rec=[
 ("NGC3213_CTRL1",25.5,"recovered","arc segment visible as dark curved band in INJ crop where covered; midpoint partly in black tile/uncovered area"),
 ("NGC3213_CTRL1",26.5,"marginal","faint diagonal streak barely visible in INJ crop; not confidently identifiable at full-disc scale"),
 ("NGC3213_CTRL1",27.5,"not_recovered","no arc identifiable in INJ crop"),
 ("NGC3213_CTRL1",28.5,"not_recovered","no arc identifiable in INJ crop"),
 ("PGC028923_CTRL1",25.5,"not_testable","injection midpoint lies in coverage gap (white); only a tiny segment at crop corner is covered, arc not identifiable"),
 ("PGC028923_CTRL1",26.5,"not_recovered","no arc identifiable in INJ crop"),
 ("PGC028923_CTRL1",27.5,"not_recovered","no arc identifiable in INJ crop"),
 ("PGC028923_CTRL1",28.5,"not_recovered","no arc identifiable in INJ crop"),
]
R=pd.DataFrame(rec,columns=["disc_id","mu","recovery","notes"])
R.to_csv("work/muse_tidalhosts/results/inject_recovery.csv",index=False)
print(R.to_string(index=False))
