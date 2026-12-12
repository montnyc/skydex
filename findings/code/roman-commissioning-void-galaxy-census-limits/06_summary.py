import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
"""Aggregate census + controls + pixel + checks into summary.txt. usage: 06_summary.py"""
import json, warnings
warnings.simplefilter("ignore")
import numpy as np, pandas as pd
lines=[]
lines.append("muse_voids summary (RULES frozen 2026-12-12 before density maps computed)")
lines.append("2D projected underdensities ONLY: most sources have no redshift; not 3D voids.")
for prog in ["1049","1062","1084"]:
    s=json.load(open(f"work/muse_voids/census_{prog}.json"))
    c=json.load(open(f"work/muse_voids/controls_{prog}.json"))
    f=s["full"]; b=s["brightlim"]
    lines.append("")
    lines.append("== %s: parent %d eligible centres %d/%d R=4 arcmin thr=0.60xmedian"%(prog,s["n_parent"],s["eligible"],s["total_centres"]))
    lines.append("full m<=24: Nmed=%.1f (+/-%.1f boot) void centres=%d frac=%.4f regions>=5cells=%d void galaxies union=%d median m=%s"%(
        f["Nmed"],f["Nmed_boot_sd"],f["n_void"],f["void_frac_eligible"],len(f["regions"]),f["mag"]["n"],f["mag"].get("median_m")))
    lines.append("bright m<=22: nsub=%d Nmed=%.1f void centres=%d frac=%.4f regions=%d void galaxies=%d"%(
        b["n_sub"],b["Nmed"],b["n_void"],b["void_frac_eligible"],len(b["regions"]),b["mag"]["n"]))
    lines.append("controls: real voidfrac=%.4f uniform=%.4f+/-%.4f stratified=%.4f+/-%.4f"%(
        c["real"]["void_frac"],c["uniform"]["void_frac_mean"],c["uniform"]["void_frac_sd"],
        c["stratified"]["void_frac_mean"],c["stratified"]["void_frac_sd"]))
    ra=c["random_apertures"]
    lines.append("random apertures: mean count per aperture %.1f+/-%.1f vs void apertures mean %s eligible median %.1f"%(
        ra["mean_count_mean"],ra["mean_count_sd"],ra["void_mean_count"],ra["eligible_median"]))
    ms=c["mag_shuffle"]
    if ms.get("n_void_gal",0):
        lines.append("magnitude shuffle: void median m %.3f vs shuffled %.3f+/-%.3f"%(
            ms["median_m_void"],ms["shuffled_median_mean"],ms["shuffled_median_sd"]))
    for rgn in f["regions"]:
        lines.append(" region %s cells=%d centre=(%.5f,%.5f) meanratio=%.3f minratio=%.3f uniongal=%d"%(
            rgn["region_id"],rgn["n_cells"],rgn["centre_ra"],rgn["centre_dec"],rgn["mean_ratio"],rgn["min_ratio"],rgn["n_gal_union"]))
    lines.append("colour (sample2 match): %s"%(s.get("colour",{}),))
try:
    P=pd.read_csv("work/muse_voids/highlighted_checked.csv")
    lines.append("")
    lines.append("Highlighted (5 brightest void galaxies per field):")
    for r in P.itertuples():
        lines.append("%s prog=%s ra=%.6f dec=%.6f m158=%.2f pixel_pass=%s simbad=%s desi=%s"%(
            r.code,r.prog,r.ra,r.dec,r.m158,r.pixel_pass,r.simbad_10as,r.desi_2as))
except Exception as e:
    lines.append("highlighted table unavailable: %s"%(e,))
txt="\n".join(lines)+"\n"
open("work/muse_voids/summary.txt","w").write(txt)
print(txt)
