import os
for _k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_k]="1"
import numpy as np, pandas as pd
OUT="work/muse_wdseq/results"
heads=[]
def add(name,txt):
    heads.append(f"### {name}\n{txt}\n")
cnt=pd.read_csv(f"{OUT}/counts_by_tier.csv")
cnt["mean_shift_ctrl"]=(cnt.shift_p07+cnt.shift_m07)/2
cnt["excess_z"]=(cnt.real-cnt.mean_shift_ctrl)/np.sqrt(cnt.real+cnt.mean_shift_ctrl)
cnt["ratio_vs_meanctrl"]=cnt.real/cnt.mean_shift_ctrl
cnt["tier_excess_pass"]=(cnt.excess_z>=3)&(cnt.ratio_vs_meanctrl>=1.5)
add("counts_by_tier.csv",cnt.to_csv(index=False))
add("cutflow.csv",pd.read_csv(f"{OUT}/cutflow.csv").to_csv(index=False))
add("inventory.txt",open(f"{OUT}/inventory.txt").read())
for prog in (1062,1084):
    px=pd.read_csv(f"{OUT}/pixel_{prog}.csv")
    cols=["prog","ra","dec","sample_kind","m_f158","C1","tier","master_rid","master_sep","exp","det","status","l4_dmag_vs_parent","l4_image_flags","growth","growth_stars_median","growth_ratio_to_stars","centroid_off_px","latent_frac_of_pixel_f4","pixel_f4"]
    cols=[c for c in cols if c in px.columns]
    add(f"pixel_{prog}.csv",px[cols].to_csv(index=False))
    sk=pd.read_csv(f"{OUT}/skydex_{prog}.csv")
    add(f"skydex_tierA_counts_{prog}.csv (finding_id,n_rows; distinct queries in summary.txt)",sk.finding_id.value_counts().rename_axis("finding_id").reset_index(name="n_rows").to_csv(index=False))
add("simbad_pixel_sample.csv",pd.read_csv(f"{OUT}/simbad_pixel_sample.csv").to_csv(index=False))
add("simbad_log.txt",open(f"{OUT}/simbad_log.txt").read())
add("pm_edfs_compare.csv",pd.read_csv(f"{OUT}/pm_edfs_compare.csv").to_csv(index=False))
add("summary.txt",open(f"{OUT}/summary.txt").read())
txt="\n".join(heads)
os.makedirs("skydex/muse_wdseq/roman-commissioning-wd-sequence-cmd-search-limits",exist_ok=True)
open("skydex/muse_wdseq/roman-commissioning-wd-sequence-cmd-search-limits/tables.txt","w").write(txt)
print("tables bytes",len(txt))
