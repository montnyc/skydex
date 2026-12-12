import os
for _k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_k]="1"
import pandas as pd, numpy as np
ed=pd.read_csv("work/pm/edfs1062/products/edfs_candidates.csv")
print(ed.cls.value_counts(dropna=False).to_dict())
ed["C1"]=ed.F062-ed.F158; ed["C2"]=ed.F106-ed.F158
ed["inbox_1062"]=(ed.C1>=-2.0)&(ed.C1<=0.30)&(ed.C2<=0.10)
cols=["name","ra_roman","dec_roman","cls","F158","C1","C2","inbox_1062"]
print(ed[cols].to_string(index=False))
ed[cols].to_csv("work/muse_wdseq/results/pm_edfs_compare.csv",index=False)
print("WDclass rows inbox:", int(ed[ed.cls.astype(str).str.contains("white-dwarf|white dwarf",case=False,na=False)].inbox_1062.sum()), "of", int(ed.cls.astype(str).str.contains("white-dwarf|white dwarf",case=False,na=False).sum()))
