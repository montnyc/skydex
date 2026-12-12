import os
for _k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_k]="1"
import pyarrow.parquet as pq, pandas as pd, collections, glob, json
out=[]
def say(s):
    print(s,flush=True); out.append(str(s))
say("DATE inventory run (see file mtime)")
for prog in (1062,1084,1061):
    p=f"data/index/exposures_{prog}.csv"
    if os.path.exists(p):
        d=pd.read_csv(p)
        say(f"PROGRAM {prog} exposures_csv rows={len(d)} filters={d.filt.value_counts().to_dict()} dates={sorted(d.start.astype(str).str[:10].unique())[:20]} quality={d.quality.value_counts().to_dict() if 'quality' in d else '?'}")
    else:
        say(f"PROGRAM {prog} exposures_csv MISSING")
for pat in ["work/highz/master/1062_*.parquet","work/highz/master/1084_*.parquet","work/highz/master/1061_*.parquet",
            "work/pm/edfs1062/roman_master.parquet","work/ucd/p1084_p00/master.parquet","work/pm/cosmos/roman_master.parquet"]:
    for fn in sorted(glob.glob(pat)):
        try:
            m=pq.ParquetFile(fn); names=m.schema_arrow.names
            filts=sorted(set(n.split("_",1)[1] for n in names if n.startswith("psf_") or n.startswith("mag_") or n.startswith("f_")))
            say(f"MASTER {fn} rows={m.metadata.num_rows} filters_from_cols={filts} ncols={len(names)}")
            say(" cols_sample="+",".join(names[:80]))
        except Exception as e:
            say(f"MASTER {fn} ERR {e}")
# keys.tsv L4 counts (grep-like scan is expensive; use counts from exposures instead, plus mention keys file)
say("NOTE L4 per-exposure parquet counts = exposures_csv rows x detectors on disk in bucket; inventory via exposures indexes above. keys.tsv exists check:")
say(f" keys.tsv exists={os.path.exists('data/index/keys.tsv')}")
open("work/muse_wdseq/results/inventory.txt","w").write("\n".join(out)+"\n")
