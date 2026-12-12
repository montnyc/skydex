"""Concatenate the small result tables into one text file for staging
(### <name> headers), per AGENTS_COMMON.md file-count guidance.
Reads work/muse_bluecompact/{funnel,calib,locus,pixel_verdicts_all,known_matches,epochs_summary}.csv if present.
Writes work/muse_bluecompact/tables_bundle.txt (also copied into the draft dir by the entry generator).
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import glob
W = "work/muse_bluecompact"
names = ["funnel.csv", "calib.json", "locus.csv", "nearmiss.csv", "pixel_verdicts.csv", "pixel_verdicts2.csv", "visual_verdicts.csv", "known_matches.csv", "epochs_summary.csv", "desi_pfac_matches.csv", "skydex_matches.txt", "candidates.csv", "point_tier.csv"]
out = []
for nm in names:
    p = f"{W}/{nm}"
    if os.path.exists(p):
        out.append(f"### {nm}\n" + open(p).read().rstrip() + "\n")
open(f"{W}/tables_bundle.txt", "w").write("\n".join(out))
print("bundle bytes", sum(len(x) for x in out), "files", [n for n in names if os.path.exists(f'{W}/{n}')])
