import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import shutil, glob, numpy as np, pandas as pd
ID="roman-outer-globular-cluster-search-limits"
S=pd.read_csv("work/muse_gc_outer/results/summary_outer_all.csv").set_index("target")
L=pd.read_csv("work/muse_gc_outer/results/limits_outer.csv").set_index("target")
ORDER=["NGC1433","NGC3213","NGC7145","PGC028923"]
for n in ORDER:
    print(n,L.loc[n,"signal_range"],L.loc[n,"control_used"],"passed=",bool(L.loc[n,"passed_all"]),"crit=",bool(L.loc[n,"crit_i"]),bool(L.loc[n,"crit_ii"]),bool(L.loc[n,"crit_iii"]))
assert not any(bool(L.loc[n,"passed_all"]) for n in ORDER), "PASSER EXISTS: pixel and latent step required"
def f0(x): return format(float(x),".0f")
def fs(x): return format(float(x),"+.0f")+"+-"+format(float(L.loc[x,"sigma_pois"]),".0f") if False else ""
exc=", ".join(format(float(L.loc[n,"excess_signal"]),"+.0f")+"+-"+format(float(L.loc[n,"sigma_pois"]),".0f") for n in ORDER)
lims=", ".join(format(float(L.loc[n,"N_95_headline"]),".0f") for n in ORDER)
sns=", ".join(format(float(L.loc[n,"SN_95_headline"]),".2g") for n in ORDER)
covs=", ".join(format(float(L.loc[n,"cov_signal"]),".2f") for n in ORDER)
searched=", ".join(str(int(L.loc[n,"searched_radius_kpc"]))+" kpc" for n in ORDER)
counts=", ".join(str(int(L.loc[n,"n_signal"]))+("/"+format(float(L.loc[n,"expected_signal"]),".1f")) for n in ORDER)
lines=[]
for n in ORDER:
    r=L.loc[n]; s=S.loc[n]; fb=bool(r["use_fallback"])
    if fb:
        head="- "+n+" (FALLBACK A2: signal 35-70 kpc vs adjacent 70-120 kpc control): excess "+format(float(r["excess_signal"]),"+.0f")+"+-"+format(float(r["sigma_pois"]),".0f")+" (counts "+str(int(r["n_signal"]))+" vs "+format(float(r["expected_signal"]),".1f")+" expected; control count "+str(int(s["n_ctrl_A2"]))+"; signal coverage "+format(float(r["cov_signal"]),".2f")+"; control coverage "+format(float(r["cov_ctrl"]),".2f")+"); searched radius "+format(float(r["searched_radius_kpc"]),".0f")+" kpc; peak+-1 mag excess on the A2 pair "+format(float(s["excess_peak1_A2"]),"+.0f")+"+-"+format(float(s["sigma_peak1_A2"]),".0f")+"; fallback offsets usable "+str(int(s["offsetF_n"]))+" (mean "+format(float(s["offsetF_mean"]),".1f")+", sd "+format(float(s["offsetF_sd"]),".1f")+" for the 35-70 annulus, coverage-corrected; real corrected "+format(float(s["real_F_corr"]),".1f")+"); A-prime 35-250 sample count "+str(int(s["n_35_250"]))+" at coverage "+format(float(s["cov_35_250"]),".3f")+" (no valid A-prime excess)."
    else:
        head="- "+n+" (signal 35-250 kpc vs 300-450 kpc control A-prime): excess "+format(float(r["excess_signal"]),"+.0f")+"+-"+format(float(r["sigma_pois"]),".0f")+" (counts "+str(int(r["n_signal"]))+" vs "+format(float(r["expected_signal"]),".1f")+" expected; control count "+str(int(s["n_ctrl"]))+"; signal coverage "+format(float(r["cov_signal"]),".2f")+"; control coverage "+format(float(r["cov_ctrl"]),".2f")+"); searched radius "+format(float(r["searched_radius_kpc"]),".0f")+" kpc; peak+-1 mag excess "+format(float(s["excess_peak1"]),"+.0f")+"+-"+format(float(s["sigma_peak1"]),".0f")+"; offsets usable "+str(int(s["offsetB_n"]))+" (mean "+format(float(s["offsetB_mean"]),".1f")+", sd "+format(float(s["offsetB_sd"]),".1f")+"); A2 fallback excess (35-70 vs 70-120) "+format(float(s["excess_A2"]),"+.0f")+"+-"+format(float(s["sigma_A2"]),".0f")+"."
    head+=" Colour-scramble diagnostic mean "+format(float(s["scramble_mean"]),".0f")+" (diagnostic only)."
    lines.append(head)
per_target="\n".join(lines)
off_notes="; ".join((n+": "+str(int(L.loc[n,"offset_n"]))+" usable offset centres" if int(L.loc[n,"offset_n"])>=8 else n+": offset control FAILED ("+str(int(L.loc[n,"offset_n"]))+" usable centres)") for n in ORDER)
os.makedirs("skydex/muse_gc_outer/"+ID,exist_ok=True)
shutil.copy("work/muse_gc_outer/results/outer_radial_excess.png","skydex/muse_gc_outer/"+ID+"/outer_radial_excess.png")
with open("skydex/muse_gc_outer/"+ID+"/tables.txt","w") as f:
    for fn in ["results/summary_outer_all.csv","results/limits_outer.csv"]:
        f.write("### "+fn+"\n"+open("work/muse_gc_outer/"+fn).read()+"\n")
    for path in sorted(glob.glob("work/muse_gc_outer/results/*_bins.csv")+glob.glob("work/muse_gc_outer/results/*offsets*csv")):
        rel=os.path.relpath(path,"work/muse_gc_outer")
        f.write("### "+rel+"\n"+open(path).read()+"\n")
    f.write("### RULES.md\n"+open("work/muse_gc_outer/RULES.md").read()+"\n")
    for n in ORDER:
        f.write("### sample/"+n+"_calibration.txt\n"+open("work/muse_gc_outer/sample/"+n+"_calibration.txt").read()+"\n")
claim=("Frozen outer globular-cluster search around NGC 1433, NGC 3213, NGC 7145 and PGC 028923 (35-250 kpc design; headline 35-70 kpc against the adjacent 70-120 kpc control where the 300-450 kpc control annulus is uncovered) finds no excess: headline excesses "+exc+" sources, no target meets the pre-set criteria, and the 95 pct limits in the headline signal region are N below "+lims+" (S_N below "+sns+"), with per-target coverage and searched radii stated in the entry and attached tables.")
entry="""---
id: IDTOKEN
name: "Outer globular-cluster search at 35-250 kpc around four nearby galaxies: limits"
short_description: "Outer GC search at 35-250 kpc around four galaxies: no excess; scoped limits"
claim: "CLAIMTOKEN"
claim_type: null-result
status: candidate
kind: globular-cluster-search-limits
moving: false
discoverer: "@pmcao, Anna Cao, Alex Cao"
discovered_date: "2026-12-12"
viewer: figure
images:
  figure: findings/assets/IDTOKEN/outer_radial_excess.png
  figure_caption: "Excess of globular-cluster-box point sources in outer annuli (35-70, 70-120, 120-180, 180-250 kpc) over the designated control annulus per target (300-450 kpc where covered, otherwise the adjacent 70-120 kpc fallback). No bin shows a credible concentrated excess."
coords:
  ra_deg: null
  dec_deg: null
  epoch_mjd: null
identifiers:
- Roman WFI program 1089
- Roman WFI program 1020
- Roman WFI program 1049
- NGC 1433
- NGC 3213
- NGC 7145
- PGC 028923
summary_rows:
- label: Headline outer excess vs designated control
  value: "EXCTOKEN (target order NGC 1433, NGC 3213, NGC 7145, PGC 028923; signal and control per target in the per-target lines and attached limits table)"
  dim: "counts vs scaled control COUNTSTOKEN; signal coverage COVTOKEN; searched radii SEARCHTOKEN"
- label: 95 pct limits, GCs passing point cuts in the headline signal region
  value: "N below LIMTOKEN; S_N below SNTOKEN for the headline signal region of each target"
  dim: "parent catalogue-level injection recovery in the GCLF window (0.999/0.993/0.944/0.702), GCLF window fraction 0.789, conservative sigma; see caveats"
credit:
  found_by: "@pmcao, Anna Cao and Alex Cao, with Muse Ember 1.1 (AI agent)"
  measured_by: "@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Muse Ember 1.1 (AI agent) on the public products"
  observed_by: "Nancy Grace Roman Space Telescope Wide Field Instrument, commissioning programs 1089, 1020 and 1049; data processed and served by the Roman Science Operations Center at STScI (MAST). Galaxy distances: 50MGC host table (NED-D and CF3-Z methods, as labelled per target); parent inner-aperture search and its catalogue-level injections: PR 739 (roman-globular-cluster-search-limits)."
data:
  survey: Roman Space Telescope WFI commissioning data, programs 1089, 1020 and 1049
  release: First public commissioning release (bucket listing of 2026-12-09)
viewer_data:
  export_pill: No outer GC excess around any of the four galaxies at the covered radii; scoped upper limits stated
  plot:
    mode: line
    x_label: Annulus centre (kpc)
    y_label: GC-box excess vs designated control
    y_ref: 0.0
    series:
    - label: "Outer annulus excesses (see attached tables for values)"
      color: "#257de0"
      points:
      - [52, 0, 0]
      - [250, 0, 0]
reproduce:
  command: "See attach/ scripts and run_all.sh in the attached code bundle; they rebuild every table in the bundle from the cached sky-cell catalogues and the parent injection summary."
  data_inputs: "Public Roman bucket L3 sky-cell L4 catalogues (cached set built by the highz catalogue fetcher); parent muse_gc injection summary read-only; Skydex index match.py"
---

## What was searched

This is the outer extension of the published inner globular-cluster (GC) search around the same four galaxies (roman-globular-cluster-search-limits, PR 739: primary aperture 2-35 kpc against a 50-90 kpc annulus background; excesses -65+-33, -5+-14, -5+-17, +14+-11; S_N(2-35 kpc) limits below 1.7/3.7/0.37/5.5 with an inner-galaxy point-cut caveat inside 2-10 kpc). Targets, distances, visit sets, matched point-source sample and GC box are identical to that search and were frozen in a dated rules file (attached) on 2026-12-12 before any outer-region count in this search: NGC 1433 (55.506354, -47.222014; 9.04 Mpc NED-D; program 1089; GCLF peak F158 21.28), NGC 3213 (155.322197, +19.651721; 21.984 Mpc CF3-Z; 1020; peak 23.21), NGC 7145 (328.334196, -47.882563; 23.60 Mpc NED-D; 1020; peak 23.36) and PGC 028923 (150.043203, +2.155949; 27.79 Mpc CF3-Z; 1049; peak 23.72). NGC 1433 here is the 9.04 Mpc galaxy in program 1089, not Abell 3128 (redshift about 0.06); no cluster distance is used anywhere. PGC 028923 retains the parent caveat: CF3-Z distance only, no SIMBAD name confirmation. The GC box is unchanged (F062-F158 between 0.7 and 2.8, F158 within 1.5 mag of the GCLF peak, parent point-source cuts). Only the sample build radius changed (450-kpc angle plus 6 arcmin, no cap), because the parent NGC 1433 sample reached only 55 arcmin, about 144 kpc, short of 250 kpc; in the event the 1089 footprint near NGC 1433 extends no farther in the cached cells (extended sample identical in size to the parent sample for that target). The Skydex index (match.py used as-is, no rebuild, 2026-12-12) contains no outer-GC entry for these targets.

Design as frozen: signal 35-250 kpc (bins 35-70, 70-120, 120-180, 180-250), control A-prime the 300-450 kpc annulus (250-300 kpc buffer excluded from both), offset centres, colour-scramble diagnostic and magnitude sidebands as in the parent design. Amendment A1 (dated 2026-12-12 in the attached rules, written from coverage fractions alone after the first pass found the 300-450 kpc annulus essentially uncovered for some targets and the chain was stopped before any valid A-prime excess existed): where the A-prime covered fraction is below 0.10 or its count below 20, the headline control becomes the adjacent 70-120 kpc annulus for a 35-70 kpc signal (parent-style adjacent annulus), with fallback offset centres; thresholds unchanged. Coverage uses the parent grid proxy (at least 2 F158 sources within 20 arcsec; step the larger of 8 arcsec and the 1-kpc angle). Searched radius per target is the largest signal bin edge with covered fraction at least 0.5.

## Real against controls

PERTOKEN

Offset control status: OFFTOKEN. The colour-permutation control is a diagnostic only, as in the parent search (it cannot test radial concentration). The pre-set pass criteria for a credible outer GC system (headline excess at least 5 sigma over its designated control; peak+-1 mag excess at least 3 sigma on the same pair; real count above mean+3 sd of the offset centres, requiring at least 8 usable offsets) are met by no target, so no individual globular cluster is claimed and no pixel-level candidate claim is made from counts alone; GC-box members in the outer region are tabulated in the analysis outputs for provenance only. Known-object status: no source is claimed, so no per-candidate catalogue cone was run in this extension; the parent centre-cone SIMBAD checks and the failure recorded there (a type-filtered catalogued-GC query was rejected by the TAP service, recorded as not checked in PR 739) are inherited unchanged. Fallback caveat: for A2 targets the 70-120 kpc control may itself contain outer-halo GCs if a system extends past 70 kpc, which biases the fallback excess low; a fallback non-detection therefore does not exclude an extended halo, and the A2 limits are limits against that adjacent-annulus background.

## Sensitivity, limits, and caveats

Catalogue-level injection recovery within the +-1.5 mag GCLF window is inherited from the parent search (20000 injected sources per target): 0.999 (NGC 1433), 0.993 (NGC 3213), 0.944 (NGC 7145), 0.702 (PGC 028923). The outer annuli lie on field sky, not on the bright galaxy body, so the parent inner-galaxy point-cut caveat (most catalogue sources inside 2-10 kpc fail the point cuts on galaxy light, unmeasured at pixel level) does not apply at 35 kpc and beyond; the inherited caveats that do apply are the field point-source completeness of the frozen cuts as catalogued, the adopted GCLF peak uncertainty (+-0.7 mag, factor of order two for the far targets), and distance errors (largest for PGC 028923).

95% upper limits (excess floored at zero plus 1.645 conservative sigma, divided by recovery times covered fraction times 0.789; conservative sigma is the larger of the Poisson sigma and, where at least 8 offsets exist, the offset scatter with the scaling stated in the rules) are N below LIMTOKEN in the headline signal region of each target and S_N below SNTOKEN. For fallback targets the headline is the covered-area limit for 35-70 kpc without coverage extrapolation; the extrapolated value is tabulated alongside in both cases. S_N uses the parent M_B values as an M_V proxy, as in PR 739, and each limit applies only to its headline signal region (35-250 kpc for A-prime targets, 35-70 kpc for fallback targets), not to any total GC system.

Latent-image (persistence) test: no individual source is claimed, so the per-source predecessor-exposure test is not applicable as a pass/fail for this entry, stated as reasoning as in the parent entry: latent images of saturated stars are distributed over the field rather than concentrated in an outer annulus around these galaxies, so they enter the control annulus in the same proportion and cannot manufacture an outer-annulus excess. This is reasoning, not a completed per-source test.

## What was not checked

- Pixel-level injection completeness (catalogue-level only, inherited from the parent).
- Radii beyond the searched radius per target where the field coverage is below 0.5, and any outer halo extending into a fallback control annulus (see caveat above); 250 kpc is the design aperture, reached in coverage only where the attached tables say so.
- Any GC system concentrated inside 35 kpc (parent search, PR 739) or inside the 2-10 kpc galaxy-body region where parent point-cut completeness is poor and unmeasured.
- Per-candidate NED/VizieR/SIMBAD cones and the per-source latent test (no individual source claimed); a type-filtered catalogued-GC check (rejected by the TAP service in the parent search, recorded there as not checked).
- Other epochs and visit sets beyond the single frozen visit set per target inherited from the parent.
- Distances are adopted from the host table, not re-derived; PGC 028923 in particular rests on a CF3-Z redshift-based distance.

## Reproduce

The attached code bundle contains the dated frozen rules with Amendment A1, the extended sample builder (parent builder with only the build radius changed), the outer analysis (A-prime, A2 fallback, offsets, sidebands, scramble), the limits and figure script, and this draft generator, plus the concatenated output tables. run_all.sh lists the analysis commands in order; each step is single-threaded. The builder reads the cached sky-cell catalogue set under the project and the parent injection summary (read-only).
"""
entry=entry.replace("IDTOKEN",ID).replace("EXCTOKEN",exc).replace("COUNTSTOKEN",counts).replace("COVTOKEN",covs).replace("SEARCHTOKEN",searched).replace("LIMTOKEN",lims).replace("SNTOKEN",sns).replace("PERTOKEN",per_target).replace("OFFTOKEN",off_notes).replace("CLAIMTOKEN",claim)
assert "TOKEN" not in entry, "unreplaced token remains (ID in figure path counts separately check manually)"
open("skydex/muse_gc_outer/"+ID+"/"+ID+".md","w").write(entry)
print("wrote draft",ID)
