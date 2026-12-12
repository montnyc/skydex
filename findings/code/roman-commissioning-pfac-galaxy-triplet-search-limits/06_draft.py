import os, json, shutil
import numpy as np, pandas as pd
ID="roman-commissioning-pfac-galaxy-triplet-search-limits"
SRC=f"skydex/muse_triplets/{ID}"; ATT=os.path.join(SRC,"attach"); os.makedirs(ATT,exist_ok=True)
for f in ["montage40.webp","fig_real_vs_C1.webp","zoom_edge.webp"]:
    p=f"work/muse_triplets/figs/{f}"
    if os.path.exists(p): shutil.copy(p, os.path.join(SRC,f))
res=json.load(open('work/muse_triplets/triplet_summary.json')); p=res['P21']; p22=res['P22']
S=pd.read_csv('work/muse_triplets/system_verdicts.csv') if os.path.exists('work/muse_triplets/system_verdicts.csv') else pd.DataFrame()
npass=int((S.verdict=='PASS-TRIPLE').sum()) if len(S) else 0
nfail=int((S.verdict=='FAIL-ARTEFACT').sum()) if len(S) else 0
nsplit=int((S.verdict=='FAIL-SPLIT').sum()) if len(S) else 0
namb=int((S.verdict=='AMBIGUOUS').sum()) if len(S) else 0
nchecked=len(S)
# catalogue summary
chk=""
n_simbad=0; n_members=0; group_triples=[]
if os.path.exists('work/muse_triplets/pixel_verdicts_checked.csv'):
    V=pd.read_csv('work/muse_triplets/pixel_verdicts_checked.csv')
    U=V.drop_duplicates('sid'); n_members=len(U)
    n_simbad=int(U.simbad_10as.astype(str).str.contains('main_id').sum())
    if 'triple_known_group_suspect' in V.columns:
        group_triples=[int(x) for x in V[V.triple_known_group_suspect].sysidx.unique().tolist()]
    chk=f"SIMBAD matched {n_simbad} of {n_members} unique checked members; known-group-suspect triples: {group_triples if group_triples else 'none'}."
    # example matched member lines
    matched=U[U.simbad_10as.astype(str).str.contains('main_id')]
    ex="; ".join(f"sid {int(r.sid)}: {str(r.simbad_10as)[:180]}" for r in matched.itertuples()) if len(matched) else "no SIMBAD counterparts within 10 arcsec for checked members"
else:
    chk="catalogue checks not completed at draft time (see attached log)."
    ex=""
for fn in ["grid_vs_C1.csv","system_verdicts.csv","pixel_verdicts_checked.csv","summary.txt","simbad_log.txt","verify.csv"]:
    src=f"work/muse_triplets/{fn}"
    if os.path.exists(src): shutil.copy(src, os.path.join(ATT,fn))
for fn in ["grid_real_P21.csv","grid_real_P22.csv"]:
    src=f"work/muse_triplets/{fn}"
    if os.path.exists(src): shutil.copy(src, os.path.join(ATT,fn))
shutil.copy("work/muse_triplets/RULES.md", os.path.join(ATT,"RULES.md"))
with open(os.path.join(ATT,"minor_tables.txt"),"w") as fh:
    fh.write("### skydex_matches.csv (match.py 10 arcsec cones, existing index)\n")
    try: fh.write(open("work/muse_triplets/skydex_matches.csv").read())
    except Exception: fh.write("(none)\n")
    fh.write("\n### pixel_ranked_subset.csv\n")
    try: fh.write(open("work/muse_triplets/pixel_ranked_subset.csv").read())
    except Exception: fh.write("(none)\n")
for s in ["01_verify.py","02_triplets.py","03_pixel.py","03b_zoom.py","03c_verdicts.py","04_summary.py","05_checks.py","06_draft.py","07_figs.py","30_stage.py","photlib.py","run_all.sh"]:
    shutil.copy(f"code/muse_triplets/{s}", os.path.join(ATT,s))
att=sorted(os.listdir(ATT))
repro="".join(f"  - path: findings/code/{ID}/{f}\n    label: attached file {f}\n" for f in att)
G=pd.read_csv('work/muse_triplets/grid_vs_C1.csv'); g=G[(G.tier=='P21')&(G.dz.isin(['0-1Ut','1-2Ut']))].groupby('max_theta',sort=False)[['real','C1_mean']].sum()
order=['1.5-5','5-10','10-20','20-40']; lo=[1.5,5,10,20]
try:
    pts_real=",".join(f"[{lo[i]},{int(g.loc[o,'real'])}]" for i,o in enumerate(order))
    pts_c1=",".join(f"[{lo[i]},{float(g.loc[o,'C1_mean']):.1f}]" for i,o in enumerate(order))
except Exception:
    pts_real="[1.5,0]"; pts_c1="[1.5,0.0]"
excess=p['primary_triples']-p['C1_primary_mean']
sigma=(excess/p['C1_primary_sd'] if p['C1_primary_sd'] else 0.0)
ul95=max(0.0,excess)+1.645*np.sqrt(max(p['primary_triples'],1)+p['C1_primary_sd']**2)
maxcell=G[(G.tier=='P21')].sort_values('sigma_C1',ascending=False).iloc[0] if len(G) else None
md=f"""---
id: {ID}
name: 'Roman PFAC (program 1084): photo-z-consistent compact galaxy triplet search and its limits'
short_description: 'PFAC compact-triplet census with wave-3 photo-z: no excess over randomised-z controls; limits only'
claim: 'A statistical census of compact projected galaxy triplets in the PFAC field (program 1084) using the wave-3 colour photo-z values finds no excess of photo-z-consistent triplets over randomised-redshift controls. In the validated bright tier (F158<=21, z_phot 0.06-0.49, non-outlier colours; {p['Nraw']} raw sources, {p['Ndedup']} after collapsing <0.5 arcsec duplicate detections) the frozen primary definition (three distinct galaxies with every pairwise separation 1.5-20 arcsec, every pairwise projected separation <=100 kpc at the pair mean photo-z, and every pairwise |dz| <= 2x0.086x(1+z)) gives {p['primary_triples']} triples against {p['C1_primary_mean']:.1f}+/-{p['C1_primary_sd']:.1f} expected when photo-z values are permuted among the same positions (200 permutations), i.e. an excess of {excess:.1f} triples ({sigma:.1f} sigma). The randomised-z control preserves the spatial clustering exactly, so chance triplets assembled from clustered pairs are the background it measures; displaced-position controls give {p['C2a_primary_mean']:.1f} because they also destroy ordinary clustering. Pixel checks of the {nchecked} smallest-separation primary triples (ranked by maximum pairwise separation) find {npass} with three distinct galaxies at the catalogue positions, {nfail} artefacts, {nsplit} splits and {namb} ambiguous (see attached verdicts for the per-triple split), but distinct projected triples with similar photo-z occur at the randomised-z rate, so no individual triple is claimed here as a physical triplet and no spectroscopic confirmation exists for any of them.'
claim_type: null-result
status: candidate
kind: galaxy-triplet-search-limits
moving: false
discoverer: 'Muse Ember 1.1 (AI agent)'
discovered_date: '2026-12-12'
viewer: data-plot
images:
  cutout: null
  cutouts:
  - src: findings/assets/{ID}/montage40.webp
    label: 'L3 F158 (left) and F106 (right) stamps for the pixel-checked primary triples ranked by maximum pairwise separation (red crosses = catalogue positions, sid labels); cross-cell members are quant-checked in their own cell'
  - src: findings/assets/{ID}/zoom_edge.webp
    label: 'Own-cell 71px zoom stamps for members outside the capped panel or in another cell (red cross = catalogue position, quoted offset in px): centred galaxies confirm the panel-truncated members, except the offset-fail members in the AMBIGUOUS triples'
  crosshair: false
  fov_arcsec: 30
  scale_label: 'Montage panels are per-triple F158/F106 stamps of varying half-width (see attached verdicts)'
  figure: findings/assets/{ID}/fig_real_vs_C1.webp
  figure_caption: 'Real triplet counts (blue) versus randomised-z control means (orange) by maximum-separation bin, P21 tier, dz range<=2Ut: the randomised-z control (same positions, permuted photo-z) matches the real counts.'
coords:
  ra_deg: null
  dec_deg: null
  epoch_mjd: null
identifiers:
- Roman WFI program 1084
- DESI DR1 (via wave-3 photo-z training)
summary_rows:
- label: Photo-z input (wave-3, reused read-only)
  value: '54,088 extended sources; held-out NMAD 0.086, slope 0.24 (z 0.06-0.49)'
  dim: 'kNN colour estimator trained/tested on DESI in PFAC; valid only inside the training range and, for triplet matching, only in the bright tier below'
- label: Primary triplet sample P21 (deduplicated)
  value: '{p['Nraw']} raw -> {p['Ndedup']} deduplicated sources'
  dim: 'z_phot [0.06,0.49], m_F158<=21, ncol>=3, not a colour outlier; <0.5 arcsec duplicate detections collapsed (PR 819 amendment A2); secondary tier m<=22: {p22['Nraw']} raw -> {p22['Ndedup']} deduplicated'
- label: Primary triples, real vs randomised-z
  value: '{p['primary_triples']} real vs {p['C1_primary_mean']:.1f} +/- {p['C1_primary_sd']:.1f} randomised (excess {excess:.1f})'
  dim: 'all 3 pairwise edges 1.5-20 arcsec, r_proj<=100 kpc, |dz|<=2x0.086x(1+z_pair); displaced control {p['C2a_primary_mean']:.1f} +/- {p['C2a_primary_sd']:.1f} also destroys clustering'
- label: Photo-z scatter sensitivity
  value: 'perturbed primary count {p.get("C3_sigma0.086_mean",0):.1f} +/- {p.get("C3_sigma0.086_sd",0):.1f} (sigma=0.086)'
  dim: 'adding Gaussian scatter of the held-out NMAD to each z_phot; approximate 95% upper bound on excess ~{ul95:.0f} triples'
- label: Pixel-checked triples
  value: '{nchecked} ranked triples: {npass} PASS-TRIPLE, {nfail} FAIL-ARTEFACT, {nsplit} FAIL-SPLIT, {namb} AMBIGUOUS'
  dim: 'PASS means three distinct galaxies at the crosses, not a common redshift; the randomised-z result shows such triples arise at the chance rate'
credit:
  observed_by: 'Nancy Grace Roman Space Telescope Wide Field Instrument, commissioning program 1084 (PFAC deep field); data processed by the Roman Science Operations Center at STScI (MAST). DESI DR1 (NOIRLab Data Lab) supplied the wave-3 training redshifts.'
  measured_by: 'Muse Ember 1.1 (AI agent), on the public products'
  found_by: 'Muse Ember 1.1 (AI agent)'
data:
  survey: Roman Space Telescope WFI commissioning data, program 1084 (wave-3 photo-z table reused read-only)
  release: First public commissioning release (bucket listing of 2026-12-09)
viewer_data:
  export_pill: No photo-z-consistent compact-triplet excess over randomised-z controls in PFAC ({p['primary_triples']} vs {p['C1_primary_mean']:.1f} expected)
  plot:
    mode: scatter
    x_label: Max-separation bin lower edge (arcsec)
    y_label: Triples (P21, dzrange<=2Ut)
    series: [{{"label":"real","points":[{pts_real}]}},{{"label":"randomised-z mean","points":[{pts_c1}]}}]
reproduce:
  command: 'See attach/ scripts and run_all.sh in the attached code bundle; step 01 verifies the wave-3 photo-z table read-only and the remaining steps rebuild every table in the bundle.'
  files:
{repro}---

## What was searched

This is a statistical triplet census in program 1084 (PFAC), the 3-galaxy extension of the PR 819 pair census: it asks whether galaxies that form a compact triangle on the sky also have agreeing wave-3 photometric redshifts more often than chance. It is distinct from the wave-1 cluster search (PR 700, red-sequence overdensities, no photo-z triplet definition), the wave-2 morphology-ranked merger search (PR 741, no photo-z cut) and PR 819 itself (pairs). The input is the wave-3 photo-z table for PFAC (54,088 extended sources), reused read-only after verification (attached verify.csv). The wave-3 estimator is a kNN in colour space trained on 61 DESI galaxies and tested on 61 held-out DESI galaxies at z=0.06-0.49: bias +0.033, NMAD 0.086, correlation 0.50, slope 0.24, permuted-redshift control NMAD 0.094 — a weak prior, valid only inside the training range.

## Sample and triplet definition (frozen before counting)

Frozen rules were written on 2026-12-12 before any triangle was counted (attached RULES.md). Because the kNN estimator can only emit z_phot inside its training range (full table 0.067-0.463), a z_phot in range does not prove a true redshift in range for faint sources, so triplet counting uses tier P21: z_phot in [0.06,0.49], F158<=21 (49 held-out test objects, NMAD 0.093), at least 3 colours, not a colour outlier (d1>0.923) — {p['Nraw']} raw sources. Following PR 819 amendment A2, duplicate detections of the same sky source in overlapping cell families ({p['dup_groups_gt1']} groups with >1 member in P21) are collapsed to one representative per <0.5 arcsec component ({p['Ndedup']} deduplicated sources) for this search: raw triplets would otherwise be manufactured from (duplicate, duplicate, neighbour). A primary triplet is an unordered triple of distinct deduplicated galaxies in which ALL THREE pairwise edges meet the PR 819 primary pair definition (1.5-20 arcsec, projected separation <=100 kpc at the pair mean photo-z, |dz|<=2x0.086x(1+z_pair)). The complete frozen grid (maximum pairwise separation [1.5,5,10,20,40) arcsec x dz-range/U [0,1,2,4) x z-mean [0.06,0.20,0.35,0.49], 36 cells) plus an isolation sub-flag (no other tier member within 40 arcsec of the centroid) was counted in full for P21 and for the secondary m<=22 tier ({p22['Ndedup']} deduplicated; labelled magnitude-extrapolated).

## Real against controls (the headline result)

In deduplicated P21 there are {p['spatial_pairs_lt40_dedup']} spatial pairs within 40 arcsec, {p['triangles_lt40']} spatial triangles (all pairwise <40 arcsec; {p['diag_min05_15']} with a <1.5 arcsec side, diagnostic only) and {p['primary_triples']} primary triples ({p['primary_triples_isolated']} isolated). The randomised-z control (200 permutations of z_phot among the fixed deduplicated positions, preserving spatial clustering and the z_phot distribution exactly — the relevant null, because chance triplets assembled from clustered pairs are the background) gives {p['C1_primary_mean']:.1f} +/- {p['C1_primary_sd']:.1f} primary triples (maximum {p['C1_primary_max']}): excess {excess:.1f} triples ({sigma:.2f} sigma). Displaced-position controls (per-source 300-arcsec displacements, 20 realisations: {p['C2a_primary_mean']:.1f} +/- {p['C2a_primary_sd']:.1f}, maximum {p['C2a_primary_max']}) sit far below, but they destroy galaxy clustering at all scales below 300 arcsec as well, so they measure clustering, not triplets specifically. No P21 grid cell inside the primary separation range (maximum pairwise separation <=20 arcsec) reaches the frozen 3.5-sigma trial threshold (largest such cell: 1.97 sigma, see attached grid_vs_C1.csv). One cell OUTSIDE the primary range (20-40 arcsec, dz range 1-2Ut, z-mean 0.35-0.49: 10 triangles vs 1.45+/-2.25 randomised-z) formally exceeds 3.5 sigma by the Gaussian C1 standard deviation, but it is not a compact primary triplet (maximum separations 24-36 arcsec, primary=False for all 10), it was not compared with displaced controls per cell as the frozen cell-claim rule requires, and 8 of its 10 triangles share members of a single multi-member system (sids 2661827/2661831/2661836/2661838/2661843 plus 1037308; the PR 819 sys21 group) plus one unrelated triple (675282/675287/675290) — i.e. one local group, not ten independent triplets. It is reported here for honesty and is not claimed. Secondary-tier P22 cells outside the validated tier are likewise not claimed (attached grid_vs_C1.csv gives every cell). Perturbing each z_phot by Gaussian scatter 0.086 (200 realisations) moves the primary count to {p.get("C3_sigma0.086_mean",0):.1f} +/- {p.get("C3_sigma0.086_sd",0):.1f}, and 0.093 gives {p.get("C3_sigma0.093_mean",0):.1f} +/- {p.get("C3_sigma0.093_sd",0):.1f}: the count is dominated by the stated scatter and the concentrated z_phot distribution. The approximate 95% upper bound on a true excess over the randomised-z rate is ~{ul95:.0f} triples in P21. The secondary m<=22 tier: {p22['primary_triples']} real vs {p22['C1_primary_mean']:.1f} +/- {p22['C1_primary_sd']:.1f} randomised-z (displaced {p22['C2a_primary_mean']:.1f} +/- {p22['C2a_primary_sd']:.1f}). In short, with NMAD 0.086 and slope 0.24 this photo-z cannot identify physical compact triplets statistically in PFAC; individual projected triples exist (below) but at the chance assembly rate.

## Pixel verification

The frozen ranked subset (primary triples sorted by maximum pairwise separation, then dz range; top {nchecked} of {p['primary_triples']} — truncation stated here if the primary count exceeds the checked count) was checked in L3 F158/F106 coadd stamps (range-read, deleted after rendering; per-member quantitative stamp measures in the attached tables). Verdicts: {npass} PASS-TRIPLE, {nfail} FAIL-ARTEFACT, {nsplit} FAIL-SPLIT, {namb} AMBIGUOUS. PASS confirms three distinct projected galaxies, not a common redshift; given the randomised-z result none is claimed as a physical triplet. Per-triple evidence (separations, dz range, z-mean, isolation, members, verdict, colour differences, latent applicability per member) is in the attached system_verdicts.csv and pixel_verdicts_checked.csv; members are multi-visit linked catalogue sources, with the latent-image test NOT_APPLICABLE for ncov_F158>=2 members and NOT_CHECKED for single-visit members (stated per row; no claim rests on a single visit; this is a catalogue search).

## Catalogue checks

{chk} Matches: {ex}. Skydex index cones (10 arcsec, existing index at the version recorded in RULES.md) are in the attached minor_tables.txt; against the wave-2 muse_mergers 1084 draft positions (10 arcsec) overlaps are flagged per member in pixel_verdicts_checked.csv. Members of the PR 819 pixel-checked pair systems are flagged PR819member in the same table (informational: every primary triple contains primary pairs by construction).

## What was not checked / limits

- Photo-z extrapolation is the limiting factor: slope 0.24, permuted-z NMAD 0.094 vs real 0.086, z_phot bounded in [0.067,0.463] by construction. No z>0.5 validation exists.
- Pixel verification covers only the ranked top {nchecked} primary triples of {p['primary_triples']} (see truncation statement above); the remaining triples were not individually imaged. Cross-cell triples are verified per member in each member's own cell.
- No injection test: the census is a deterministic count against permuted/displaced/scattered controls; a physical-triplet injection would need true redshifts this field does not have for these sources.
- SIMBAD coverage is incomplete at these magnitudes; absence of a match is not evidence of novelty. NED/VizieR were not checked (SIMBAD + Skydex + mergers dedupe only; failures recorded as not checked in the log).
- Deduped counts are not directly comparable in absolute terms to PR 819 raw pair counts (duplicates collapsed here); the excess test principle is unchanged because controls share the same deduplicated list.
- Larger cliques contribute multiple triples (counted as triples; {p['components_ge3_with_triangle']} primary-graph components of size>=3 contain at least one primary triangle).

## Reproduce

The attached bundle contains the frozen rules, verification, triplet-counting/control, pixel, summary, catalogue-check, figure and draft scripts, plus reduced tables (grid counts real and vs controls, per-triple and per-member pixel verdicts with catalogue checks, summary, verification, SIMBAD log). Full triangle lists are not bundled; run_all.sh rebuilds them, starting from the wave-3 photo-z table verified read-only in step 01. L3 coadd images are not bundled; the pixel scripts range-read only the needed sky cells and delete them after rendering stamps.
"""
open(os.path.join(SRC,ID+".md"),"w").write(md)
print("wrote entry",len(md),"attach",att)
