---
id: roman-commissioning-pfac-galaxy-triplet-search-limits
name: 'Roman PFAC (program 1084): photo-z-consistent compact galaxy triplet search and its limits'
short_description: 'PFAC compact-triplet census with wave-3 photo-z: no excess over randomised-z controls; limits only'
claim: 'A statistical census of compact projected galaxy triplets in the PFAC field (program 1084) using the wave-3 colour photo-z values finds no excess of photo-z-consistent triplets over randomised-redshift controls. In the validated bright tier (F158<=21, z_phot 0.06-0.49, non-outlier colours; 2431 raw sources, 2267 after collapsing <0.5 arcsec duplicate detections) the frozen primary definition (three distinct galaxies with every pairwise separation 1.5-20 arcsec, every pairwise projected separation <=100 kpc at the pair mean photo-z, and every pairwise |dz| <= 2x0.086x(1+z)) gives 44 triples against 43.4+/-1.1 expected when photo-z values are permuted among the same positions (200 permutations), i.e. an excess of 0.6 triples (0.6 sigma). The randomised-z control preserves the spatial clustering exactly, so chance triplets assembled from clustered pairs are the background it measures; displaced-position controls give 6.2 because they also destroy ordinary clustering. Pixel checks of the 40 smallest-separation primary triples (ranked by maximum pairwise separation) find 35 with three distinct galaxies at the catalogue positions, 0 artefacts, 0 splits and 5 ambiguous (see attached verdicts for the per-triple split), but distinct projected triples with similar photo-z occur at the randomised-z rate, so no individual triple is claimed here as a physical triplet and no spectroscopic confirmation exists for any of them.'
claim_type: null-result
status: candidate
kind: galaxy-triplet-search-limits
moving: false
discoverer: '@pmcao, Anna Cao, Alex Cao'
discovered_date: '2026-12-12'
viewer: data-plot
images:
  cutout: null
  cutouts:
  - src: findings/assets/roman-commissioning-pfac-galaxy-triplet-search-limits/montage40.webp
    label: 'L3 F158 (left) and F106 (right) stamps for the pixel-checked primary triples ranked by maximum pairwise separation (red crosses = catalogue positions, sid labels); cross-cell members are quant-checked in their own cell'
  - src: findings/assets/roman-commissioning-pfac-galaxy-triplet-search-limits/zoom_edge.webp
    label: 'Own-cell 71px zoom stamps for members outside the capped panel or in another cell (red cross = catalogue position, quoted offset in px): centred galaxies confirm the panel-truncated members, except the offset-fail members in the AMBIGUOUS triples'
  crosshair: false
  fov_arcsec: 30
  scale_label: 'Montage panels are per-triple F158/F106 stamps of varying half-width (see attached verdicts)'
  figure: findings/assets/roman-commissioning-pfac-galaxy-triplet-search-limits/fig_real_vs_C1.webp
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
  value: '2431 raw -> 2267 deduplicated sources'
  dim: 'z_phot [0.06,0.49], m_F158<=21, ncol>=3, not a colour outlier; <0.5 arcsec duplicate detections collapsed (PR 819 amendment A2); secondary tier m<=22: 7722 raw -> 7223 deduplicated'
- label: Primary triples, real vs randomised-z
  value: '44 real vs 43.4 +/- 1.1 randomised (excess 0.6)'
  dim: 'all 3 pairwise edges 1.5-20 arcsec, r_proj<=100 kpc, |dz|<=2x0.086x(1+z_pair); displaced control 6.2 +/- 2.5 also destroys clustering'
- label: Photo-z scatter sensitivity
  value: 'perturbed primary count 33.1 +/- 3.8 (sigma=0.086)'
  dim: 'adding Gaussian scatter of the held-out NMAD to each z_phot; approximate 95% upper bound on excess ~12 triples'
- label: Pixel-checked triples
  value: '40 ranked triples: 35 PASS-TRIPLE, 0 FAIL-ARTEFACT, 0 FAIL-SPLIT, 5 AMBIGUOUS'
  dim: 'PASS means three distinct galaxies at the crosses, not a common redshift; the randomised-z result shows such triples arise at the chance rate'
credit:
  observed_by: 'Nancy Grace Roman Space Telescope Wide Field Instrument, commissioning program 1084 (PFAC deep field); data processed by the Roman Science Operations Center at STScI (MAST). DESI DR1 (NOIRLab Data Lab) supplied the wave-3 training redshifts.'
  measured_by: '@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Muse Ember 1.1 (AI agent) on the public products'
  found_by: '@pmcao, Anna Cao and Alex Cao, with Muse Ember 1.1 (AI agent)'
data:
  survey: Roman Space Telescope WFI commissioning data, program 1084 (wave-3 photo-z table reused read-only)
  release: First public commissioning release (bucket listing of 2026-12-09)
viewer_data:
  export_pill: No photo-z-consistent compact-triplet excess over randomised-z controls in PFAC (44 vs 43.4 expected)
  plot:
    mode: scatter
    x_label: Max-separation bin lower edge (arcsec)
    y_label: Triples (P21, dzrange<=2Ut)
    series: [{"label":"real","points":[[1.5,0],[5,3],[10,41],[20,411]]},{"label":"randomised-z mean","points":[[1.5,0.0],[5,3.0],[10,40.5],[20,412.5]]}]
reproduce:
  command: 'See attach/ scripts and run_all.sh in the attached code bundle; step 01 verifies the wave-3 photo-z table read-only and the remaining steps rebuild every table in the bundle.'
  files:
  - path: findings/code/roman-commissioning-pfac-galaxy-triplet-search-limits/01_verify.py
    label: attached file 01_verify.py
  - path: findings/code/roman-commissioning-pfac-galaxy-triplet-search-limits/02_triplets.py
    label: attached file 02_triplets.py
  - path: findings/code/roman-commissioning-pfac-galaxy-triplet-search-limits/03_pixel.py
    label: attached file 03_pixel.py
  - path: findings/code/roman-commissioning-pfac-galaxy-triplet-search-limits/03b_zoom.py
    label: attached file 03b_zoom.py
  - path: findings/code/roman-commissioning-pfac-galaxy-triplet-search-limits/03c_verdicts.py
    label: attached file 03c_verdicts.py
  - path: findings/code/roman-commissioning-pfac-galaxy-triplet-search-limits/04_summary.py
    label: attached file 04_summary.py
  - path: findings/code/roman-commissioning-pfac-galaxy-triplet-search-limits/05_checks.py
    label: attached file 05_checks.py
  - path: findings/code/roman-commissioning-pfac-galaxy-triplet-search-limits/06_draft.py
    label: attached file 06_draft.py
  - path: findings/code/roman-commissioning-pfac-galaxy-triplet-search-limits/07_figs.py
    label: attached file 07_figs.py
  - path: findings/code/roman-commissioning-pfac-galaxy-triplet-search-limits/30_stage.py
    label: attached file 30_stage.py
  - path: findings/code/roman-commissioning-pfac-galaxy-triplet-search-limits/RULES.md
    label: attached file RULES.md
  - path: findings/code/roman-commissioning-pfac-galaxy-triplet-search-limits/grid_real_P21.csv
    label: attached file grid_real_P21.csv
  - path: findings/code/roman-commissioning-pfac-galaxy-triplet-search-limits/grid_real_P22.csv
    label: attached file grid_real_P22.csv
  - path: findings/code/roman-commissioning-pfac-galaxy-triplet-search-limits/grid_vs_C1.csv
    label: attached file grid_vs_C1.csv
  - path: findings/code/roman-commissioning-pfac-galaxy-triplet-search-limits/minor_tables.txt
    label: attached file minor_tables.txt
  - path: findings/code/roman-commissioning-pfac-galaxy-triplet-search-limits/photlib.py
    label: attached file photlib.py
  - path: findings/code/roman-commissioning-pfac-galaxy-triplet-search-limits/pixel_verdicts_checked.csv
    label: attached file pixel_verdicts_checked.csv
  - path: findings/code/roman-commissioning-pfac-galaxy-triplet-search-limits/run_all.sh
    label: attached file run_all.sh
  - path: findings/code/roman-commissioning-pfac-galaxy-triplet-search-limits/simbad_log.txt
    label: attached file simbad_log.txt
  - path: findings/code/roman-commissioning-pfac-galaxy-triplet-search-limits/summary.txt
    label: attached file summary.txt
  - path: findings/code/roman-commissioning-pfac-galaxy-triplet-search-limits/system_verdicts.csv
    label: attached file system_verdicts.csv
  - path: findings/code/roman-commissioning-pfac-galaxy-triplet-search-limits/verify.csv
    label: attached file verify.csv
---

## What was searched

This is a statistical triplet census in program 1084 (PFAC), the 3-galaxy extension of the PR 819 pair census: it asks whether galaxies that form a compact triangle on the sky also have agreeing wave-3 photometric redshifts more often than chance. It is distinct from the wave-1 cluster search (PR 700, red-sequence overdensities, no photo-z triplet definition), the wave-2 morphology-ranked merger search (PR 741, no photo-z cut) and PR 819 itself (pairs). The input is the wave-3 photo-z table for PFAC (54,088 extended sources), reused read-only after verification (attached verify.csv). The wave-3 estimator is a kNN in colour space trained on 61 DESI galaxies and tested on 61 held-out DESI galaxies at z=0.06-0.49: bias +0.033, NMAD 0.086, correlation 0.50, slope 0.24, permuted-redshift control NMAD 0.094 — a weak prior, valid only inside the training range.

## Sample and triplet definition (frozen before counting)

Frozen rules were written on 2026-12-12 before any triangle was counted (attached RULES.md). Because the kNN estimator can only emit z_phot inside its training range (full table 0.067-0.463), a z_phot in range does not prove a true redshift in range for faint sources, so triplet counting uses tier P21: z_phot in [0.06,0.49], F158<=21 (49 held-out test objects, NMAD 0.093), at least 3 colours, not a colour outlier (d1>0.923) — 2431 raw sources. Following PR 819 amendment A2, duplicate detections of the same sky source in overlapping cell families (161 groups with >1 member in P21) are collapsed to one representative per <0.5 arcsec component (2267 deduplicated sources) for this search: raw triplets would otherwise be manufactured from (duplicate, duplicate, neighbour). A primary triplet is an unordered triple of distinct deduplicated galaxies in which ALL THREE pairwise edges meet the PR 819 primary pair definition (1.5-20 arcsec, projected separation <=100 kpc at the pair mean photo-z, |dz|<=2x0.086x(1+z_pair)). The complete frozen grid (maximum pairwise separation [1.5,5,10,20,40) arcsec x dz-range/U [0,1,2,4) x z-mean [0.06,0.20,0.35,0.49], 36 cells) plus an isolation sub-flag (no other tier member within 40 arcsec of the centroid) was counted in full for P21 and for the secondary m<=22 tier (7223 deduplicated; labelled magnitude-extrapolated).

## Real against controls (the headline result)

In deduplicated P21 there are 1131 spatial pairs within 40 arcsec, 461 spatial triangles (all pairwise <40 arcsec; 0 with a <1.5 arcsec side, diagnostic only) and 44 primary triples (3 isolated). The randomised-z control (200 permutations of z_phot among the fixed deduplicated positions, preserving spatial clustering and the z_phot distribution exactly — the relevant null, because chance triplets assembled from clustered pairs are the background) gives 43.4 +/- 1.1 primary triples (maximum 44): excess 0.6 triples (0.60 sigma). Displaced-position controls (per-source 300-arcsec displacements, 20 realisations: 6.2 +/- 2.5, maximum 10) sit far below, but they destroy galaxy clustering at all scales below 300 arcsec as well, so they measure clustering, not triplets specifically. No P21 grid cell inside the primary separation range (maximum pairwise separation <=20 arcsec) reaches the frozen 3.5-sigma trial threshold (largest such cell: 1.97 sigma, see attached grid_vs_C1.csv). One cell OUTSIDE the primary range (20-40 arcsec, dz range 1-2Ut, z-mean 0.35-0.49: 10 triangles vs 1.45+/-2.25 randomised-z) formally exceeds 3.5 sigma by the Gaussian C1 standard deviation, but it is not a compact primary triplet (maximum separations 24-36 arcsec, primary=False for all 10), it was not compared with displaced controls per cell as the frozen cell-claim rule requires, and 8 of its 10 triangles share members of a single multi-member system (sids 2661827/2661831/2661836/2661838/2661843 plus 1037308; the PR 819 sys21 group) plus one unrelated triple (675282/675287/675290) — i.e. one local group, not ten independent triplets. It is reported here for honesty and is not claimed. Secondary-tier P22 cells outside the validated tier are likewise not claimed (attached grid_vs_C1.csv gives every cell). Perturbing each z_phot by Gaussian scatter 0.086 (200 realisations) moves the primary count to 33.1 +/- 3.8, and 0.093 gives 31.2 +/- 4.2: the count is dominated by the stated scatter and the concentrated z_phot distribution. The approximate 95% upper bound on a true excess over the randomised-z rate is ~12 triples in P21. The secondary m<=22 tier: 626 real vs 622.8 +/- 5.1 randomised-z (displaced 165.2 +/- 20.8). In short, with NMAD 0.086 and slope 0.24 this photo-z cannot identify physical compact triplets statistically in PFAC; individual projected triples exist (below) but at the chance assembly rate.

## Pixel verification

The frozen ranked subset (primary triples sorted by maximum pairwise separation, then dz range; top 40 of 44 — truncation stated here if the primary count exceeds the checked count) was checked in L3 F158/F106 coadd stamps (range-read, deleted after rendering; per-member quantitative stamp measures in the attached tables). Verdicts: 35 PASS-TRIPLE, 0 FAIL-ARTEFACT, 0 FAIL-SPLIT, 5 AMBIGUOUS. PASS confirms three distinct projected galaxies, not a common redshift; given the randomised-z result none is claimed as a physical triplet. Per-triple evidence (separations, dz range, z-mean, isolation, members, verdict, colour differences, latent applicability per member) is in the attached system_verdicts.csv and pixel_verdicts_checked.csv; members are multi-visit linked catalogue sources, with the latent-image test NOT_APPLICABLE for ncov_F158>=2 members and NOT_CHECKED for single-visit members (stated per row; no claim rests on a single visit; this is a catalogue search).

## Catalogue checks

SIMBAD matched 5 of 73 unique checked members; known-group-suspect triples: [3, 20]. Matches: sid 1405590: [{'main_id': '[SPD2011] 15168', 'ra': '262.1568', 'dec': '72.8923', 'otype': 'ClG'}]; sid 1405608: [{'main_id': '[SPD2011] 15168', 'ra': '262.1568', 'dec': '72.8923', 'otype': 'ClG'}]; sid 1405654: [{'main_id': '[SPD2011] 15168', 'ra': '262.1568', 'dec': '72.8923', 'otype': 'ClG'}]; sid 3148575: [{'main_id': 'NVSS J174640+731420', 'ra': '266.6688333333333', 'dec': '73.23897222222223', 'otype': 'Rad'}]; sid 3148606: [{'main_id': 'NVSS J174640+731420', 'ra': '266.6688333333333', 'dec': '73.23897222222223', 'otype': 'Rad'}]. Skydex index cones (10 arcsec, existing index at the version recorded in RULES.md) are in the attached minor_tables.txt; against the wave-2 muse_mergers 1084 draft positions (10 arcsec) overlaps are flagged per member in pixel_verdicts_checked.csv. Members of the PR 819 pixel-checked pair systems are flagged PR819member in the same table (informational: every primary triple contains primary pairs by construction).

## What was not checked / limits

- Photo-z extrapolation is the limiting factor: slope 0.24, permuted-z NMAD 0.094 vs real 0.086, z_phot bounded in [0.067,0.463] by construction. No z>0.5 validation exists.
- Pixel verification covers only the ranked top 40 primary triples of 44 (see truncation statement above); the remaining triples were not individually imaged. Cross-cell triples are verified per member in each member's own cell.
- No injection test: the census is a deterministic count against permuted/displaced/scattered controls; a physical-triplet injection would need true redshifts this field does not have for these sources.
- SIMBAD coverage is incomplete at these magnitudes; absence of a match is not evidence of novelty. NED/VizieR were not checked (SIMBAD + Skydex + mergers dedupe only; failures recorded as not checked in the log).
- Deduped counts are not directly comparable in absolute terms to PR 819 raw pair counts (duplicates collapsed here); the excess test principle is unchanged because controls share the same deduplicated list.
- Larger cliques contribute multiple triples (counted as triples; 20 primary-graph components of size>=3 contain at least one primary triangle).

## Reproduce

The attached bundle contains the frozen rules, verification, triplet-counting/control, pixel, summary, catalogue-check, figure and draft scripts, plus reduced tables (grid counts real and vs controls, per-triple and per-member pixel verdicts with catalogue checks, summary, verification, SIMBAD log). Full triangle lists are not bundled; run_all.sh rebuilds them, starting from the wave-3 photo-z table verified read-only in step 01. L3 coadd images are not bundled; the pixel scripts range-read only the needed sky cells and delete them after rendering stamps.
