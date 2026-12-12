---
id: roman-commissioning-void-galaxy-census-limits
name: "Roman deep fields (1049, 1062, 1084): projected-underdensity (void-aperture) galaxy census and its limits"
short_description: "2D underdensity census in three Roman deep fields vs shuffled controls; projection caveat central"
claim: "A frozen algorithmic census of projected underdensities in Roman commissioning programs 1049 (COSMOS), 1062 (EDFS) and 1084 (PFAC) finds 4-arcmin apertures at or below 60 percent of the field median projected galaxy density covering 21.3, 22.8 and 26.7 percent of eligible centres. Against depth-stratified shuffled-position controls the excess is strong in 1049 (21.3 vs 3.7 percent), modest in 1062 (22.8 vs 15.6 percent) and absent in 1084 (26.7 vs 30.2 percent, where depth steps dominate). Most sources have no redshift, so these are 2D projected underdensities along the line of sight, NOT 3D voids, and the galaxies in them are catalogued galaxies in underdense sky, not new objects. Bright-limit (m158<=22) results are similar in all three fields."
claim_type: null-result
status: candidate
kind: void-galaxy-census-limits
moving: false
discoverer: "@pmcao, Anna Cao, Alex Cao"
discovered_date: "2026-12-12"
viewer: data-plot
images:
  cutout: null
  cutouts:
  - src: findings/assets/roman-commissioning-void-galaxy-census-limits/density_1049.webp
    label: "1049 COSMOS projected density ratio in 4-arcmin apertures (left), sky-cell coverage proxy (middle), m158 distribution of void-union galaxies vs field (right); red contours mark void apertures at or below 0.60x median. 2D only."
  - src: findings/assets/roman-commissioning-void-galaxy-census-limits/density_1062.webp
    label: "1062 EDFS projected density ratio, coverage proxy and magnitude distribution, same cuts as 1049."
  - src: findings/assets/roman-commissioning-void-galaxy-census-limits/density_1084.webp
    label: "1084 PFAC projected density ratio, coverage proxy and magnitude distribution, same cuts. Depth steps are strongest in this field."
  - src: findings/assets/roman-commissioning-void-galaxy-census-limits/controls_voidfrac.webp
    label: "Void-aperture fraction of eligible centres: real (blue) vs uniform-position shuffle and depth-stratified shuffle (orange, mean of 20, error bars are shuffle sd)."
  - src: findings/assets/roman-commissioning-void-galaxy-census-limits/pixel_montage.webp
    label: "L3 F158 stamps for the 15 highlighted void galaxies (5 brightest per field, red circle radius 0.5 arcsec): 13 pass the frozen pixel criteria, 2 in 1049 fail (see text)."
  crosshair: false
  fov_arcsec: 600
  scale_label: "Density maps span the full field bounding boxes; stamps are 9.96 arcsec"
  figure: findings/assets/roman-commissioning-void-galaxy-census-limits/controls_voidfrac.webp
  figure_caption: "Real vs shuffled void fractions. In 1084 the depth-stratified shuffle exceeds the real fraction, so no underdensity beyond depth steps is established there."
coords:
  ra_deg: null
  dec_deg: null
  epoch_mjd: null
identifiers:
- Roman WFI programs 1049, 1062, 1084
summary_rows:
- label: "1049 COSMOS void fraction, real vs controls"
  value: "21.3% real vs 3.7% depth-stratified shuffle (109 of 512 eligible centres)"
  dim: "R=4 arcmin, threshold 0.60x median (Nmed=1130.5); 7 regions of >=5 cells; 11183 void-union galaxies"
- label: "1062 EDFS void fraction, real vs controls"
  value: "22.8% real vs 15.6% depth-stratified shuffle (86 of 377 eligible centres)"
  dim: "Nmed=1662.0; 7 regions; 15023 void-union galaxies; depth steps explain much of the signal"
- label: "1084 PFAC void fraction, real vs controls"
  value: "26.7% real vs 30.2% depth-stratified shuffle (87 of 326 eligible centres)"
  dim: "Nmed=1131.5; 6 regions; 11550 void-union galaxies; no excess beyond depth steps"
- label: "Highlighted galaxies pixel-verified"
  value: "13 of 15 pass frozen pixel criteria; 2 in 1049 fail and are flagged, not claimed"
  dim: "5 brightest void galaxies per field in L3 F158 multi-visit coadds"
credit:
  observed_by: "Nancy Grace Roman Space Telescope Wide Field Instrument, commissioning programs 1049, 1062 and 1084; data processed by the Roman Science Operations Center at STScI (MAST)."
  measured_by: "@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Muse Ember 1.1 (AI agent) on the public products"
  found_by: "@pmcao, Anna Cao and Alex Cao, with Muse Ember 1.1 (AI agent)"
data:
  survey: Roman Space Telescope WFI commissioning data, programs 1049, 1062, 1084 (L3 sky-cell L4 catalogues)
  release: First public commissioning release (bucket listing of 2026-12-09)
viewer_data:
  export_pill: "Projected-underdensity census: real vs depth-stratified control void fractions are 21.3 vs 3.7% (1049), 22.8 vs 15.6% (1062), 26.7 vs 30.2% (1084)"
  plot:
    mode: scatter
    x_label: Field (1049, 1062, 1084 as 1, 2, 3)
    y_label: Void-aperture fraction of eligible centres
    series: [{"label":"real","points":[[1,0.213],[2,0.228],[3,0.267]]},{"label":"depth-stratified shuffle mean","points":[[1,0.037],[2,0.156],[3,0.302]]}]
reproduce:
  command: "See attach/ scripts and run_all.sh in the attached code bundle; they rebuild every table from the cached L3-cell catalogues and the muse_mergers parent sample (read-only)."
  files:
  - path: findings/code/roman-commissioning-void-galaxy-census-limits/01_census.py
    label: attached file 01_census.py
  - path: findings/code/roman-commissioning-void-galaxy-census-limits/02_controls.py
    label: attached file 02_controls.py
  - path: findings/code/roman-commissioning-void-galaxy-census-limits/03_figs.py
    label: attached file 03_figs.py
  - path: findings/code/roman-commissioning-void-galaxy-census-limits/04_pixel.py
    label: attached file 04_pixel.py
  - path: findings/code/roman-commissioning-void-galaxy-census-limits/05_checks.py
    label: attached file 05_checks.py
  - path: findings/code/roman-commissioning-void-galaxy-census-limits/06_summary.py
    label: attached file 06_summary.py
  - path: findings/code/roman-commissioning-void-galaxy-census-limits/07_draft.py
    label: attached file 07_draft.py
  - path: findings/code/roman-commissioning-void-galaxy-census-limits/photlib.py
    label: attached file photlib.py
  - path: findings/code/roman-commissioning-void-galaxy-census-limits/run_all.sh
    label: attached file run_all.sh
  - path: findings/code/roman-commissioning-void-galaxy-census-limits/run_all_gated.sh
    label: attached file run_all_gated.sh
  - path: findings/code/roman-commissioning-void-galaxy-census-limits/RULES.md
    label: attached file RULES.md
  - path: findings/code/roman-commissioning-void-galaxy-census-limits/tables.txt
    label: attached file tables.txt
  - path: findings/code/roman-commissioning-void-galaxy-census-limits/summary.txt
    label: attached file summary.txt
  - path: findings/code/roman-commissioning-void-galaxy-census-limits/centres_summary.csv
    label: attached file centres_summary.csv
  - path: findings/code/roman-commissioning-void-galaxy-census-limits/regions_all.csv
    label: attached file regions_all.csv
  - path: findings/code/roman-commissioning-void-galaxy-census-limits/highlighted_checked.csv
    label: attached file highlighted_checked.csv
  - path: findings/code/roman-commissioning-void-galaxy-census-limits/catalogue_log.txt
    label: attached file catalogue_log.txt
---

## What was searched

This is a projected-underdensity census in Roman commissioning programs 1049 (COSMOS), 1062 (EDFS/HLTDS demo) and 1084 (PFAC deep field). It is distinct from the wave-1 red-sequence cluster search (overdensities, the opposite sign), the wave-5 PFAC galaxy-pair census, and the morphology searches for mergers and dust lanes. The question is narrow: in 2D catalogue space, where are the large sky areas with far fewer catalogued galaxies than the field median, and do those areas survive controls for coverage and depth?

## The projection caveat (central, not a footnote)

Most sources in these catalogues have NO redshift. A "void" here is therefore defined purely algorithmically on the sky: an aperture whose projected galaxy count is at most 60 percent of the field median. Such an aperture is a line-of-sight underdensity integrated over all redshifts. It is NOT a 3D void, it has no distance, and it must not be read as one. A real 3D void, a stack of ordinary large-scale structure, and a depth step in the mosaic can all produce the same 2D signature; the controls below separate the third of these from the first two only partly, and do not separate the first from the second at all. The galaxies inside these apertures are known catalogued galaxies that happen to lie in underdense sky. No new object is claimed anywhere in this entry; the measurement is the census itself (counts, areas and density ratios versus controls).

## Sample and frozen void definition

Galaxies are the consolidated extended-source parent sample of muse_mergers (read-only reuse): F158 magnitude 18.0 to 24.0, median aperture S/N at least 8, median extended fraction above 0.5, semimajor and half-light radius at least 0.12 arcsec, psf_flags equal to 0, at least 3 catalogue rows in at least 2 visits. Counts per field: 64073 (1049), 90041 (1062), 217586 (1084). The rules were frozen in the attached RULES.md before any density map was computed; one dated amendment (A1) fixed the coverage eligibility after the first 1084 run failed (see Limitations).

On a 1-arcmin tangent-plane grid, the density estimator is the top-hat count in a circle of radius 4 arcmin (area 50.27 arcmin2). A centre is eligible only if at least 90 percent of its aperture is covered by depth-qualified sky cells (within 2.5 arcmin of a cell centre with at least 2 distinct F158 visits, matching the parent nvis requirement) and it lies more than 2 arcmin from any m158<18.5 source (bright-star halo exclusion). Eligible centres: 512 of 5329 grid centres in 1049, 377 of 4356 in 1062, 326 of 7752 in 1084. A void aperture is an eligible centre with count at most 0.60 times the field median count (1130.5, 1662.0 and 1131.5 respectively; bootstrap median errors are in the attached tables). Contiguous void apertures (8-connectivity) with at least 5 cells form a reported region. Void galaxies are parent sources within 4 arcmin of any void centre (aperture union). The identical procedure on the m158<=22 subset is the bright-limit sensitivity test.

## Real against controls (the headline result)

| Field | Eligible centres | Median count | Void centres (fraction) | Regions (>=5 cells) | Void-union galaxies | Uniform shuffle | Depth-stratified shuffle |
|---|---|---|---|---|---|---|---|
| 1049 | 512 | 1130.5 | 109 (21.3%) | 7 | 11183 | 3.6% | 3.7% |
| 1062 | 377 | 1662.0 | 86 (22.8%) | 7 | 15023 | 6.8% | 15.6% |
| 1084 | 326 | 1131.5 | 87 (26.7%) | 6 | 11550 | 2.7% | 30.2% |

Fractions are of eligible centres; Poisson/binomial errors on the fractions are about 1.8, 2.2 and 2.5 percentage points respectively (attached centres_summary.csv gives exact values with bootstrap median errors). Shuffle means are over 20 realisations each (error bars in the controls figure are shuffle standard deviations, 0.1 to 0.9 percentage points). The uniform shuffle redraws positions uniformly over the covered footprint; the depth-stratified shuffle redraws within strata of local F158 visit count per nearest sky cell, preserving coverage and depth steps. Random-field apertures (200 draws of the same number of eligible centres) give mean counts per aperture of 1002+-33, 1455+-50 and 1671+-134 in 1049, 1062 and 1084, against void-aperture means of 375, 623 and 399 (the last exceeds the median-based expectation in 1084 because eligible apertures there are highly heterogeneous; see Limitations).

Reading: in 1049 the real void fraction exceeds both shuffles by a large factor, a genuine projected-underdensity population beyond depth steps at the 4-arcmin scale. In 1062 an excess over the stratified control remains (22.8 vs 15.6 percent) but depth steps explain most of the raw signal. In 1084 the stratified control (30.2 percent) exceeds the real fraction (26.7 percent): no underdensity beyond depth stratification is established in that field with this method. The bright-limit (m158<=22) fractions are 18.4, 22.5 and 26.4 percent with 6, 7 and 6 regions, so the underdensities are not solely a faint-limit completeness artefact in 1049 and 1062; in 1084 the depth-stratified control is the limiting factor at both limits (bright-limit controls were not run separately; the full-limit stratified result is the stated bound).

Void-aperture galaxies are not a distinct population in magnitude or colour: median m158 of void-union galaxies vs the full parent sample is 22.28 vs 22.39 (1049), 22.98 vs 22.95 (1062) and 22.98 vs 22.93 (1084), and a magnitude-shuffle control (100 permutations) reproduces the void median magnitudes within its scatter in 1062 and 1084 and to 0.13 mag in 1049. Colour from an independent all-source catalogue match (0.6 arcsec, F158 minus short-filter colour C1): void vs field medians are 1.478 vs 1.478 (1049, KS 0.005), 1.410 vs 1.419 (1062, KS 0.010) and 0.467 vs 0.614 (1084, KS 0.151), the last consistent with its depth heterogeneity. In short, void galaxies look like ordinary field galaxies at slightly lower projected density, as expected for a projection measurement.

## Regions

| Prog | Region | Centre RA | Centre Dec | Cells | Mean ratio | Min ratio | Union galaxies |
|---|---|---|---|---|---|---|---|
| 1049 | 1 | 150.13657 | 1.69490 | 13 | 0.11 | 0.00 | 520 |
| 1049 | 2 | 150.26826 | 1.70552 | 14 | 0.30 | 0.10 | 768 |
| 1049 | 7 | 150.53394 | 1.95314 | 7 | 0.45 | 0.40 | 1085 |
| 1049 | 9 | 149.77145 | 2.04005 | 14 | 0.42 | 0.20 | 1258 |
| 1049 | 11 | 149.67635 | 2.19507 | 23 | 0.27 | 0.00 | 1147 |
| 1049 | 13 | 150.83274 | 2.24028 | 5 | 0.22 | 0.12 | 412 |
| 1049 | 17 | 150.42243 | 2.62028 | 5 | 0.36 | 0.24 | 718 |
| 1062 | 1 | 58.58372 | -49.85064 | 10 | 0.28 | 0.06 | 1028 |
| 1062 | 2 | 58.69976 | -49.86119 | 6 | 0.32 | 0.20 | 918 |
| 1062 | 6 | 59.67028 | -49.53203 | 12 | 0.33 | 0.04 | 1290 |
| 1062 | 7 | 59.68308 | -49.39036 | 12 | 0.35 | 0.18 | 1007 |
| 1062 | 8 | 58.06961 | -49.39135 | 7 | 0.36 | 0.21 | 1171 |
| 1062 | 9 | 58.06156 | -49.29231 | 10 | 0.37 | 0.28 | 1349 |
| 1062 | 15 | 59.22448 | -48.93619 | 6 | 0.44 | 0.25 | 1261 |
| 1084 | 3 | 263.33809 | 72.69152 | 5 | 0.37 | 0.24 | 665 |
| 1084 | 5 | 261.63386 | 72.84819 | 6 | 0.51 | 0.44 | 694 |
| 1084 | 8 | 266.97033 | 72.97319 | 8 | 0.32 | 0.19 | 527 |
| 1084 | 11 | 262.07187 | 73.21985 | 30 | 0.25 | 0.00 | 2043 |
| 1084 | 12 | 265.78879 | 73.32546 | 11 | 0.33 | 0.05 | 1514 |
| 1084 | 15 | 264.03605 | 73.71637 | 11 | 0.42 | 0.26 | 656 |

Region centres are means of member grid cells converted back to RA/Dec; ratios are aperture count over field median. The deepest 1049 region (id 1, centre 150.137, +1.695) averages 0.11 of the median density. Region lists for the bright limit are in the attached regions_all.csv. These regions are 2D density minima, not named 3D voids, and no distance or membership claim attaches to them.

## Highlighted galaxies and pixel verification

The five brightest void-union galaxies per field (15 total, all near the parent bright limit m158=18.0) were rendered in L3 F158 multi-visit coadds (up to 3 visits each) and tested against frozen pixel criteria: finite fraction at least 0.80, 0.5-arcsec aperture flux at least 5 sigma against empty apertures, and flux within 0.11 arcsec below 70 percent of the 0.5-arcsec flux (not single-pixel). 13 of 15 pass. VOID-1049-01 fails on signal-to-noise (1.0 sigma; its stamp scatter is dominated by neighbours) and VOID-1049-04 fails on finite fraction (0.61, a coverage edge in its stamp). Both failures remain in all counts above and are flagged here, not removed. Because every highlighted galaxy rests on multi-visit coadds (2 to 3 visits recorded per stamp), the single-date latent-image test is not applicable to this census; no claim rests on one exposure.

| Code | RA | Dec | m158 | Pixel | SIMBAD 10 arcsec | DESI (1084 local table, 2 arcsec) |
|---|---|---|---|---|---|---|
| VOID-1049-01 | 150.546776 | 2.022794 | 18.02 | FAIL FAIL(frozen) | LEDA 1213436 (AG?, 4.1as); COSMOS2015 476796 (G, 7.3as) | not checked (no local DESI table for this field) |
| VOID-1049-02 | 150.604888 | 2.377876 | 18.03 | PASS | COSMOS2015 710744 (G, 7.7as); COSMOS2015 712093 (G, 8.1as); COSMOS2015 712187 (G, 8.3as); COSMOS2015 710991 (G, 4.0as); COSMOS2015 713429 (G, 0.1as) | not checked (no local DESI table for this field) |
| VOID-1049-03 | 150.787163 | 2.233678 | 18.04 | PASS | COSMOS2015 614468 (G, 6.1as); COSMOS2015 617140 (G, 0.0as); COSMOS2015 615752 (G, 7.5as); COSMOS2015 615115 (G, 8.7as) | not checked (no local DESI table for this field) |
| VOID-1049-04 | 150.117531 | 2.683457 | 18.05 | FAIL FAIL(frozen) | COSMOS2015 910735 (G, 6.8as); SDSS J100028.28+024103.3 (rG, 3.1as) | not checked (no local DESI table for this field) |
| VOID-1049-05 | 150.602604 | 2.118061 | 18.06 | PASS | COSMOS2015 536801 (G, 2.6as); COSMOS2015 538587 (G, 6.5as); UVISTADR1 J100224.63+020705.0 (G, 0.3as); COSMOS2015 539597 (G, 7.6as); UVISTADR1 J100224.74+020659.3 (G, 6.0as) | not checked (no local DESI table for this field) |
| VOID-1062-01 | 59.669632 | -49.448531 | 18.00 | PASS | no match within 10 arcsec | not checked (no local DESI table for this field) |
| VOID-1062-02 | 58.126889 | -49.341999 | 18.02 | PASS | no match within 10 arcsec | not checked (no local DESI table for this field) |
| VOID-1062-03 | 58.507931 | -49.047920 | 18.03 | PASS | no match within 10 arcsec | not checked (no local DESI table for this field) |
| VOID-1062-04 | 59.154457 | -48.960217 | 18.04 | PASS | no match within 10 arcsec | not checked (no local DESI table for this field) |
| VOID-1062-05 | 58.651110 | -49.770972 | 18.04 | PASS | no match within 10 arcsec | not checked (no local DESI table for this field) |
| VOID-1084-01 | 264.704481 | 72.675288 | 18.03 | PASS | no match within 10 arcsec | no match within 2 arcsec (nearest 50.6as) |
| VOID-1084-02 | 262.334036 | 73.300615 | 18.03 | PASS | no match within 10 arcsec | no match within 2 arcsec (nearest 1487.6as) |
| VOID-1084-03 | 265.677207 | 73.418912 | 18.05 | PASS | no match within 10 arcsec | no match within 2 arcsec (nearest 305.6as) |
| VOID-1084-04 | 264.331155 | 72.682103 | 18.05 | PASS | no match within 10 arcsec | no match within 2 arcsec (nearest 106.7as) |
| VOID-1084-05 | 262.084070 | 73.289086 | 18.05 | PASS | no match within 10 arcsec | no match within 2 arcsec (nearest 1659.7as) |

SIMBAD (Harvard TAP, control cone on NGC 6543 returned through the same path) finds catalogued COSMOS2015 galaxies at the 1049 positions, including a 0.0-arcsec match for VOID-1049-03: these are known galaxies, which is the expected outcome and the reason no novelty wording is used. No SIMBAD match within 10 arcsec exists for the 1062 or 1084 highlighted galaxies (SIMBAD is sparse for these fields at these magnitudes; absence of a match is not evidence of novelty). The Skydex index (existing index, commit 1c822697, no rebuild) returns 0 matches within 10 arcsec for all 15 positions. DESI: the local 1084 field table (206 rows, mean fibre positions) gives no match within 2 arcsec for any 1084 highlighted galaxy (nearest 51 to 1660 arcsec); for 1049 and 1062 no local DESI table was available in this project layout, so DESI is stated as not checked there. NED was not checked.

## Limitations and failures

- Amendment A1 (dated in RULES.md): the first 1084 run failed because 451 of 918 F158 cells have a single visit while the parent sample requires at least 2 visits per source, so single-visit areas contained zero galaxies by construction and the median aperture count was 0. Eligibility was restricted to depth-qualified coverage (>=2-visit cells) with the threshold and aperture unchanged, and all fields were rerun. v1 numbers are preserved in the amendment.
- 1084 depth heterogeneity is extreme (1 to 47 distinct F158 visits per sky cell by nearest-cell count). The depth-stratified control therefore produces as many void apertures as the real catalogue, and this entry establishes no beyond-depth underdensity in 1084. Per-aperture depth is proxied by nearest-cell visit count only; a full exposure-map treatment could change the 1062 and 1084 conclusions.
- Eligible centres are a minority of grid centres (326 to 512 per field) after coverage and bright-source exclusions, so areas are stated as eligible-centre counts and grid areas, not full field areas. Apertures at 90 percent coverage can still lose up to 10 percent of their area.
- Errors quoted are Poisson/binomial and bootstrap-median and shuffle-scatter errors. Cosmic variance between fields and residual depth systematics are larger than these in at least 1062 and 1084 and are not folded into the error bars.
- Colour diagnostics use a positional match to an independent all-source catalogue (0.6 arcsec); matched fractions and the bright-limit colour comparison (against the full field, a stated mismatch) are in the attached tables.
- Not checked: NED; DESI for 1049 and 1062; spectroscopic redshifts for any void galaxy (the local 1084 DESI table has no match for the highlighted subset). Latent-image test: not applicable, catalogue/coadd census on multi-visit data as stated above.
- No injection test was run: the void definition is its own estimator, and the shuffled controls (uniform, stratified, random-aperture, magnitude) are the calibration provided. A synthetic-underdensity injection would measure recovery of the 0.60 threshold but not its physical interpretation, which the projection caveat already limits.

## Reproducibility

The attached bundle contains the frozen rules (with the dated A1 amendment), all six pipeline scripts plus the draft generator and photlib copy, run_all.sh and the gated launcher, and reduced output tables (summary, centres summary, all regions, highlighted-galaxy checks with the SIMBAD/Skydex log). Full per-centre grids are rebuilt by 01_census.py from the cached L3-cell catalogues and the read-only muse_mergers parent sample; L3 coadd images are not bundled (04_pixel.py range-reads only the needed sky cells and the montage is the retained record).
