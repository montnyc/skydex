---
id: roman-wd-candidate-within-visit-variability-search-limits
name: 'Roman commissioning images: within-visit variability search of pm white-dwarf candidates (COSMOS and Kepler), and its limits'
short_description: 'No claim-ready within-visit variable among 220 pm white-dwarf candidates (COSMOS + Kepler); limits stated'
claim: 'A frozen within-visit variability search (constant-flux chi-square plus Lomb-Scargle diagnostics on minute-scale sequences, with per-visit ensemble jitter) was applied to the white-dwarf candidate lists of the earlier pm searches: program 1049 COSMOS final rows with class WD (59) plus ambiguous WD/subdwarf rows (3), and program 1087 Kepler second-pass rows classed white dwarf candidate (25) or white dwarf or extreme subdwarf candidate (133), using only Roman Level-4 catalogue fluxes at the catalogue positions in repeat exposures within the same visit. The white dwarfs themselves are not re-claimed: the COSMOS list is the published pm result (PR 532/533 subset) and the Kepler list is preliminary (second pass, 91.7 per cent of the tile) with a velocity-derived WD class, so its members are candidates only. No target passes the frozen primary screen in any tier, and no target is claim-ready. In COSMOS, 88 target-visits are primary-testable (median per-point fractional error 6.3 per cent for the WD rows) and none passes; the magnitude-matched field ensemble passes the primary screen in 1 of 313 testable target-visits, and that one control fails split-half, flag-sensitivity, scramble and pixel checks. In Kepler, only 4 target-visits are primary-testable at all because each target appears in only about 2 exposures per visit cluster (about 2 minutes apart); 7 of 158 targets pass a secondary pair screen in the first visit only, against 17 of 244 disc-dwarf controls passing identically, and 4 of the 7 fail the pixel ratio test outright while the other 3 pass pixels but are single-visit and ensemble-blocked, so all 7 are unresolved catalogue-level excursions, not variables. Injected sinusoids (20 per cent semi-amplitude) are recovered by the primary screen in 32, 33 and 17 per cent of COSMOS trials at 5, 15 and 45 minute periods and 0 to 2 per cent at 120 to 360 minutes; 5 to 10 per cent amplitudes are never recovered. The search is therefore sensitive only to large (roughly 20 to 40 per cent), short-period within-visit changes in COSMOS, and supports no variability limit in Kepler beyond the pair systematics measured on controls.'
claim_type: null-result
status: candidate
kind: wd-variability-search-limits
moving: false
discoverer: '@pmcao, Anna Cao, Alex Cao'
discovered_date: '2026-12-12'
viewer: data-plot
images:
  cutout: null
  cutout_label: null
  cutouts:
  - src: findings/assets/roman-wd-candidate-within-visit-variability-search-limits/k1_secondary_passers.png
    label: 'Panels: the seven Kepler F146 secondary-screen passers, flux divided by the visit median against minutes within the visit. Blue is visit 0 (2026-10-09/10), orange visit 1 (2026-11-03). Every passer is a visit-0 pair or triple only; four of the seven fail the pixel aperture ratio test (catalogue excursion not in the pixels at the stated size).'
  - src: findings/assets/roman-wd-candidate-within-visit-variability-search-limits/injection_recovery.png
    label: 'Injection recovery of the frozen screens into ensemble-star light curves at the real within-visit sampling. Left: COSMOS primary screen, fraction of primary-testable visits recovered. Right: Kepler secondary pair screen, fraction of control stars recovered in at least one visit. Amplitudes 0.05 and 0.10 are never recovered in either field.'
  crosshair: false
  fov_arcsec: null
  survey: auto
  blink_surveys: []
  scale_label: null
  figure: null
  figure_caption: null
coords:
  ra_deg: null
  dec_deg: null
  epoch_mjd: null
identifiers:
- Roman WFI program 1049
- Roman WFI program 1087
summary_rows:
- label: Targets searched (frozen rows)
  value: 220 (COSMOS WD 59 + ambiguous 3; Kepler WD-class 158)
  dim: 'Read-only pm lists; COSMOS rows are the published pm final list, Kepler rows the preliminary second pass (91.7 per cent of the tile)'
- label: Points and primary-testable visits
  value: 'C1 923 points, 88 testable visits; C2 54 points, 6; K1 350 points, 4'
  dim: 'Kepler targets have about 2 exposures per visit cluster; most COSMOS visit-filter groups have 2 to 4 points'
- label: Screen passers (targets)
  value: 'Primary 0 in all tiers; secondary (pair) screen: Kepler 7 targets, all visit 0 only; COSMOS 0'
  dim: 'Controls: COSMOS ensemble primary 1 of 313 testable visits; Kepler disc controls secondary 17 of 254 testable visits'
- label: Claim-ready variables
  value: 0 in all tiers
  dim: 'Frozen rules: two-visit or split-half replication, ensemble rate below 1 per cent, scramble, flag and offset sensitivity, pixel and latent checks'
- label: Injection recovery
  value: 'COSMOS primary, sine 20%: 32/33/17/2/0 per cent at 5/15/45/120/360 min; sine 40%: 69/70/58/22/4 per cent; 5-10%: 0 per cent'
  dim: 'Kepler secondary, sine 40% at 5 min: 163/244 control stars; period recovery is not claimed at these samplings'
credit:
  observed_by: 'Nancy Grace Roman Space Telescope Wide Field Instrument, commissioning programs 1049 and 1087; data processed and served by the Roman Science Operations Center at STScI (MAST). Target lists: the pm search candidate tables (COSMOS final, published in PR 532/533; Kepler second pass, preliminary), used read-only.'
  measured_by: '@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Muse Ember 1.1 (AI agent) on the public products'
  found_by: '@pmcao, Anna Cao and Alex Cao, with Muse Ember 1.1 (AI agent)'
data:
  survey: Roman Space Telescope WFI commissioning data, programs 1049 and 1087
  release: First public commissioning release (bucket listing of 2026-12-09)
viewer_data:
  export_pill: No claim-ready variable; COSMOS sensitive only to large short-period changes, Kepler untestable beyond pair systematics
  plot:
    mode: line
    x_label: Injected period (minutes)
    y_label: Fraction of COSMOS primary-testable visits recovered (sine, 40% semi-amplitude)
    y_ref: 0.5
    series:
    - label: "Sine injections, COSMOS primary screen"
      color: "#257de0"
      points:
      - [5, 0.694, 0.0]
      - [15, 0.699, 0.0]
      - [45, 0.575, 0.0]
      - [120, 0.220, 0.0]
      - [360, 0.043, 0.0]
reproduce:
  command: 'See run_all.sh in the attached code bundle; it lists every step in order and rebuilds the light curves and tables from the read-only pm Level-4 products and the public bucket.'
  data_inputs: 'Read-only Level-4 detection tables from work/pm in the project repository (aggregated from the public Roman bucket); Level-2 pixel spot-checks and predecessor Level-4 catalogues by HTTP range reads from the public bucket (nothing kept); Skydex index in this repository'
---

## Evidence

The starting lists are the pm COSMOS final table (program 1049; cls WD, 59 rows, plus 3 "white dwarf or halo subdwarf (ambiguous)" rows reported as a separate tier; this final list is the published pm result in PR 532/533 and its classifications are inherited, not re-tested or re-claimed here) and the pm Kepler second-pass table (program 1087, kepler_p1 products; classes "white dwarf candidate" 25 and "white dwarf or extreme subdwarf candidate" 133, total 158). The Kepler list is preliminary: the second pass covers 91.7 per cent of the tile area and the full-tile final run is not finished. Two inherited caveats apply to every Kepler statement: the pm magnitude window is blind to white dwarfs hotter than about 10,000 K (only 332 of 2,191 SIMBAD white dwarfs on the footprint survive the window in the pm sample), and the Kepler WD classes are derived from velocities (pm code 50, v_ms thresholds), so these are white-dwarf candidates only, never confirmed white dwarfs. This search covers variability only and makes no claim about the nature of any target beyond the pm classification. It is distinct from the published LMC pulsating white dwarf (PR 539, program 1018 high-cadence series): different field, different cadence, and no period is claimed here for any object. Rules were frozen in a dated file (2026-12-12 17:35 UTC) before any variability statistic was computed: tiers, epoch inventories from the exposure indexes, 1.0 arcsec matching to Level-4 fluxes, no image_flags cut (the OTHER_BAD_PIXEL bit-30 fraction was measured instead: 6.2 per cent of matched points and 7.8 per cent of S/N>=10 points; DO_NOT_USE bit 0: 0.0 per cent), a constant-flux chi-square per visit-filter and per pooled visit with ensemble jitter added in quadrature, a Lomb-Scargle diagnostic on pooled groups with at least 6 points, and claim-ready rules requiring replication in two visits or a split-half, an ensemble pass rate below 1 per cent, scramble/flag/offset sensitivity, and pixel plus latent-predecessor checks. One dated amendment (17:45 UTC, after point counts only, before any statistic) added a clearly labelled secondary pair screen for groups with 2 to 3 points, claim-relevant only with two-visit repetition and a sub-1-per-cent ensemble rate. Match verification: the separation function on the known Kepler CPM pair gives 3.14 arcsec against the pm value 3.1 arcsec; median matched separations are 0.004 to 0.009 arcsec per tier; COSMOS catalogue positions match their master positions to 0.002 arcsec at worst; and for six COSMOS exposure-detector combinations the bucket Level-4 psf_flux reproduces the pm aggregated magnitudes and S/N exactly (delta-mag 0.0000, S/N ratio 1.000), so the pm roman_det table is used as the Level-4 source for COSMOS. Per-exposure ensemble offsets were measured before the search: of 452 exposure cells, 50 had at least 5 ensemble stars and all were within 2 per cent (no correction); the remaining 402 cells (mostly Kepler tile exposures covering few ensemble stars each) had too few ensemble stars to measure an offset, and none was excluded. Jitter from ensemble residuals is 0.000 in both COSMOS filters (catalogue errors dominate, median 6.8 to 7.5 per cent for ensemble stars) and 3.44 per cent for Kepler F146.

## Measured

- **Tier C1, COSMOS 1049 WD rows (59 targets, 923 points, 3 visits 2026-10-24 / 11-12 / 12-08, F062+F158, median fractional error 6.3 per cent, median magnitude AB 23.7).** Per visit a target has 2 to 4 points per filter (cadence about 110 s, spans about 5 min per pointing, about 13 min pooled across filters). 88 target-visits are primary-testable; 0 pass the primary screen and 0 pass the secondary screen. Tier C2 (3 ambiguous rows, 54 points, brighter, median error 1.1 per cent): 6 primary-testable visits, 0 passers. The 14 named non-WD COSMOS final controls: 0 passers in 25 testable visits. The magnitude-matched field ensemble (307 master stars within 0.75 mag of a target, at least 4 F158 detections): 1 primary-passing target-visit of 313 testable (0.3 per cent) and 2 secondary-passing visits of 810. The single primary control passer (ensemble source 93724, visit 2, pooled n=8) fails the frozen vetting on four independent grounds: split halves do not replicate, excluding flagged points removes the signal, the Lomb-Scargle time-scramble p-value is 0.82, and the pixel aperture change has the wrong sign (ratio -0.12). The second ensemble secondary passer (source 223666) also fails pixels (pixel/catalogue ratio 15.2). A scramble survey of 186 ensemble pooled groups (5 scrambles each) gives median real Lomb-Scargle power 0.79 against median scrambled maximum 0.91: at n=8 with thousands of trial frequencies the maximum power is saturated, so no period claim is possible in COSMOS at this sampling and none is made.
- **Tier K1, Kepler 1087 WD-class rows (158 targets, 350 points, 2 visit clusters 2026-10-09/10 and 2026-11-03, F146 only, median fractional error 0.77 per cent).** Each target appears in only about 2 exposures per visit cluster (two overlapping tile exposures about 2 minutes apart; median cadence in passing groups 82 to 143 s), so only 4 target-visits meet the frozen primary minimum (n>=4 per filter). Secondary pair screen: 7 targets pass, all in visit 0 only (J185701.25+455614.0, J185834.14+460552.2, J192059.92+511523.9, J192245.93+504553.4, J192540.53+415105.1, J192734.48+411755.2, J193346.32+411037.1), i.e. 7 of 167 secondary-testable target-visits (4.2 per cent), against 17 of 244 disc-dwarf control targets (17 of 254 testable visits, 6.7 per cent) passing the identical screen. There is no excess over controls, no passer repeats in visit 1, and the frozen ensemble rule (below 1 per cent) blocks any claim. Pixel spot-checks of the 7 (aperture flux between the pair exposures against the catalogue change): 4 fail outright with pixel/catalogue ratios 0.021 to 0.175 (for J192540.53+415105.1 the catalogue drops by a factor 4 between the two exposures while the pixel aperture flux is 18,359 versus 17,250 nJy, essentially constant; J185701.25 similarly has excess aperture flux at the catalogue-faint exposure, consistent with a neighbour whose blending differs between the two detectors); 3 pass the ratio test (0.52 to 0.89) -- J192059.92+511523.9, J192245.93+504553.4 and J193346.32+411037.1 -- but remain single-visit and ensemble-blocked, hence unresolved, not variables; a third visit cluster or forced photometry would be needed to test the repeatability the frozen rules require. Latent-predecessor checks for all 9 pixel-checked passers (both ensemble controls included): the maximum estimated latent fraction of the deviation is 1.8e-4, PASS/negligible in every case, so latents do not explain any passer.
- **Catalogue checks (2026-12-12).** Skydex index (code/skydex/match.py, 5 arcsec cones) for the 7 Kepler secondary passers: 0 matches. The pm known-object bycatch table for these 7 gives no prior white-dwarf or variable identification (at most weak CatWISE/PPMXL proper-motion rows for three). VSX was not checked against a live or covering table: the on-disk bycatch tables cover only the bulge and LMC fields (156,337 rows, declination -70 to -28; zero rows in the Kepler and COSMOS boxes), and no claim rests on a VSX check. SIMBAD was used only through the pm bycatch tables; no TAP query was made. Nothing has been sent to any variable-star index.

## Inferred

Injection recovery through the identical frozen screens (signal injected into real ensemble sampling and errors; noiseless-signal injections, so recovery fractions are optimistic): COSMOS primary screen recovers sinusoids of 20 per cent semi-amplitude in 32, 33, 17, 2 and 0 per cent of testable visits at periods 5, 15, 45, 120 and 360 minutes, and 40 per cent in 69, 70, 58, 22 and 4 per cent; box dips of 40 per cent depth (duty 0.25) in 38, 48, 38, 21 and 6 per cent. Amplitudes of 5 and 10 per cent are recovered in 0 per cent of trials at every period, because the COSMOS WD rows are faint (median error 6.3 per cent) and visit spans are only about 13 minutes pooled. Kepler secondary pair screen recovers a 40 per cent, 5-minute sinusoid in 163 of 244 control stars but only 15 per cent at 15 minutes and 5 per cent at 45 minutes. The defensible limits are therefore narrow and tier-specific. In COSMOS there is no catalog-level within-visit excursion at or above the frozen 15 per cent semi-range in any of the 88 primary-testable C1 visits (94 including C2), and the search is sensitive only to changes of roughly 20 to 40 per cent or larger at periods of about 45 minutes or shorter; slower or smaller pulsation (including the few-per-cent, minutes-scale modes typical of ZZ Ceti stars) is entirely unconstrained by these data. In Kepler the frozen primary test is possible for only 4 of 316 target-visits, and pair differences at the 15 to 60 per cent level occur in controls at the same rate as in WD candidates and are mostly detector/blend artefacts at pixel level, so no variability limit below those systematics can be defended there. Periods are not recovered anywhere: within-visit spans and point counts (at most 8 pooled points in COSMOS, 2 to 3 in Kepler) do not support a period claim, and the scramble survey shows the Lomb-Scargle maximum is saturated by construction.

## Confidence

High confidence in the zero claim-ready verdict: it does not rest on the screen alone. No target passes the primary screen in any tier; the only primary passer anywhere is an ensemble control and it fails four independent vetting checks including pixels; the seven Kepler secondary passers fail the two-visit and ensemble rules, four of them also fail pixels, and their rate is not above the disc-dwarf control rate. Confidence in the COSMOS sensitivity fractions is moderate (noiseless injections measure screen sensitivity to catalogue-level signals, not pixel-level efficiency for blends). The Kepler pair systematics are demonstrated on controls and pixels, not inferred from the targets. The dominant unknowns are stated plainly: most Kepler exposures have too few ensemble stars to measure per-exposure offsets (402 of 452 cells), so detector-pair flux-scale differences at the few-per-cent to tens-of-per-cent level cannot be corrected star-by-star in that field.

## Left out

- Hot white dwarfs: the Kepler magnitude window is blind above roughly 10,000 K, and neither pm list is a temperature-complete WD sample; nothing here constrains hot WD pulsators.
- The remaining 8.3 per cent of the Kepler tile not in the preliminary second pass, and any WD candidates the pm velocity-based class rule missed (genuine WDs classed as subdwarfs or disc dwarfs are controls here, not targets).
- Groups below the frozen minima (COSMOS: 44 C1 visit-filter groups with n=1 and many with n=2 to 3; Kepler: all but 4 target-visits for the primary screen). A forced-photometry pair test at n=2 is exactly the secondary screen, whose ensemble rate in Kepler (6.7 per cent) sets the systematic floor quoted above.
- VSX: not checked (no covering on-disk table; no live query made). SIMBAD: bycatch only, no TAP query. Gaia variability and TESS/ground light curves were not used; the scope is the Roman within-visit fluxes.
- The three pixel-ratio-passing Kepler secondary passers named in Measured (J192059.92+511523.9, J192245.93+504553.4, J193346.32+411037.1) are left unresolved for exactly that reason: single visit only, ensemble-blocked, and no third-visit or forced-photometry test in the frozen rules; they are not claimed as variables.
- Pixel and latent checks cover the 9 screen passers only; no claim rests on an unvetted source, and no target without a screen pass was pixel-vetted.
- Cross-visit (epoch-mean) variability is out of scope by design (it is the wave-2 ucdvar design, with its own Kepler/EDFS systematics documented there); within-visit normalisation here makes the present test immune to those cross-visit scale offsets.

## Open questions

- What drives the Kepler pair differences (15 to 60 per cent in about 5 per cent of stars, mostly in visit 0, largely absent in pixels)? The pixel failures point to detector-dependent blending/deblending of neighbours between the two overlapping tile exposures. A per-detector-pair aperture-versus-PSF comparison on the full Kepler catalogue would settle the mechanism and could reopen the pair test.
- Would deeper COSMOS-like revisits (more exposures per visit, or visits hours apart) recover the minutes-scale pulsation this search is blind to at 5 to 10 per cent amplitudes? At the present 6 per cent per-point errors and 13-minute pooled spans, only the largest-amplitude modes are testable.
- Are any of the three pixel-ratio-passing Kepler secondary passers (J192059.92+511523.9, J192245.93+504553.4, J193346.32+411037.1) genuinely variable? A third Roman visit cluster with the same two-exposure geometry, or forced photometry in the existing exposures, would test the repeatability that the frozen rules require.

## Reproduce

The attached code bundle contains the frozen dated rules (with the dated secondary-screen amendment), the target and light-curve builder (read-only pm Level-4 products, with the bucket Level-4 verification), the frozen statistics with ensemble offsets and jitter, the catalogue vetting with scrambles and injections, the pixel and latent-predecessor vetting (range-read Level-2 cutouts, predecessor Level-4 catalogues deleted after use), and the summary/figure script. run_all.sh lists the commands in order (entry text is written from results/summary.txt). Every number in the entry is in the attached tables bundle.
