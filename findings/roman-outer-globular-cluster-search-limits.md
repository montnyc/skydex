---
id: roman-outer-globular-cluster-search-limits
name: "Outer globular-cluster search at 35-250 kpc around four nearby galaxies: limits"
short_description: "Outer GC search at 35-250 kpc around four galaxies: no excess; scoped limits"
claim: "Frozen outer globular-cluster search around NGC 1433, NGC 3213, NGC 7145 and PGC 028923 (35-250 kpc design; headline 35-70 kpc against the adjacent 70-120 kpc control where the 300-450 kpc control annulus is uncovered) finds no excess: headline excesses -159+-58, -93+-23, -43+-33, -9+-20 sources, no target meets the pre-set criteria, and the 95 pct limits in the headline signal region are N below 120, 47, 104, 83 (S_N below 2.9, 3.8, 1, 7.6), with per-target coverage and searched radii stated in the entry and attached tables."
claim_type: null-result
status: candidate
kind: globular-cluster-search-limits
moving: false
discoverer: "@pmcao, Anna Cao, Alex Cao"
discovered_date: "2026-12-12"
viewer: figure
images:
  figure: findings/assets/roman-outer-globular-cluster-search-limits/outer_radial_excess.png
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
  value: "-159+-58, -93+-23, -43+-33, -9+-20 (target order NGC 1433, NGC 3213, NGC 7145, PGC 028923; signal and control per target in the per-target lines and attached limits table)"
  dim: "counts vs scaled control 678/837.1, 251/343.6, 666/708.5, 275/283.6; signal coverage 0.43, 0.69, 0.95, 1.00; searched radii 35 kpc, 70 kpc, 120 kpc, 180 kpc"
- label: 95 pct limits, GCs passing point cuts in the headline signal region
  value: "N below 120, 47, 104, 83; S_N below 2.9, 3.8, 1, 7.6 for the headline signal region of each target"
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

- NGC1433 (FALLBACK A2: signal 35-70 kpc vs adjacent 70-120 kpc control): excess -159+-58 (counts 678 vs 837.1 expected; control count 265; signal coverage 0.43; control coverage 0.05); searched radius 35 kpc; peak+-1 mag excess on the A2 pair -70+-46; fallback offsets usable 0 (mean nan, sd nan for the 35-70 annulus, coverage-corrected; real corrected 1585.9); A-prime 35-250 sample count 943 at coverage 0.034 (no valid A-prime excess). Colour-scramble diagnostic mean 623 (diagnostic only).
- NGC3213 (FALLBACK A2: signal 35-70 kpc vs adjacent 70-120 kpc control): excess -93+-23 (counts 251 vs 343.6 expected; control count 462; signal coverage 0.69; control coverage 0.36); searched radius 70 kpc; peak+-1 mag excess on the A2 pair -73+-17; fallback offsets usable 12 (mean 388.8, sd 12.8 for the 35-70 annulus, coverage-corrected; real corrected 364.9); A-prime 35-250 sample count 1618 at coverage 0.238 (no valid A-prime excess). Colour-scramble diagnostic mean 1528 (diagnostic only).
- NGC7145 (FALLBACK A2: signal 35-70 kpc vs adjacent 70-120 kpc control): excess -43+-33 (counts 666 vs 708.5 expected; control count 1202; signal coverage 0.95; control coverage 0.62); searched radius 120 kpc; peak+-1 mag excess on the A2 pair -31+-26; fallback offsets usable 12 (mean 743.1, sd 46.9 for the 35-70 annulus, coverage-corrected; real corrected 699.5); A-prime 35-250 sample count 3844 at coverage 0.316 (no valid A-prime excess). Colour-scramble diagnostic mean 3499 (diagnostic only).
- PGC028923 (FALLBACK A2: signal 35-70 kpc vs adjacent 70-120 kpc control): excess -9+-20 (counts 275 vs 283.6 expected; control count 610; signal coverage 1.00; control coverage 0.83); searched radius 180 kpc; peak+-1 mag excess on the A2 pair -16+-17; fallback offsets usable 12 (mean 252.6, sd 27.9 for the 35-70 annulus, coverage-corrected; real corrected 275.0); A-prime 35-250 sample count 2034 at coverage 0.479 (no valid A-prime excess). Colour-scramble diagnostic mean 2205 (diagnostic only).

Offset control status: NGC1433: offset control FAILED (0 usable centres); NGC3213: 12 usable offset centres; NGC7145: 12 usable offset centres; PGC028923: 12 usable offset centres. The colour-permutation control is a diagnostic only, as in the parent search (it cannot test radial concentration). The pre-set pass criteria for a credible outer GC system (headline excess at least 5 sigma over its designated control; peak+-1 mag excess at least 3 sigma on the same pair; real count above mean+3 sd of the offset centres, requiring at least 8 usable offsets) are met by no target, so no individual globular cluster is claimed and no pixel-level candidate claim is made from counts alone; GC-box members in the outer region are tabulated in the analysis outputs for provenance only. Known-object status: no source is claimed, so no per-candidate catalogue cone was run in this extension; the parent centre-cone SIMBAD checks and the failure recorded there (a type-filtered catalogued-GC query was rejected by the TAP service, recorded as not checked in PR 739) are inherited unchanged. Fallback caveat: for A2 targets the 70-120 kpc control may itself contain outer-halo GCs if a system extends past 70 kpc, which biases the fallback excess low; a fallback non-detection therefore does not exclude an extended halo, and the A2 limits are limits against that adjacent-annulus background.

## Sensitivity, limits, and caveats

Catalogue-level injection recovery within the +-1.5 mag GCLF window is inherited from the parent search (20000 injected sources per target): 0.999 (NGC 1433), 0.993 (NGC 3213), 0.944 (NGC 7145), 0.702 (PGC 028923). The outer annuli lie on field sky, not on the bright galaxy body, so the parent inner-galaxy point-cut caveat (most catalogue sources inside 2-10 kpc fail the point cuts on galaxy light, unmeasured at pixel level) does not apply at 35 kpc and beyond; the inherited caveats that do apply are the field point-source completeness of the frozen cuts as catalogued, the adopted GCLF peak uncertainty (+-0.7 mag, factor of order two for the far targets), and distance errors (largest for PGC 028923).

95% upper limits (excess floored at zero plus 1.645 conservative sigma, divided by recovery times covered fraction times 0.789; conservative sigma is the larger of the Poisson sigma and, where at least 8 offsets exist, the offset scatter with the scaling stated in the rules) are N below 120, 47, 104, 83 in the headline signal region of each target and S_N below 2.9, 3.8, 1, 7.6. For fallback targets the headline is the covered-area limit for 35-70 kpc without coverage extrapolation; the extrapolated value is tabulated alongside in both cases. S_N uses the parent M_B values as an M_V proxy, as in PR 739, and each limit applies only to its headline signal region (35-250 kpc for A-prime targets, 35-70 kpc for fallback targets), not to any total GC system.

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
