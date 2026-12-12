---
id: roman-pfac-microlens-search-limits
name: 'Roman commissioning images: microlensing-event search of bright point sources in the PFAC deep field (program 1084), and its limits'
short_description: 'Microlens search of 2,649 PFAC stars: 0 claim-ready; injection-based limits vs timescale'
claim: 'A frozen point-lens matched-filter search (tE 0.7, 1.5, 3, 6, 12, 24 d; u0 0.2, 0.5, 0.9; peak amplitude a>=0.15; SNR>=8; near-peak support on at least 2 dates or, as a separate labelled class, one date in at least 2 filters) was applied to the wave-3 deepvar PFAC light curves (program 1084: 2,649 searchable stars, 328,365 points, 250 exposures over 12 nights 2026-10-01 to 2026-12-07, 66.7 d, five filters; deepvar ensemble corrections and per-filter jitter copied exactly). Real curves pass the frozen screen twice (1 Class A, 1 Class B); within-filter time scrambles pass 0 times and flux-inverted curves pass 7 times, so inverted dips produce more screen passers than the real bumps. Both real passers fail claim-ready vetting: rid 61772 is the documented deepvar/pfaceclipse wild-cell artefact (single date 2026-10-14, no left-side points, chromatic per-filter amplitudes, 38 of 50 own scrambles reach its SNR, pixel fraction outside the frozen window); rid 202038 (tE 1.5 d, u0 0.9, a 0.156, SNR 10.0) is one-sided at the span end (no points left of peak), achromaticity untested (one testable filter), 8 of 50 own scrambles reach its SNR, and its L2 pixel apertures at the two catalogue peak exposures are 41,000 and 16,000 nJy against 322,000-330,000 nJy baseline apertures (pixel fraction -0.91 versus +0.10 expected): the image does not brighten where the catalogue does. Latent-predecessor estimates give 0 fail points for both (maximum 1.0 per cent of deviation for rid 61772; no bright predecessor within 6 px for rid 202038). No microlensing event is claim-ready. Injections (2,400 trials, 150 constant stars x 16 configs, off-grid tE 1, 2, 4, 9 d) recover the frozen screen in 5-53 per cent and screen plus symmetry/achromaticity/leave-max-out in 0-25 per cent, rising strongly with tE; 95 per cent upper limits on the fraction of searched stars with an in-span peak are therefore weak at short tE (no finite limit where headline efficiency is 0) and 0.44-0.81 per cent at tE 9 d.'
claim_type: null-result
status: candidate
kind: microlens-search-limits
moving: false
discoverer: '@pmcao, Anna Cao, Alex Cao'
discovered_date: '2026-12-12'
viewer: data-plot
images:
  cutout: null
  cutout_label: null
  cutouts:
  - src: findings/assets/roman-pfac-microlens-search-limits/screen_plane.png
    label: 'Frozen microlens screen plane (screen-best amplitude a versus SNR, dashed cuts a=0.15, SNR=8) for 2,649 real (blue), scrambled (orange) and inverted (green) curves, a<3 shown. Real passers: 2. Scrambled: 0. Inverted: 7. Most high-SNR points at a>=0.15 have zero points with template h>=0.5 (degenerate off-data peaks) and fail near-peak support, as frozen.'
  - src: findings/assets/roman-pfac-microlens-search-limits/injection_recovery.png
    label: 'Microlens injection recovery (150 constant-star curves per configuration, 16 configs). Solid: frozen screen pass. Dashed: screen plus symmetry/achromaticity/leave-max-out (headline). Recovery rises from 0-11 per cent at tE=1 d to 33-53 per cent (screen) and 14-25 per cent (headline) at tE=9 d, because 12 clustered nights usually miss one or both sides of a short event.'
  - src: findings/assets/roman-pfac-microlens-search-limits/event_lightcurves.png
    label: 'Time-series light curves (per-filter points, black = frozen best point-lens model) for the 2 real screen passers, zoomed around t0. rid 61772: single-date wild cell on 2026-10-14, all near-peak points after t0. rid 202038: last-night rise at the very end of the span (t0 MJD 61379.95, span ends 61381.06), no left-side near-peak points; pixels do not brighten (see text). Neither is a symmetric achromatic event.'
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
- Roman WFI program 1084 (PFAC deep field)
summary_rows:
- label: Stars searched (frozen sample)
  value: 2,649 of 2,656 sample stars; 328,365 points; 250 exposures, 12 nights, 66.7 d
  dim: 'AB 17-22 F158 point-like isolated stars; deepvar curves reused read-only with sha256 in RULES.md; 195 further exposures in the 445-exposure index are not in this curve set'
- label: Frozen screen passers
  value: '2 real (1 Class A, 1 Class B); 0 scrambled; 7 inverted (2 A, 5 B); 52 real diagnostics at SNR>=8 and a>=0.15'
  dim: 'cuts: SNR>=8, a>=0.15, n50>=3 with >=2 points y>=0.3a, Class A (>=2 dates, top date <=70%) or Class B (1 date, >=2 filters); identical screen on controls'
- label: Claim-ready after vetting
  value: '0 of 2 (rid 61772 known wild-cell artefact, fails symmetry/achromaticity/scramble50/pixel; rid 202038 fails symmetry/achromaticity/scramble50/pixel)'
  dim: 'per-star 50 scrambles, L2 pixel apertures, latent predecessors (0 fail points both), Skydex/TNS-mirror/VSX-on-disk/SIMBAD checks below'
- label: Injection recovery (headline = screen + symmetry/achromaticity/leave-max-out)
  value: 'tE=1 d: 0-1.3%; tE=2 d: 2.7-4.0%; tE=4 d: 3.3-12%; tE=9 d: 14-25% (150 per config)'
  dim: 'screen-only recovery 5-53%; precise (t0 and tE) headline recovery at most 16%; off-grid injected tE 1/2/4/9 d, u0 0.3/0.7, a 0.20/0.50'
- label: 95% limits (0 claim-ready, searched sample only)
  value: 'tE=9 d: <0.81% (a=0.20,u0=0.3), <0.63% (0.50,0.3), <0.44% (0.20,0.7), <0.58% (0.50,0.7); tE=4 d best <0.94%; tE=1-2 d mostly 2.8-15.6% or no finite limit'
  dim: '1-0.05^(1/(2649 x headline efficiency)); fractions of searched stars with an in-span event peak; optimistic for long tE (median subtraction not rerun, RULES sec.5)'
credit:
  observed_by: 'Nancy Grace Roman Space Telescope Wide Field Instrument, commissioning program 1084 (PFAC deep field); data processed and served by the Roman Science Operations Center at STScI (MAST). Per-exposure Level-4 light curves reused read-only from the wave-3 deepvar aggregation in this repository.'
  measured_by: '@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Muse Ember 1.1 (AI agent) on the public products'
  found_by: '@pmcao, Anna Cao and Alex Cao, with Muse Ember 1.1 (AI agent)'
data:
  survey: Roman Space Telescope WFI commissioning data, program 1084
  release: First public commissioning release (bucket listing of 2026-12-09)
viewer_data:
  export_pill: No claim-ready microlens in 2,649 PFAC stars; headline recovery 0-25%, best 95% limit 0.44% at tE=9 d
  plot:
    mode: line
    x_label: Injected peak amplitude a_true (tE=9 d, u0=0.7)
    y_label: Fraction passing frozen screen + vet234 (150 injections per point)
    y_ref: 0.5
    series:
    - label: "tE=9 d u0=0.7 headline"
      color: "#257de0"
      points:
      - [0.20, 0.253, 0.0]
      - [0.50, 0.193, 0.0]
    - label: "tE=9 d u0=0.7 screen only"
      color: "#888888"
      points:
      - [0.20, 0.487, 0.0]
      - [0.50, 0.533, 0.0]
    - label: "tE=2 d u0=0.7 headline"
      color: "#e07b39"
      points:
      - [0.20, 0.027, 0.0]
      - [0.50, 0.033, 0.0]
reproduce:
  command: 'bash findings/code/roman-pfac-microlens-search-limits/run_all.sh (from the project root; steps in order: findings/code/roman-pfac-microlens-search-limits/01_microlens.py real/scramble/inverted/inject, findings/code/roman-pfac-microlens-search-limits/02_vet.py , findings/code/roman-pfac-microlens-search-limits/02b_centroid.py , findings/code/roman-pfac-microlens-search-limits/03_figures_summary.py , findings/code/roman-pfac-microlens-search-limits/04_catalogues.py , findings/code/roman-pfac-microlens-search-limits/04b_vsxfix.py , findings/code/roman-pfac-microlens-search-limits/05_make_entry.py ; ranged L2 reads via findings/code/roman-pfac-microlens-search-limits/calio.py; frozen rules findings/code/roman-pfac-microlens-search-limits/RULES.md; tables findings/code/roman-pfac-microlens-search-limits/tables.txt)'
  data_inputs: 'Read-only deepvar PFAC light curves, sample, coverage, ensemble-offset and jitter tables in this repository (hashes in RULES.md); full 445-exposure program-1084 index for latent predecessors; public Roman bucket L2/L4 via ranged reads for the two passers only; Skydex index and TNS mirror in this repository'
---

## Evidence

Rules were frozen 2026-12-12T18:13Z before any microlens fit on real curves (attached as findings/code/roman-pfac-microlens-search-limits/RULES.md): exact deepvar curve set with sha256 (328,365 points, 2,656 stars, 2,649 searchable, re-verified in the run), point-lens grid (tE 0.7-24 d, u0 0.2/0.5/0.9, t0 step min(1,max(0.1,tE/4)) d over the observed span, a>=0.15, SNR>=8), screen classes A (multi-date) and B (single-date cross-filter), claim-ready rules (symmetry, achromaticity, leave-max-out, per-star 50 scrambles, whole-PSF pixels, latent predecessors, catalogues), full-sample scrambled and inverted controls, and 2,400 injections. Corrections copied exactly from deepvar: 5 ensemble-offset cells >=2% divided out (worst 2026-12-06 F087 -5.7%), per-(star,filter) median normalisation, per-filter jitter 1.26-1.66% in quadrature. No image_flags cut. Claim space is only microlens-shaped bumps: the deepvar sine search (0 passes) and pfaceclipse BLS search (0 claim-ready) already screened these curves for other shapes. Two implementation notes are disclosed rather than hidden: (1) the frozen screen-best is the highest-SNR template with a>=0.15, which for 50 of 52 real SNR>=8/a>=0.15 diagnostics is a degenerate template with no points at h>=0.5 (peak in a data gap, extrapolated a): those fail near-peak support as frozen, and the same definition is used for controls and injections, so efficiencies are measured under the identical (conservative) rule; (2) the pixel centroid comparison in absolute pixels is meaningless across dithered exposures on different detectors, so a per-exposure centroid-versus-catalogue offset diagnostic is bundled (02b_centroid output in tables.txt); the pixel fraction test, which is decisive for both passers, is unaffected.

## Measured

- **Real versus controls at the frozen screen.** Real: 2 passers of 2,649 (rid 61772 Class B, rid 202038 Class A); 52 stars reach SNR>=8 and a>=0.15 at their screen-best template. Scrambled (within-filter permutation, seed 20261212): 0 passers (11 at SNR>=8/a>=0.15; maximum SNR 100.9, degenerate wild points). Inverted (y to -y): 7 passers (2 A, 5 B; 274 at SNR>=8/a>=0.15), including the documented artefacts rid 61772, 819559 and 99675 inverted. An inverted ensemble out-passing the real data means the screen passers are dip/wild-cell driven, not a bump population. No real passer passes symmetry+achromaticity+leave-max-out (vet234 = 0 real, 0 scrambled, 2 inverted).
- **rid 61772 (RA 264.14273, Dec 73.26974; tE 0.7 d, u0 0.2, t0 MJD 61327.10, a 0.424, SNR 86.5, Class B).** All 22 h>=0.5 points are on 2026-10-14 (3 filters, 3 cells); symmetry fails (0 left, 31 right at h>=0.3); achromaticity fails (per-filter amplitudes: F087 0.874, F158 0.100, F184 0.074 against a=0.424); 38 of its 50 own scrambles reach or exceed SNR 86.5 (maximum 204.4, p=0.76); pixel fraction 0.55 versus 0.27 expected (outside the frozen 50% window; per-exposure F087 apertures 254,307 nJy at peak versus 227,878/224,882 nJy baseline). This is the wild-cell artefact already documented by deepvar and pfaceclipse for this rid and is excluded from re-claim by the frozen rules. Latent: 0 fail points, maximum estimated latent 1.0% of the point deviation.
- **rid 202038 (RA 263.12676, Dec 73.36423; tE 1.5 d, u0 0.9, t0 MJD 61379.95, a 0.156, SNR 10.0, Class A).** Only 3 h>=0.5 points (2026-12-06 F087 and 2026-12-07 F158, both at the end of the 66.7 d span); symmetry fails (0 left, 3 right); achromaticity untested and therefore failing (one testable filter, F087 amplitude 0.112); leave-max-out SNR 5.87 passes; 8 of 50 own scrambles reach SNR 10.0 (p=0.18). Pixels fail decisively: aperture fluxes at the two catalogue peak exposures are 40,960 nJy (F158, catalogue 406,611 nJy) and 16,000 nJy (F087, catalogue 210,102 nJy, catalogue aper02 only 6,799 nJy) against baseline apertures 322,318 and 329,583 nJy (catalogue about 351,000 nJy): pixel fraction -0.91 versus +0.10 expected. The catalogue psf_flux at the peak position does not describe the image. Latent: 0 fail points (no source within 6 px in either predecessor catalogue for the peak points; brightest-predecessor flux NaN, recorded).
- **Injections.** Off-grid events (tE_true 1/2/4/9 d, u0_true 0.3/0.7, a_true 0.20/0.50, t0 uniform in-span, 150 verified constant stars x 16 configs = 2,400) through the identical screen: screen pass 5.3% (tE1,a0.2,u0.3) to 53.3% (tE9,a0.5,u0.7); headline (screen + symmetry + achromaticity + leave-max-out) 0% in three tE=1 configs and 25.3% at best (tE9,a0.2,u0.7); precise t0/tE recovery within headline at most 16%. Short events usually peak in the 12-night-cluster gaps or have near-peak points on one side only, so the frozen symmetry/support cuts reject them: the limits below inherit that. Injections are added to median-subtracted y without rerunning median subtraction, so long-tE recovery is optimistic, as stated in the frozen rules.
- **Catalogue checks (2026-12-12).** Skydex (10 arcsec, index 2026-12-12): rid 61772 matches a PFAC T-dwarf table row at 0.02 arcsec (plus dust-lane and grism table rows at 5.2 and 8.4 arcsec): position coincidences with other search tables, not a variable identification; rid 202038 has no Skydex match. TNS mirror via the Fink copy (control returns AT 2026amvp as required): 0 objects within 10 arcsec of either passer. VSX: NOT CHECKED per-object for PFAC: comment-aware reparse of the on-disk bulge/LMC VSX tables (368,570 rows) finds 0 rows in the PFAC box; the first parse in 04_catalogues.py returned rows=0 because of VizieR comment headers and is superseded by the corrected count in the bundle. SIMBAD: NOT CHECKED: Harvard TAP Sirius control returned HTTP 400, so per-object queries were not trusted. Nothing has been sent to VSX, SIMBAD, TNS or MPC.

## Inferred

Zero claim-ready events in 2,649 searched stars gives 95% limits of 1-0.05^(1/(2649 x eff)) with eff the headline injection efficiency: below 0.44% at tE=9 d, u0=0.7, a=0.20 (eff 0.253), 0.58-0.81% for the other tE=9 configs, below 0.94% at best at tE=4 d, 2.8-4.2% at tE=2 d, and no finite limit at tE=1 d where a=0.50/u0=0.3 and a=0.20/u0=0.7 headline efficiency is 0 (15.6% at tE=1,a=0.5,u0=0.7, eff 0.007). These are limits on the fraction of searched bright point sources showing an in-span event of each injected shape, not on the Galactic microlensing rate. The cadence (12 clustered nights in 66.7 d) and wild catalogue cells dominate: the inverted control out-passes the real data at the frozen screen, and both real passers are catalogue artefacts that pixel apertures reject (for rid 202038 the image flux at the catalogue peak position is 8-20x below baseline while the catalogue claims a brightening). A pixel-level (rather than catalogue-level) search, or the 195 additional exposures in the full index, would be needed for a sensitive short-tE census; neither is in the frozen claim space of this search.

## Confidence

High confidence that no event in the searched sample passes the frozen claim-ready rules: both screen passers fail at least three independent frozen rules (symmetry and achromaticity from the catalogue curves alone, own-scramble tests, and pixel apertures), one is a previously documented artefact excluded by the frozen rules, and scrambled controls produce no passers while inverted controls produce seven. Moderate-to-low confidence in the short-tE limits, which rest on measured injection efficiencies of 0-4% at tE<=2 d (small-number counts: 0-6 of 150 per config); the tE=9 d limits (efficiency 14-25%, 21-38 of 150) are better measured. The screen-best degeneracy disclosed in Evidence makes all efficiencies conservative relative to a support-restricted template choice, which was not adopted because the rules were frozen before any fit.

## Left out

- The 195 imaging exposures of the full 445-exposure program-1084 index not in the cached 250-exposure deepvar set; events peaking in the gaps of the 12-night cadence, tE below 0.7 d or above 24 d, peaks outside the observed span, finite-source and blend-diluted shapes (a chromatic blend fails achromaticity by design), and stars outside the frozen deepvar sample (fainter than AB22, brighter than AB17, extended, crowded, or low coverage).
- Periodic (sine) and eclipsing signals: already searched on these curves by deepvar (0 passes) and pfaceclipse (0 claim-ready); a bump better explained as periodic/eclipsing is reported as such, not claimed as microlensing.
- VSX and SIMBAD per-object checks for PFAC (see Measured: on-disk VSX does not cover the box; SIMBAD TAP control failed HTTP 400). Pixel vetting used ranged L2 reads of the needed exposures only (4 per passer), nothing retained; latent predecessors were L4 catalogues deleted after measurement (22 predecessor rows bundled; rows with no source within 6 px recorded as NaN flux with status ok).

## Open questions

- What links the wrong psf_flux values at rid 202038 on 2026-12-06/07 (catalogue 210,000-407,000 nJy at a position whose image aperture is 16,000-41,000 nJy and whose own aper02 is 6,800-14,100 nJy)? The same linkage audit suggested by deepvar/pfaceclipse for the wild cells would settle whether these are mosaic-step mislinks.
- Would a support-restricted screen-best (requiring h>=0.5 points in the template score) recover injected short-tE events at materially higher efficiency than the frozen degenerate-best definition measured here (5-11% screen at tE=1 d)? The injection table bundled here allows that comparison without rerunning the search.
- Would the 195 additional exposures in the full 445-exposure index, searched at pixel level, reach the sensitivity the catalogue-level frozen screen lacks at tE<=2 d?
