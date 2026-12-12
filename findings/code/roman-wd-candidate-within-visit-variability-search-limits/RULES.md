# muse_wdvar RULES — frozen 2026-12-12 17:35 UTC (BEFORE any variability measurement)

Search: short-timescale (within-visit, minutes-to-hours) variability — pulsation /
eclipse-scale — of white-dwarf CANDIDATES taken read-only from the existing pm
products (work/pm), in within-visit Roman L4 fluxes. This search does NOT re-claim
the white dwarfs themselves and does not re-derive their classification. Distinct
from wave-2 ucdvar (ultracool targets, epoch means across visits) and from the
published LMC pulsating white dwarf (Skydex PR 539, roman-j052051-691151-pulsating-
white-dwarf-candidate, program 1018 high-cadence LMC series — different field and
cadence; named here only as a boundary).

Inherited caveats (stated wherever results are reported):
- pm Kepler list is PRELIMINARY: second pass complete for 91.7% of the tile area
  (work/pm/HANDOFF.md; kepler_p1 products). The full-tile final run is not used.
- Kepler magnitude window is BLIND to white dwarfs hotter than ~10,000 K
  (progress.md 4a; pm HANDOFF pitfall (a): only 332/2,191 SIMBAD WDs on the
  footprint survive the window). A null here does not cover hot WDs.
- COSMOS final list is the published pm result (PR 532/533 subset in
  work/pm/cosmos/products/cosmos_candidates_final.csv); its WD nature is pm's
  classification and is not re-claimed or re-tested here.
- Kepler WD-class circularity (wave-1 runaway A1, work/muse_runaway/RULES.md):
  the Kepler "white dwarf candidate" / "white dwarf or extreme subdwarf candidate"
  classes are derived FROM velocities (pm code 50: v_ms thresholds). Kepler
  targets below are therefore "WD candidates" only, never confirmed WDs.

Resource rule (task prompt): cap **1 computing worker**; launch only while
1-minute load < 26 (re-checked per launch); keep 1 core on kurn free;
`nice -n 19 ionice -c3`; OMP/OPENBLAS/MKL/NUMEXPR threads = 1 set BEFORE numpy/scipy
import; <= ~20 GB/process. Folders ONLY: code/muse_wdvar/, work/muse_wdvar/,
skydex/muse_wdvar/. No git/PRs/submissions; nothing to AAVSO VSX. SIMBAD/VSX only
via on-disk bycatch tables or TAP with a must-return control; failures recorded
as "not checked".

## 1. Target tiers (frozen; rows as in source files)

- Tier C1 (primary, COSMOS final): rows of
  work/pm/cosmos/products/cosmos_candidates_final.csv with cls == "WD" (59 rows
  expected). Position = ra/dec (Roman epoch).
- Tier C2 (secondary, COSMOS final): cls == "white dwarf or halo subdwarf
  (ambiguous)" (3 rows). Reported separately, never merged into C1 counts.
- Tier K1 (Kepler second pass): rows of
  work/pm/kepler_p1/products/kepler_candidates.csv with class in
  {"white dwarf candidate" (25), "white dwarf or extreme subdwarf candidate"
  (133)} = 158 rows. Position = rra/rdec (Roman epoch). Class column kept per
  target so the two sub-classes are always separable.
Expected total targets: 59 + 3 + 158 = 220. The FULL frozen lists are searched
(no brightest-few truncation); targets with too few in-visit points are counted
untestable, not dropped silently.

## 2. Epoch inventories (from exposure indexes on disk; Roman only)

- COSMOS (prog 1049): work/pm/cosmos/exposures.csv, 48 exposures, 3 visit epochs
  (epoch 0 MJD 61337.44, epoch 1 MJD 61356.03, epoch 2 MJD 61382.11; dates
  2026-10-24 / 11-12 / 12-08). Per epoch: 8 F062 + 8 F158, in two pointing groups
  of 4 sequential exposures each (cadence ~0.0013 d ~ 110 s, exptime 60.09 s), so
  a within-visit per-filter sequence is ~4 points spanning ~6 min per pointing,
  ~12 F062/F158 points spanning ~25 min if both pointings cover the target.
  The build script tabulates the actual per-target counts.
- Kepler (prog 1087): 988 F146 exposures; per-exposure catalogues in
  work/pm/kepler1087/roman/ (pm's cache) with times/footprints in
  work/pm/kepler1087/footprint_det.csv. Visit clusters = MJD clusters separated
  by > 2 d (expected 2026-10-09/10 and 2026-11-03; script inventories actual
  clusters before testing). A target is testable only in exposures whose detector
  footprint contains it; per-visit point counts are tabulated before any test.

## 3. Photometry (frozen)

L4 fluxes at catalogue positions, matched per exposure-detector to the nearest
catalogue detection within 1.0 arcsec of the target position.
- Kepler: pm per-exposure parquets (work/pm/kepler1087/roman/<exp>_f146.parquet),
  columns ra_psf/dec_psf/psf_flux/psf_flux_err/det/image_flags/psf_flags.
  Non-finite position/flux rows are dropped before matching (ucdvar lesson).
- COSMOS: pm aggregated detections work/pm/cosmos/roman_det.parquet (columns
  lab/ie/det/filt/epoch/xi/eta/mag/sn/image_flags; lab == roman_master rid,
  linked exactly as in code/muse_ucdvar/01_build_lc.py pm_det_lc), flux from mag
  (AB = 31.4 - 2.5 log10 flux_nJy), err = flux/sn. Verification (frozen, run in
  build before statistics): for >= 6 (exposure,detector) combos that contain a
  C1/C2 target, the bucket L4 psf_flux/psf_flux_err (fetched via code/s3util.py
  pattern, deleted after use) must reproduce the roman_det mag/sn for that
  target to within 0.02 mag / 5% in sn; the outcome is recorded. If it fails,
  COSMOS photometry is rebuilt from bucket L4 for the needed combos only and the
  change is a dated amendment.
Match verification (before variability statistics): (a) known-pair arcsec check —
the Kepler CPM pair Roman J190116.26+381809.4 / J190116.41+381812.0 (pm HANDOFF:
3.1 arcsec apart, both WD candidates) must give 3.1 +- 0.3 arcsec with the same
haversine/extent code used for matching (units are arcsec, not degrees);
(b) median matched separation per tier reported (must be << 1 arcsec);
(c) COSMOS: C1/C2 target Roman position vs its master position (roman_master
nearest rid) separation recorded per target.
Unmatched exposures are recorded per target (coverage table), never treated as
zero flux or non-detections.
Point used iff flux, err finite, err > 0, separation < 1.0 arcsec, sn >= 3.
NO image_flags cut in the primary analysis (OTHER_BAD_PIXEL lesson); fractions of
points carrying bit 30 (1<<30) and bit 0 are measured and reported per tier.

## 4. Per-visit ensemble offsets and jitter (frozen; deepvar/ucdvar lessons)

Within a visit, exposures may carry flux-scale offsets (dither/detector changes;
ucdvar found field-wide per-visit/per-epoch offsets in other fields — those were
cross-visit; here only WITHIN-visit exposure-to-exposure offsets are corrected,
and cross-visit scale differences cancel by normalising per visit).
Before the search, per (visit, filter, exposure): ensemble offset = median over
ensemble stars (section 6) of flux / (star's median flux in that visit-filter) - 1.
Handling (frozen, as deepvar sec. 3): |offset| < 0.02 no correction;
0.02 <= |offset| < 0.10 divide points by (1+offset); |offset| >= 0.10 exclude
that exposure from the primary search and count it. Offset table kept; passers
must also pass on uncorrected points (section 5.5).
Errors: catalogue errors are known to be underestimated (deepvar). dy_total =
sqrt(dy^2 + jitter^2) where jitter per (field,filter) is the robust excess scatter
of ensemble stars about their per-visit medians (MAD sigma minus median dy in
quadrature, floored at 0), computed and recorded before the target search runs.
All chi2/LS statistics use corrected fluxes and dy_total.

## 5. Statistic and frozen cuts (within-visit primary)

Groups: per target x visit: (i) per-filter groups, (ii) pooled group = fluxes
normalised by the per-(visit,filter) median (y = flux_corr/median - 1,
dy = dy_total/median), Kepler F146 is the only filter.
- chi2_const: weighted chi-square of the group about its weighted mean (dof n-1),
  p-value from chi2 with dy_total.
- frac_range = (max-min)/(2*median) for the group (semi-amplitude proxy).
- Lomb-Scargle (astropy, fit_mean=True) on the pooled group when n >= 6:
  grid P from 2x median cadence to 2x visit span (minutes-hours regime),
  df = 1/(10*T_span) capped at 4000 frequencies; record best P/power, Baluev FAP,
  semi-amplitude A from the model evaluated at the star's own sampled times
  (deepvar bug lesson), phase coverage (fraction of 10 phase bins occupied).
  LS with n < 6, or phase coverage < 0.5, is diagnostic only, never a pass basis.

Screen pass (per group, frozen, all required):
- per-filter group: n >= 4, chi2_const p < 1e-4, frac_range >= 0.15, and >= 2
  points deviating > 3.5 sigma (dy_total) from the group mean with the same sign.
- pooled group: n >= 6, chi2_const p < 1e-4, frac_range >= 0.15, same 2-point rule;
  LS support recorded but not required at screen stage.

Claim-ready variable (frozen, ALL required):
1. Screen pass in >= 2 independent visits (pooled or per-filter), OR screen pass
   in 1 visit in BOTH filters independently (COSMOS) / pooled group with LS
   phase coverage >= 0.5 (Kepler), AND odd/even exposure split-half replication
   within the passing visit(s): chi2_const p < 0.01 in both halves with the same
   sign of the largest deviation.
2. Scramble control: 500 scrambles of fluxes over the group's times (seed
   20261212); empirical p for the LS maximum power (pooled groups) < 0.01.
   (Scrambling times does not change chi2_const; chi2 claims rest on the
   ensemble control, item 5, not on scrambles.)
3. Flag sensitivity: screen still passes excluding bit30/bit0 points.
4. Per-filter consistency where available (COSMOS): the passing excursion is
   present (same-sign > 2.5 sigma mean deviation) in the other filter of the
   same visit, or the other filter has no usable points (stated).
5. Ensemble false-alarm: identical screen on the control ensemble (section 6)
   per tier field gives pass rate < 1% of tested control groups; if >= 1%,
   no claim is made for that tier regardless of individual p-values.
6. Ensemble-offset sensitivity: screen still passes on uncorrected fluxes
   (binding only if any correction/exclusion in section 4 touched the group).
7. Pixel spot-check passed and latent-predecessor test passed or shown
   numerically negligible (section 7).
8. Catalogue checks (section 7): known-variable match flags the object as known;
   unchecked catalogues recorded as not checked.

## 6. Controls and injections (frozen)

- Field non-WD ensemble, same magnitudes, identical code:
  COSMOS: from work/pm/cosmos/roman_master.parquet, point-like (ext low, as in
  pm master) sources with median F158 (or F062) magnitude within 0.75 mag of a
  C1/C2 target's median and >= 8 det rows, capped at 300, seeded RNG 20261212;
  plus the 14 non-WD cosmos_candidates_final rows (UCD/M/T) as named controls.
  Kepler: disc-dwarf class rows of kepler_candidates.csv (249) matched
  identically in F146 (n per visit will mostly be 1-2; the ensemble then bounds
  the testable subset, stated plainly).
  Ensemble stars receive the same per-exposure offset correction and jitter.
- Scrambles: section 5.2 for every screen passer (LS); plus, for the pooled
  COSMOS sample, 5 time-scrambles per ensemble star through the identical LS
  screen to give the scramble-maximum distribution.
- Injections: into ensemble-star light curves (real times/errors, fluxes replaced
  by median + sinusoid): fractional semi-amplitudes 0.05/0.10/0.20/0.40 at periods
  5, 15, 45, 120, 360 min (random phases, seed 20261212), injected per visit into
  the real within-visit sampling of each field. Recovery = fraction passing the
  frozen screen (per visit), reported per period/amplitude/field. Also box dips
  (depth 0.20/0.40, duty 0.25) at the same periods for eclipse-scale sensitivity.

## 7. Vetting of passers (frozen triggers)

Pixel spot-check trigger: every screen passer. Up to 6 exposures: 2-3 most
deviant (same-sign) and 2-3 quietest exposures of the passing visit(s), L2 cal
cutouts by ranged reads only for the needed exposures, deleted after use.
Pass iff aperture flux (r = 4 px, border-median background) change between
deviant and quiet exposures has the catalogue sign and is within 50% of the
catalogue fractional change; single point source at the catalogue position;
no neighbour within 1 arcsec accounting for the change; centroid offset
bright-vs-quiet < 0.3 arcsec.
Latent-predecessor test (adapted from code/transients2/21_latent_check.py, read
and copied, not edited): for the up-to-8 most deviant points of each passer, the
1-2 preceding exposures on the same detector (any program/filter, from the
full exposure indexes on disk) — look within 6 px of the candidate pixel for the
brightest source; estimated latent = 1.2e-4 x predecessor flux (back-1) +
0.19x that again (back-2). FAIL only if estimated latent >= 20% of the point's
deviation from the star's visit median; otherwise record numbers and PASS.
This test is REQUIRED for any claim resting on a single visit (section 5.1
single-visit branch) and is run and reported for all passers.
Catalogue checks: Skydex index via code/skydex/match.py for every passer;
SIMBAD only via on-disk bycatch (pm list_known / cosmos known columns) or a TAP
cone with a must-return control (Harvard mirror), failures = "not checked";
VSX only if an on-disk bycatch table covering the field exists, else "VSX not
checked". Nothing to VSX/TNS/MPC/AAVSO.

## 8. Outputs and draft rule (frozen)

Tables in work/muse_wdvar/results/: targets, epoch inventory, per-target counts
per visit, light curves (long form), ensemble offsets, jitter, per-group
statistics, screen passers, ensemble/scramble/injection results, vetting
outcomes; figures in work/muse_wdvar/figs/ (folded/light curves for every
passer, offset panel). HANDOFF.md kept current.
Draft in skydex/muse_wdvar/ only for variables passing section 5 (+7), claiming
VARIABILITY only (WD-candidate status remains pm's classification; COSMOS WDs
already published PR 532/533 are flagged as such, never re-claimed); else a
scoped limits entry (per-tier amplitude sensitivity from sections 4/6) if the
coordinator decides. Any draft: default three-name credit per AGENTS_COMMON
2026-12-11; staging proven (grep-before-sed planted test, scratch dry-run,
offline validator); limits <= 95 files, < 4 MB total, <= 500 KB/file,
<= 150 KB/image, short_description <= 120 chars; staging script fails if limits
exceeded. No git/PRs by this search.

## Amendments
- 2026-12-12 ~17:45 UTC (BEFORE any variability statistic; after the build
  script reported only point COUNTS per visit-filter): the frozen n>=4
  (per-filter) / n>=6 (pooled) minima would leave most groups untestable —
  COSMOS per-visit-filter groups are mostly n=2 (script 01 count table), and
  Kepler per-visit groups are mostly n=2 (two overlapping tile exposures per
  visit cluster). Added SECONDARY diagnostic screen (does not replace the
  primary screen above; every secondary result is labelled as such):
  group n>=2, chi2_const (dy_total) p < 1e-5, frac_range >= 0.15, and the
  largest deviation > 4 sigma. A secondary-screen pass is claim-relevant
  ONLY if it repeats in >= 2 independent visits AND the identical secondary
  screen on the control ensemble (section 6) passes at < 1% of tested
  groups; single-visit secondary passes are reported as unresolved
  candidates for vetting (section 7), never as variables. No primary
  threshold is loosened.
