# muse_pfaceclipse RULES — frozen 2026-12-12, BEFORE any BLS search on real curves

Search: Box Least Squares (BLS) eclipsing-binary search on the wave-3 deepvar
PFAC light curves (program 1084). This is the method the deepvar sine (Lomb-
Scargle) search lacked for narrow eclipses. Headline comparison (deepvar,
work/muse_deepvar/results/summary.txt, injections_eclipse.csv): box eclipses
with 5% duty cycle and depth 0.5 passed the deepvar sine screen in only
33-37% of trials (P=1.7/3.5/9 d) and at the correct period in at most 1.3%.
This search must beat that, quantified identically (same injection recipe,
same constant-star subset where reproducible; see section 5).

Machine rules (task brief, wave-5): **1 computing worker**, start it only
while 1-minute load < 26 (re-checked before launch), keep 1 core on kurn
free, `nice -n 19 ionice -c3`, OMP/OPENBLAS/MKL/NUMEXPR threads = 1 set
before numpy/scipy import, no process above ~20 GB. Folders ONLY:
code/muse_pfaceclipse/, work/muse_pfaceclipse/, skydex/muse_pfaceclipse/.
Read/copy deepvar outputs only; never edit them; do not re-run their sine
search. No git/PRs/submissions; nothing sent to VSX/SIMBAD/etc.

## 1. Exact curve set reused (provenance, hashes recorded 2026-12-12)

Read-only inputs from work/muse_deepvar/results/ (sha256):
- lightcurves.parquet 1eca35e29a93fa9b3483677be80c89cd42aad946d9919b74cb0a7d71de610a8d
  (328,365 points; columns rid,ra,dec,ie,exp,date,mjd,filt,epoch,det,x_psf,
  y_psf,flux,err,sn,aper02,aper02_err,image_flags,psf_flags,sep)
- sample.csv 7e5f1ebd33a44e3c4929ca8a9f739a560ecd3e41ce2eab7346433205736200f5
  (2,656 frozen-sample stars)
- lc_coverage.csv b93d6734c834aed0dab70c3f5cb98f3fe502d88c8d3fcec149e83fcb449c9d71
  (2,649 searchable == True; 7 fail coverage)
- ensemble_offsets.csv 7456f6c1195192e928f47913499750099e665b92aadd9b429127c9436d6b11ce
- jitter.csv 8cbe20fcb6c8e4534214b6a20a860f4adc4ee5cae296aeb62a56a7b310d7b3c6
- ls_all.csv 5a288c52a6f232953f5ec45fdd12d05bc8d990f62e75b7b408e8049cf014a207
  (deepvar HANDOFF/RULES sha:
   RULES.md 2a03ce2c6918f6fc1ad3a45eab3a0e9381608baf490ec3e5059e11118dccb46f,
   HANDOFF.md 9466dd76ebb91fb5f7c4108d70b52ed063f645cadcc177f902c52ea50dcf482c)
Deepvar facts from HANDOFF/RULES (not re-derived): 250 exposures, 12 nights
2026-10-01..12-07, F087-F184, MJD 61314.33-61381.06 (T=66.73 d), median
123 points/star. Verification in this search: counts are re-read and must
match 328,365 points / 2,656 rids in parquet, 2,649 searchable; any mismatch
stops the run and is reported.

Corrections applied EXACTLY as deepvar 02_search.py (copied logic, not
reinvented):
- ensemble-offset correction: for (date,filter) cells with |offset| >= 0.02
  in ensemble_offsets.csv, flux and err divided by (1+offset); no cell
  >= 0.10 (none excluded). 5 cells corrected (worst 2026-12-06 F087 -5.7%).
- per-(rid,filter) median of corrected flux; y = fluxc/med - 1.
- dy = errc/med; total error dyt = sqrt(dy^2 + jitter_filt^2) with jitter
  from jitter.csv (F087 0.01660, F106 0.01632, F129 0.01466, F158 0.01465,
  F184 0.01259).
- No image_flags cut in the primary analysis (OTHER_BAD_PIXEL lesson).
- Searchable set = lc_coverage.csv searchable==True (2,649 stars), each
  also required >=40 points, >=6 dates, >=3 filters with >=5 points
  (deepvar RULES sec.4; already encoded in searchable).

## 2. BLS implementation (frozen)

Library: astropy 8.0.3 BoxLeastSquares, present in .venv (verified
2026-12-12 before freezing; no new installs). Objective 'snr' (peak power
is a signal-to-noise ratio). Astropy requires max duration < min period,
so the grid is run in 4 period bands, each a frequency grid with
df = 1/(10*T), T = max(mjd)-min(mjd) of the curve set (66.73 d):
- P 0.30-0.80 d, durations [0.01, 0.02, 0.04, 0.08] d
- P 0.80-2.00 d, durations [0.02, 0.04, 0.08, 0.16, 0.32] d
- P 2.00-6.00 d, durations [0.04, 0.08, 0.16, 0.32, 0.64] d
- P 6.00-30.0 d, durations [0.08, 0.16, 0.32, 0.64, 1.28] d
Band peaks are combined by maximum SNR (same objective, so comparable).
Per star recorded: best period, SNR power, duration, transit_time, and
compute_stats depth/depth_err, depth_odd/depth_even, depth_half,
per-transit counts. A synthetic-data API/timing probe (unrelated random
times) was run before freezing to confirm the API and band handling; it
examined no real light curve and no survivor.

## 3. Frozen pass cuts (screen; all required)

Applied identically to real, control and injection curves:
1. BLS SNR power >= 10.
2. depth >= 0.20 (fractional dip in y units).
3. depth / depth_err >= 10.
4. n_in_eclipse >= 6 points inside the best box (phase within duration/2
   of transit centre, wrapped).
5. >= 2 distinct UTC dates among in-eclipse points (wild-cell guard:
   deepvar diagnostics showed whole (date,filter) cells shifted by
   -89%..+103% for single visits; a single date can never pass).
6. >= 2 distinct eclipse cycles among in-eclipse points.
7. >= 2 distinct dates each contain at least one in-eclipse point with
   y <= -0.5*depth (deep point on at least two nights).
8. No single date contributes > 70% of in-eclipse points.
9. Odd-even consistency: using compute_stats depth_odd/depth_even at the
   best ephemeris, if both parities have >= 2 in-eclipse points then
   min/max parity depth >= 0.30 and the shallower parity depth >= 0.08
   (allows unequal primary/secondary when BLS folds at P/2, rejects a
   one-parity artefact). If a parity has < 2 points it is recorded as
   untested-by-parity, not passed silently.
Single-event class: objects failing cuts 5-8 but with SNR >= 10 and
depth >= 0.20 are recorded as single-event diagnostics only. They are
NOT candidates and trigger no claim (task requirement of >= 2 dates
overrides a single-event class for candidacy).

Claim-ready (additional, post-screen vetting, all required to draft a
candidate claim): (a) per-star scramble test — 50 within-filter time
scrambles of that star, none reaching the real SNR (p < 0.02);
(b) folded curve viewed and in-eclipse presence confirmed on >= 2 dates
by eye/table; (c) pixel vetting (sec. 6) passes; (d) latent-predecessor
check (sec. 6) passes or is numerically negligible for the in-eclipse
points; (e) catalogue checks (sec. 7) do not identify a known eclipsing
system, or the object is flagged known if they do. Known eclipsers are
reported as known, never claimed new.

## 4. Controls (frozen)

- Time-scrambled: every searchable star once, y permuted within filter
  over its own times (seed 20261212), identical BLS + cuts. Report
  passers and the SNR/depth maxima distribution vs real.
- Inverted: every searchable star once, y -> -y (dips become bumps),
  identical BLS + cuts. Same reporting.
- Constant-ensemble context: the real sample itself (most stars constant).

## 5. Injections (frozen)

Constant-star subset: replicate deepvar 03_controls.py selection with
seed 20261212 (jitter-error chi2/dof < 2 pool, rng.choice 400, then
rng.choice 150). Verify the 150 rids match the rid set in deepvar
injections_eclipse.csv; if they do not match, report that and use the
deepvar csv rid set as the subset (provenance stated either way).
Injection recipe identical to deepvar eclipse injections: phase
(t/P + uniform random phase) % 1 < duty -> y_inj = (1+y)*(1-depth) - 1,
with the star's real times/errors (dyt). Grids:
(a) Direct comparison: P in {1.7, 3.5, 9.0} d, duty 0.05, depth in
    {0.30, 0.50} — deepvar sine numbers: depth 0.5 passes 33-37%,
    correct-period <= 1.3%.
(b) Extended: P in {0.8, 3.5, 12.0} d, duty in {0.02, 0.05, 0.12},
    depth in {0.15, 0.30, 0.50} (configs already in (a) counted once).
Recovery = fraction passing the frozen sec.3 screen; also fraction with
best period within 3% of injected P ("precise"), and within 3% of P/2 or
2P ("harmonic"). Reported per (P, duty, depth). The headline comparison
is (a) BLS-pass and BLS-precise vs deepvar sine-pass and sine-precise.

## 6. Pixel and latent triggers (frozen)

Trigger: every sec.3 screen passer (real data only).
Pixel: up to 6 needed L2 exposures (2 in-eclipse, 2 out-of-eclipse same
filter preferred, 1-2 second filter), ranged/streamed reads per deepvar
sec.6 pattern, deleted after measurement (never retained). Pass iff
aperture flux (r=4 px, border-median background) fractional change
in- vs out-of-eclipse has the catalogue sign and is within 50% of the
catalogue fractional change, source is a single point source at the
catalogue position, centroid offset in vs out < 0.3 arcsec (whole-PSF
dimming check).
Latent: adapted from code/transients2/21_latent_check.py and deepvar
RULES sec.6 numeric rule. Required for any claim resting on one visit
set; our passers must already have >= 2 dates, but the check is still
run on the in-eclipse points: for up to 8 most-deviant in-eclipse
points, look at the same detector/pixel in the 1-2 preceding program-1084
exposures (full 445-exposure index data/index/exposures_1084.csv);
estimated latent = 1.2e-4 * predecessor flux (back-1) + 0.19x that
(back-2). FAIL only if estimated latent >= 20% of the point's deviation
from the star median. Outcomes recorded numerically; if the predecessor
catalogues cannot be obtained, record NOT CHECKED with the reason.

## 7. Catalogue checks (frozen)

- Skydex index via code/skydex/match.py for every passer (checked after
  build_index if the index is stale; match.py usage per AGENTS_COMMON).
- VSX/SIMBAD only via on-disk tables (work/bulge/ext/vsx_*.tsv,
  work/lmcvar/ext/vsx.tsv, work/m13/ext/*, work/highz/known/* if present)
  with a coverage check of the PFAC box first, or a TAP cone query
  (Harvard SIMBAD mirror) attempted per passer WITH a control position
  that must return rows. Failures recorded as "not checked" with reason
  and date; never reported as queried-empty. Nothing sent to VSX.

## 8. Outputs and draft rule (frozen)

Tables in work/muse_pfaceclipse/results/ (bls_all, controls_scrambled,
controls_inverted, injections, vetting, summary); figures in
work/muse_pfaceclipse/figs/ (screen plane real vs controls, injection
recovery vs deepvar sine, folded curves for every passer). HANDOFF.md
current throughout.
Draft in skydex/muse_pfaceclipse/ for systems passing frozen claim-ready
cuts (staging proven: grep-before-sed planted test — i.e. the
`if grep ...; then exit 1; fi` leftover-path form proven by a planted
bad file in a scratch dry-run — plus scratch dry-run, offline validator,
size limits <=95 files/<4 MB/<=500 KB per file/<=150 KB per image,
short_description <=120 chars, staging script fails if limits exceeded,
default credit). Credit for this wave-5 draft: per progress-muse.md
credit instruction for Muse wave entries worked completely by Muse
Ember 1.1, use Muse-Ember-1.1-only attribution on the entry
(found_by/measured_by crediting Muse Ember 1.1; discoverer three-name
line retained) — coordinator confirms at review. If no claim-ready
system: a scoped limits entry with BLS completeness vs sine, else
coordinator decides; draft either way only per this rule.

## Amendments
- 2026-12-12 (implementation bug fix, after a crash in the first full real
  run at about star 2,450 of 2,649 — only the running pass count printed in
  the log had been seen, no survivor examined): astropy compute_stats raised
  on an empty transit set for one star. Fix: try/except around
  compute_stats with a weighted in/out-mean depth fallback at the identical
  ephemeris, flagged in a new stats_failed column. Grid, cuts and all
  thresholds unchanged; the full real search was rerun from scratch.
