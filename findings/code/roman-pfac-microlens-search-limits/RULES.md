# muse_microlens RULES — frozen 2026-12-12T18:13Z, BEFORE any microlens fit on real curves

Search: microlensing-event fits on the wave-3 deepvar PFAC light curves
(program 1084; 2,649 stars, 250 exposures / 12 nights). Claim space is ONLY
single symmetric achromatic bumps (point-lens-shaped brightenings) that the
earlier screens on these same curves were not designed to catch: deepvar
sine/Lomb-Scargle (PR 754, 0 passes) and pfaceclipse BLS eclipses
(0 claim-ready; its 3 passers are documented wild-cell/toggle artefacts).
No periodic (sine) and no eclipse/dip claim is made by this search. A
candidate found here that is better explained as periodic or eclipsing is
reported as such and not claimed as microlensing.

Machine rules (task brief, wave 6): **max 2 computing workers**, start a
worker only while 1-minute load < 35 (re-checked before each launch),
nothing launched at load >= 40, keep 1 core on kurn free,
`nice -n 19 ionice -c3`, OMP/OPENBLAS/MKL/NUMEXPR threads = 1 set before
numpy/scipy import, no process above ~20 GB. Folders ONLY:
code/muse_microlens/, work/muse_microlens/, skydex/muse_microlens/.
Reuse deepvar outputs read-only (copy provenance); never edit any
muse_deepvar (or muse_pfaceclipse) folder. No git/PRs/submissions.

## 1. Exact curve set reused (provenance, hashes recorded 2026-12-12)

Read-only inputs from work/muse_deepvar/results/ (sha256, verified 2026-12-12
before freezing; identical to the hashes recorded in muse_pfaceclipse RULES):
- lightcurves.parquet 1eca35e29a93fa9b3483677be80c89cd42aad946d9919b74cb0a7d71de610a8d
  (328,365 points, 2,656 rids; columns rid,ra,dec,ie,exp,date,mjd,filt,epoch,
  det,x_psf,y_psf,flux,err,sn,aper02,aper02_err,image_flags,psf_flags,sep)
- sample.csv 7e5f1ebd33a44e3c4929ca8a9f739a560ecd3e41ce2eab7346433205736200f5
  (2,656 frozen-sample stars: AB 17-22 F158, point-like, isolated, coverage cuts)
- lc_coverage.csv b93d6734c834aed0dab70c3f5cb98f3fe502d88c8d3fcec149e83fcb449c9d71
  (2,649 searchable == True; 7 fail coverage)
- ensemble_offsets.csv 7456f6c1195192e928f47913499750099e665b92aadd9b429127c9436d6b11ce
- jitter.csv 8cbe20fcb6c8e4534214b6a20a860f4adc4ee5cae296aeb62a56a7b310d7b3c6
- ls_all.csv 5a288c52a6f232953f5ec45fdd12d05bc8d990f62e75b7b408e8049cf014a207
Deepvar facts inherited (HANDOFF/RULES, not re-derived): 250 exposures,
12 nights 2026-10-01..12-07, MJD 61314.33-61381.06 (T = 66.73 d),
F087/F106/F129/F158/F184, median 123 points/star. 195 further imaging
exposures in the full 445-exposure index are NOT in this curve set (stated
coverage limitation, inherited from deepvar).
Verification in this search: point/rid/searchable counts are re-read and
must match 328,365 / 2,656 / 2,649; any mismatch stops the run.

Corrections applied EXACTLY as deepvar 02_search.py / 03_controls.py
(copied logic, not reinvented):
- ensemble-offset correction: (date,filter) cells with |offset| >= 0.02 in
  ensemble_offsets.csv have flux and err divided by (1+offset) (5 cells,
  worst 2026-12-06 F087 -5.7%); no cell >= 0.10, none excluded.
- per-(rid,filter) median of corrected flux; y = fluxc/med - 1,
  dy = errc/med; total error dyt = sqrt(dy^2 + jitter_filt^2) with jitter
  from jitter.csv (f087 0.01660, f106 0.01632, f129 0.01466, f158 0.01465,
  f184 0.01259). Raw catalogue errors alone are unusable (deepvar median
  constant chi2/dof = 57); the jitter is inherited, not refit.
- No image_flags cut in the primary analysis (OTHER_BAD_PIXEL lesson).
- Searchable set = lc_coverage.csv searchable==True (2,649 stars).
Inherited wild-cell warning (deepvar vet diagnostics; pfaceclipse passers):
whole (date,filter) cells can be shifted by tens of percent for single
visits. No candidate may rest on a single date-filter cell (sec. 3).

## 2. Event model and template grid (frozen)

Point-lens template, normalised to unit peak excess:
  u(t) = sqrt(u0^2 + ((t - t0)/tE)^2)
  A(u) = (u^2 + 2) / (u * sqrt(u^2 + 4))        (point-lens magnification)
  h(t) = (A(u(t)) - 1) / (A(u0) - 1)            (h = 1 at t = t0)
Model per star: y = c + a * h(t), fit by weighted least squares with
dyt, intercept c free (absorbs median-subtraction offset of a real event).
a = fitted peak fractional brightening; SNR = a / sigma_a from the
2-parameter weighted fit. Finite-source effects and blend dilution
(a chromatic blend would change a per filter) are NOT modelled; an event
whose per-filter amplitudes disagree fails the achromaticity cut (sec. 4)
rather than being refit with a blend.

Grid (frozen):
- tE in {0.7, 1.5, 3, 6, 12, 24} d (within the 66.7 d span; tE < 0.7 d
  events are shorter than the typical within-night filter sequence and
  are outside the stated sensitivity; tE > 24 d is degenerate with the
  per-filter medians on this span).
- u0 in {0.2, 0.5, 0.9} (peak magnifications A = 5.04, 2.24, 1.32 before
  normalisation; the three widths bracket the shape family).
- t0 over [global tmin, global tmax] (61314.33..61381.06), step
  min(1.0, max(0.1, tE/4)) d. Peak outside the observed span is not
  searched (stated limitation: edge/one-sided events are not claimed).
- Peak amplitude: no amplitude grid in the fit (a is analytic); the
  screen requires a >= 0.15 (sec. 3).

Two bests are recorded per curve: best overall by SNR, and best by SNR
among templates with a >= 0.15 ("screen best"); all screen/class fields
are evaluated at the screen best. Recorded per star: tE, u0, t0, a,
sigma_a, SNR, c, and the sec.3/4 diagnostics at the screen best.

## 3. Frozen screen (all required; applied identically to real,
##    control and injection curves)

S1. SNR >= 8.
S2. a >= 0.15 (peak brightening at least 15%).
S3. Near-peak support: n50 = #{points with h >= 0.5} >= 3, and at least
    2 of those points have y >= 0.3*a.
S4. Corroboration class (exactly one of):
  - Class A (multi-date): h >= 0.5 points span >= 2 distinct UTC dates,
    and no single date contributes > 70% of the h >= 0.5 points.
  - Class B (single-date, cross-filter): h >= 0.5 points lie on exactly
    1 date but in >= 2 distinct filters, with n50 >= 3. Class B is a
    separate, explicitly labelled single-visit-set class; it can only
    become claim-ready with the sec.6 pixel + latent tests both passing
    (latents mimic exactly this signature, AGENTS_COMMON 2026-12-12).
  - Anything else (in particular all h >= 0.5 points inside a single
    (date,filter) cell) is a diagnostic only, never a passer, however
    large the SNR. No event is claimed on a single wild cell.
screen_pass = S1 and S2 and S3 and (Class A or Class B).

## 4. Claim-ready rules (all required, post-screen vetting)

1. screen_pass (sec.3), with class stated (A or B).
2. Symmetry: at least one point with h >= 0.3 on each side
   (t < t0 - 0.05*tE and t > t0 + 0.05*tE). One-sided bumps are
   diagnostics (flare/decay degenerate), not microlens candidates.
3. Achromaticity: for each filter with >= 2 points at h >= 0.3 compute
   a_f = sum(w h (y - c)) / sum(w h^2) over that filter's h >= 0.3 points.
   Pass iff >= 2 such filters have 0.4*a <= a_f <= 2.5*a, AND no filter
   with >= 3 h >= 0.3 points has a_f < 0. If fewer than 2 filters are
   testable the event is "achromaticity untested" and FAILS this rule
   (stated plainly, not passed silently).
4. Leave-max-out: removing the single point with the largest
   w*h*(y-c) contribution at the best template leaves SNR >= 5
   (recomputed at the same template).
5. Per-star scramble test: 50 within-filter time scrambles of that star
   (seed 20261212) through the identical screen; none may reach the real
   screen-best SNR (p < 0.02).
6. Folded/event light curve viewed (per-filter points vs model) and
   near-peak presence confirmed in the table on the class's dates/filters.
7. Pixel vetting (sec.6) passes: whole-PSF brightening, not airmass/PSF.
8. Latent-predecessor test (sec.6) passes or is numerically negligible
   (mandatory for Class B; run for Class A too).
9. Catalogue checks (sec.7): Skydex match recorded; a match to a known
   variable/transient flags the object known, never claimed new.
Objects failing any rule are reported as diagnostics with the failing
rule named. Known/suspect objects from deepvar/pfaceclipse (rid 61772,
78397, 819559 and the deepvar wild-cell diagnostics) are not re-claimed
under any rule here; if the microlens screen best lands on one, it is
reported as that documented artefact class.

## 5. Controls and injections (frozen)

Controls (full searchable sample, identical screen):
- Scrambled: y permuted within filter over the star's own times, once
  per star (seed 20261212). Report screen passers by class and the
  screen-best SNR / a maxima distribution vs real.
- Inverted: y -> -y, once per star, identical screen. (Dips become
  bumps; a real microlens population must not appear here, and any
  inverted passer measures the dip-driven false-bump rate of the grid.)
- Constant-ensemble context: the real sample itself.

Injections (headline sensitivity):
- Constant-star subset: replicate the deepvar/pfaceclipse selection
  exactly (jitter-error chi2/dof < 2 pool over searchable stars, seeded
  rng 20261212, choice 400 then 150); verify the 150 rids against the
  deepvar injections_eclipse.csv rid set and the pfaceclipse subset;
  if they differ, use the deepvar rid set and state it.
- Recipe: y_inj = y + a_true * h_true(t; t0_true, tE_true, u0_true) at
  the star's real times/errors (dyt). This injects into the already
  median-subtracted y, exactly as deepvar's sine/eclipse injections did;
  it does NOT re-run the per-filter median subtraction, so long-tE
  recovery is optimistic for real events (stated limitation).
- Grid: tE_true in {1.0, 2.0, 4.0, 9.0} d (deliberately off the search
  grid), u0_true in {0.3, 0.7}, a_true in {0.20, 0.50};
  t0_true uniform in [tmin+3, tmax-3] d per trial (seed 20261212).
  16 configs x 150 stars = 2,400 trials.
- Recovery per config: fraction passing sec.3 screen (split Class A/B),
  fraction additionally passing sec.4 rules 2-4 (symmetry, achromaticity,
  leave-max-out; rules 5-9 are per-passer vetting, not applied to
  injections), and "precise" fraction (|t0fit - t0true| <= 0.5*tEtrue
  and tEfit within a factor 1.6 of tEtrue). Headline sensitivity is the
  sec.3+sec.4(2-4) recovery vs (tE, u0, a).
- If 0 claim-ready real events: 95% upper limit per config =
  1 - 0.05^(1/(N_search * eff)) with N_search = 2,649 and eff the
  config recovery (conventional ~3/(N*eff)); configs with eff = 0 give
  no finite limit and are stated as such. Limits are fractions of
  searched stars showing such an event with peak inside the span.

## 6. Pixel and latent triggers (frozen)

Trigger: every sec.3 screen passer on real data (Classes A and B).
Pixel: up to 6 needed L2 exposures (2 near-peak h >= 0.5 points, on
distinct dates for Class A / distinct filters for Class B preferred;
2 baseline points with h <= 0.1, same filter as a peak point preferred),
ranged reads via the pfaceclipse calio pattern copied into this search,
deleted/not retained after measurement. Aperture r = 4 px, border-median
background (deepvar sec.6 pattern). Pass iff median peak aperture flux /
median baseline aperture flux - 1 has the catalogue sign, is within 50%
of the catalogue expected fractional brightening at the chosen peak
points (a * median h of those points), the source is a single point
source at the catalogue position, and the peak-vs-baseline centroid
offset is < 0.3 arcsec (whole-PSF brightening check).
Latent (mandatory for Class B, run for Class A): for up to 8 largest-y
h >= 0.5 points, take the same-detector/pixel predecessors (back-1,
back-2) in the full 445-exposure index (data/index/exposures_1084.csv),
brightest catalogue source within 6 px; estimated latent =
1.2e-4 * back-1 flux + 0.19 * that (back-2). FAIL only if estimated
latent >= 20% of the point's deviation from its per-filter median flux
(deepvar sec.6 numeric rule). Predecessor downloads deleted after use;
failures recorded as NOT CHECKED with the reason. Sample stars are
AB >= 17 by construction, so self-latents are negligible; neighbour
latents are what this catches. A Class B event whose brightening is
absent in exposure 1 of the visit and present in 2-3 at the same sky
position is reported as latent-suspect regardless of the numeric rule.

## 7. Catalogue checks (frozen)

- Skydex index via code/skydex/match.py for every passer (rebuild index
  first if stale; record date and any match offset).
- VSX/SIMBAD: wave-3 attempts on this field failed (deepvar: VSX bycatch
  tables do not cover PFAC and the VizieR cone control failed; SIMBAD
  Harvard TAP returned HTTP 400, CDS 404; pfaceclipse same). This search
  repeats the same checks: on-disk VSX tables with a PFAC-box coverage
  count first, then a TAP cone attempt per passer WITH a control
  position that must return rows. If the control fails, record
  "not checked" with the reason and date; never report queried-empty.
  Nothing is submitted to VSX/SIMBAD/TNS/MPC.

## 8. Outputs and draft rule (frozen)

Tables in work/muse_microlens/results/ (curve verification, screen best
per star real/scrambled/inverted, diagnostics for all screen-best
a >= 0.15 stars, injections + recovery, vetting incl. pixel/latent,
catalogue checks, summary); figures in work/muse_microlens/figs/
(screen plane real vs controls, injection recovery vs tE/a, event
light curves for every passer). HANDOFF.md kept current.
Draft in skydex/muse_microlens/:
- if >= 1 claim-ready candidate (sec.4 all pass): a candidate entry for
  the events passing the frozen cuts;
- else: a scoped limits entry with the sec.5 injection-based fraction
  limits (coordinator decides publication either way).
Staging proven before any coordinator handoff: grep-before-sed
leftover-path test in `if grep ...; then exit 1; fi` form, proven by a
planted bad file in a scratch dry-run; scratch dry-run into a copy of
skydex_repo; offline validator exit 0; limits <= 95 files, < 4 MB total,
<= 500 KB per file, <= 150 KB per image, short_description <= 120 chars;
staging script fails if any limit is exceeded. Credit (wave instruction,
progress-muse.md): discoverer "@pmcao, Anna Cao, Alex Cao"; found_by
"@pmcao, Anna Cao and Alex Cao, with Muse Ember 1.1 (AI agent)";
measured_by "@pmcao, Anna Cao and Alex Cao, with the analysis carried
out by Muse Ember 1.1 (AI agent) on the public products". No event is
claimed on a single wild cell (sec.3 S4). No git/PRs by this search.

## Amendments
(none yet — dated amendments will be appended here with what had
already been seen when each change was made.)
