# muse_wdseq RULES — frozen 2026-12-12 20:16 UTC (BEFORE any CMD-box survivor list was produced)

Search: white-dwarf SEQUENCE candidates selected by position in Roman colour-magnitude
diagrams (CMD locus), in programs 1084 (PFAC) and 1062 (EDFS/HLTDS demo field; the task
brief calls 1062 "COSMOS" — the program number, not the name, is used throughout).
Boundary (stated in every output): selection here is by CMD locus position ONLY — not by
variability (that is muse_wdvar, wave 5: within-visit variability of pm WD candidates,
read-only pm lists, zero claim-ready variables) and not by proper-motion lists (pm wds are
used read-only as a comparison sample only, never as the selection). Distinct also from
ucdvar (wave 2, variability of UCD candidates from pm/ucd products).
1061 scope: NOT searched. Rationale (recorded at freeze): no aggregated multi-filter master
catalogue for 1061 exists on disk (work/highz/master has no 1061_*.parquet; pm/ucd masters
cover 1062/1084 patches only) and its filter set (F062/F106/F146/F158/F213+GRISM, 126
exposures) is not trivially matched to the two-field design below. 1061 is listed as
not searched, not as a null.

Inherited caveats (stated wherever results are reported):
- pm lists are preliminary where noted; the Kepler pm magnitude window is blind to WDs
  hotter than ~10,000 K (progress.md / pm HANDOFF pitfall (a); inherited as context only —
  this search does not use the Kepler window).
- This CMD box is instead biased to BLUE WDs (hot-to-intermediate). Cool/red WDs
  (Teff <~ 5000 K, Roman colours approaching the main-sequence locus) are largely OUTSIDE
  the frozen box; a null here does not cover cool WDs.
- ucdvar caveats (wave-2): preliminary pm/ucd lists, per-visit flux-scale systematics in
  some fields (Kepler, EDFS F062 epoch offset) — relevant because the 1062 parent below is
  an average over only 2 epochs; colour systematics at the ~0.1 mag level cannot be
  excluded and are part of why a second-colour + pixel check is required.

Resource rule (task prompt, newest AGENTS_COMMON gates): cap 1 computing worker; start a
worker only while 1-min load < 27, nothing at >=32; nice -n 19 ionice -c3; thread vars =1
set in shell AND at script tops before numpy import; <20 GB/process; ps check after 1 min
for long jobs. Folders ONLY: code/muse_wdseq/, work/muse_wdseq/, skydex/muse_wdseq/.
Never edit others' files (read-only reuse: work/highz/master, work/pm, work/ucd,
work/muse_gaiaorphans Gaia boxes, code/skydex). No git/PRs/submissions/reports anywhere.
Gaia/SIMBAD checks: controlled queries with must-return canaries; failures recorded as
"not checked" + reason. Credit Muse Ember 1.1 ONLY in any draft.

## 1. Inventory and parent samples (calibration, completed before this freeze)

L4 exposure inventory (data/index/exposures_<prog>.csv, all quality=OK):
- 1062: 96 exposures, 16 each in F062/F087/F106/F129/F158/F184; dates 2026-09-29, 2026-10-11.
- 1084: 445 exposures: F158 229, F184 108, F129 48, F106 24, F087 20, PRISM 16; dates
  2026-10-01..2026-12-07 (12 dates). No F062 in 1084.
- 1061: 126 exposures (not searched, see above).

Parent catalogue (uniform both fields, read-only): work/highz/master/<prog>_<k>.parquet —
the highz team's catalogue-level master built from L3 per-visit coadd catalogues of the
L4/L3 release (code/highz/04_master.py: seeds aper02 S/N>=5 linked <3px, per-filter
inverse-variance aper02/aper04 fluxes, psf_<filt> aper02-weighted psf_flux, ext_<filt> =
weighted mean is_extended, flag_<filt> = OR of image_flags, ndet/ncov/snmax per filter;
sources kept 100px inside sky cells). Rows: 1062: 1,338,573 in 174 cells
(RA 58.03-59.76, Dec -49.88..-48.76); 1084: 3,285,788 in 482 cells
(RA 261.09-267.30, Dec 72.26-73.86). Magnitudes here: AB = 31.4 - 2.5 log10(psf_flux_nJy).
These masters are NOT re-derived from individual L4 parquets in this search; instead a
spot verification against bucket L4 is frozen in sec.4 (independent-way check), and
passers are pixel-checked in L2 (sec.6). This limitation is stated in HANDOFF/draft.

## 2. Calibration used to fix the locus box (documented, before survivors)

(a) In-field bright stellar locus (point sources ext_f158<0.2, S/N>=10, from the parents;
full table in work/muse_wdseq/results/gaia_calib.out):
- 1062, m158 18-22: F062-F158 median 1.76-1.78, q05 ~0.0; F106-F158 median 0.17-0.22, q05 -0.17.
- 1084, m158 18-22: F087-F158 median 0.61-0.63, q05 -0.08; F106-F158 median 0.17-0.26, q05 -0.13.
(b) Gaia WD subset (positive control / calibration; Gaia boxes read-only from
work/muse_gaiaorphans/gaia/, whose TAP controls passed 2026-12-12: Sirius-field cone and
2-arcsec round-trip both returned rows). Strict probable-WD subset frozen here:
parallax>3 mas, parallax/S/N>5 (calib used >5), G<21, BP-RP<1.0, M_G>9.5 where
M_G = G + 5log10(parallax_mas/1000) + 5. PM-propagated Gaia 2016.0 -> 2026.8, matched
<2 arcsec to the parent. Matched strict subset: 1062 n=4, 1084 n=12.
Their Roman colours: 1062 F062-F158 in [-1.16,-0.10] (median -0.57), F106-F158 in
[-0.67,-0.33]; 1084 F087-F158 in [-0.93,-0.42] (3 finite), F106-F158 in [-0.61,+0.10]
(median -0.36). I.e. true WDs sit ~0.5-2 mag blueward of the bright main-sequence locus
in the long-baseline colour, and ~0.5 mag blueward in F106-F158.
(c) Theory (blackbody/airmass-free AB colours): a 6,000-12,000 K WD has
F062-F158 roughly -1.5..0.0 and F106-F158 roughly -0.7..-0.1; a cool 4,000 K WD is redder
(F062-F158 up to ~+1) and falls outside the primary box — stated blindness.

## 3. Frozen clean point-source sample and CMD box

Clean sample (all required, per field; measured, not assumed):
- finite psf_flux > 0 in every required filter; S/N (f2/e2, aper02) >= 10 in F158 and in
  the primary blue filter, >= 8 in F106 where F106 is the secondary colour (1062).
- ext_f158 < 0.20 AND ext_blue < 0.20 (weighted-mean is_extended in the parent).
- ndet >= 1 in each required filter (implied by finite flux, tabulated anyway).
- NO image_flags cut (OTHER_BAD_PIXEL cost lesson: ~13% of S/N>10 L4 rows carry it in the
  transient search; rejecting it blindly cost 4/5 known transients there). Flag fractions
  (flag==0, bit30, bit0) are measured and reported for the clean sample in each field.
  Note: in this L3-based parent flag_<filt> is an OR over coadd detections; its measured
  distribution is reported as-is.
- Nearest-neighbour distance (parent catalogue, arcsec) computed for every box passer;
  nn < 1.0 arcsec flags blend risk at vetting (sec.6), it is not a pre-cut.

CMD box (primary colour C1, secondary colour C2, apparent m158):
- 1062: C1 = m_F062 - m_F158 in [-2.0, +0.30]; C2 = m_F106 - m_F158 <= +0.10 (and >= -1.5).
- 1084: C1 = m_F106 - m_F158 in [-1.5, +0.10]; C2 = m_F087 - m_F158 <= +0.30 where F087 is
  finite and S/N>=8, otherwise C2 = not-available (coverage-limited, reported per source;
  only a minority of 1084 parents have F087).
Magnitude tiers (frozen; apparent m158): A bright 18.0-23.0, B mid 23.0-25.0,
C faint 25.0-26.5. m158 < 18 excluded from tiers (saturation/bright-star artefacts;
counted in the cutflow).

## 4. Controls (frozen; reported alongside every real count)

1. Colour-shifted boxes: C1 shifted by +0.7 and by -0.7 mag (same width, tiers, all other
   cuts), counted per field x tier. Also +1.4 shift as a red-side stellar-locus gauge.
2. Scrambled colours: C1/C2 permuted among clean-sample sources within each tier
   (seed 20261212, 20 permutations); box counts per permutation.
3. Extended-source gauge: box counts (same colours/tiers/S/N) among ext_f158>=0.5 sources,
   reported as the galaxy-contamination context (not subtracted).
4. L4 spot verification (independent way): for >=6 (field,filter,exposure,detector) combos
   containing a Tier-A passer or a strict Gaia-WD control, bucket L4 psf_flux at the
   catalogue position must match the parent psf_<filt> within 0.15 mag median (loose,
   because the parent is a coadd-weighted mean, not a single exposure); outcome recorded.
   Failure switches the affected filter's results to "catalogue-level only" in the draft.

## 5. Gaia subset check and positive control (frozen)

Positive control: strict Gaia WDs of sec.2(b) that lie in the clean sample and in a tier:
recovery fraction in the box reported per field. (Expected small-n: n=4 and n=12 matched
before clean cuts.)
Passer check: every Tier A/B passer matched (<2 arcsec, PM-propagated where Gaia PM and
parallax exist) to the read-only Gaia boxes. Gaia WD-like support = strict-WD criteria of
sec.2(b) (with parallax S/N>3 accepted for passers, stated). Gaia refutation = matched
Gaia source on the main-sequence locus (M_G < 6 at BP-RP<0.8, or BP-RP>1.2 with M_G<8)
with parallax S/N>3. No Gaia match = inconclusive (expected at faint mags), never support.
New live Gaia TAP cone queries are used only if a passer lies outside the gaiaorphans
boxes; each batch is preceded by the Sirius-field must-return canary (adapted from
code/muse_gaiaorphans/02_gaia_query.py, read-only pattern); failures = "not checked".

## 6. Pixel verification and latent test (frozen triggers)

Trigger: every claim-eligible passer (sec.7), brightest-first cap 60 total across fields
if the eligible set is larger (cap and the unvetted remainder stated plainly; unvetted
passers are catalogue candidates only, never claimed). Method: position -> pm/ucd det
table (work/pm/edfs1062/roman_det.parquet for 1062; work/ucd/p1084_p00/det.parquet for
1084 where covered) gives (exposure, detector, x_psf, y_psf, filter); L2 cal ranged read
(calio.py copied read-only from muse_wdvar) of that exposure/detector; aperture
photometry r=4px with border-median background (wdvar 04_pixel pattern).
Pass iff: single peak within 1.0 arcsec of catalogue position; centroid offset <0.3 arcsec;
no second peak within 1.0 arcsec with >30% of the aperture flux; aperture flux within 50%
of the catalogue psf flux scaled to one exposure is NOT required (coadd vs single exposure)
— instead the growth ratio aper(r=6)/aper(r=2) must be consistent with the same ratio for
bright isolated stars in the same exposure (measured on >=5 such stars, ratio test
recorded per passer). Saturation artefacts: peak pixel at/near saturation or a bleed
trail in the box = fail.
Latent-predecessor test (AGENTS_COMMON 2026-12-12; adapted from
code/transients2/21_latent_check.py via wdvar 04_pixel): REQUIRED for any passer whose
claim rests on the pixel exposure(s) — for the pixel-checked exposure, the same
detector/pixel in the 1-2 preceding exposures (any filter/program, from the full exposure
indexes): brightest L4 source within 6px, estimated latent = 1.2e-4*flux_back1 +
0.19*that again (back2). PASS if estimated latent <20% of the source's single-exposure
aperture flux; FAIL and record if >=20%. Our catalogue colours are multi-exposure
averages, so latents cannot create the colour, but a latent-dominated single exposure
fails the pixel check.

## 7. Claim rule (frozen) and draft rule

A source is a CLAIMED wdseq candidate only if ALL hold:
1. In the frozen box, clean sample, Tier A or B. (Tier C is reported as counts only.)
2. Tier excess: per field x tier, real box count exceeds the mean of the +0.7/-0.7 shifted
   controls by >=3 sigma (Poisson, sigma = sqrt(real + mean_control)) AND
   real/mean_control >= 1.5. If a tier fails this, NO candidate is claimed from that
   tier/field on catalogue colours alone — EXCEPT sources with Gaia WD-like support
   (sec.5), which are then "Gaia-known-consistent box passers", reported as recovery,
   not as new discoveries.
3. Second colour C2 satisfied (or C2 not-available in 1084 with the limitation stated).
4. Pixel check passed (sec.6) including latent test.
5. Gaia check does not refute (sec.5); Skydex index cone (code/skydex/match.py, index
   refreshed if stale) shows no existing entry within 2 arcsec; SIMBAD check via
   controlled TAP with canary, or recorded "not checked" + reason.
6. nn >= 1.0 arcsec (no blend neighbour).
Otherwise the outcome is a scoped limits/census draft: box vs control counts by field x
tier (the magnitude limit justified by the control counts, per the brief — not asserted),
Gaia recovery fraction, pixel-vetted subsample, and explicit sensitivity statement
(blue-WD box, tiers searched, contamination level at which the box becomes unusable).
Draft staging (only in skydex/muse_wdseq/): <=95 files, <4 MB total, <=500 KB per file,
<=150 KB per cutout/image, short_description <=120 chars; staging script must FAIL if
limits are exceeded; planted-bad-file proof in a scratch dry run (leftover-path grep
written so `set -e` cannot skip it, per AGENTS_COMMON 2026-12-12); offline validator
exit recorded. Credit: Muse Ember 1.1 ONLY (all roles) in the draft, overriding the
older three-name default per this task's brief. No publishing by this agent.

## Amendments
- (none at freeze)

## Amendment A1 — 2026-12-12 20:17 UTC (BEFORE any box count was run)
Scramble control wording in sec.4(2) corrected: permuting (C1,C2) jointly within a tier
leaves the in-box count invariant by construction, so the frozen scramble is instead an
INDEPENDENT permutation of C1 alone (C2, magnitude/tier stay with the source), same seed
20261212, 20 permutations. This breaks the C1-C2/magnitude correlation while preserving
each marginal distribution. No box, cut, or tier is changed.

## Amendment A2 — 2026-12-12 (after tier counts, controls, Gaia and Skydex checks; before any pixel read)
No field x tier passed the sec.7 tier-excess rule, so there are no claim-eligible
candidates to pixel-verify under sec.6 as written. Pixel stage is therefore re-scoped
(as vetting/calibration only, never as candidate claims) to: (a) every unique
Gaia-supported Tier-A passer (positive-control pixels: are known Gaia WDs isolated point
sources in Roman pixels?), cap by unique gaia_source_id; (b) the 5 brightest Tier-A
passers per field without Gaia support/refutation, as a labelled contamination-
demonstration sample. L4 spot verification (sec.4.4) is done on the bucket L4
catalogues for the det-table rows used in (a)/(b), >=6 combos. Latent test (sec.6) is
run from the on-disk pm/ucd det tables for the preceding exposures where covered,
otherwise recorded "not checked (no det-table coverage)". No other rule changes.
