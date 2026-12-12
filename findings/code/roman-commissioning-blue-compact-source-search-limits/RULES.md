# muse_bluecompact: very blue compact sources in Roman deep fields (1062 EDFS, 1084 PFAC, 1049 COSMOS)

## Rules frozen BEFORE looking at blue-source counts

Written 2026-12-12 17:26 UTC (before any blue colour, candidate count, or cutout
of a blue source was examined). What had been looked at when this was written:
AGENTS_COMMON.md fully; progress.md sections 2, 3, 7; progress-muse.md
(wave-4 definition of this search, the wave-2 redcompact entry/PR 745 and its
RULES.md/HANDOFF.md/code as method precedent); work/highz/HANDOFF.md and
work/highz/RULES_2026-12-12.md (boundary below); the schema/columns and cached
catalogue inventory of programs 1062, 1084, 1049 in work/highz/cat/ (read-only);
the redcompact build's bright-source point-source calibration constants
(work/muse_redcompact/calib.json, used only to know the stellar r50/fwhm scale
per program/filter is ~0.05-0.17 / 0.14-0.33 arcsec); and theoretical colours
computed from blackbodies and power laws at the Roman pivot wavelengths
(below, no data). No blue-source count, colour-colour position, or candidate
cutout had been looked at. Amendments below are dated; changes after
unblinding say what had been seen.

Machine caps for this wave-4 search: at most 2 computing workers, launch only
while 1-minute load < 26 (re-checked per launch), keep 1 core on kurn free,
nice -n 19 ionice -c3, OMP/OPENBLAS/MKL/NUMEXPR threads = 1 set before
numpy/scipy import, no process above ~20 GB. Outside queries read-only,
generic User-Agent, <=4 concurrent per host (Roman bucket <=10).

## Boundary with the paused high-redshift search (work/highz/HANDOFF.md)

- Highz (paused): bright z >= 6.5 *dropouts* — sources *absent* (S/N < 2-2.5)
  in blue filters blueward of a Lyman break (HANDOFF sections 1-2; RULES
  B3), detected redward of the break, mostly extended/resolved galaxy
  candidates (published PR 627). Its rule B4 caps red colours
  (F158-F184 <= 0.45).
- This search (inverse of wave-2 redcompact, distinct from highz): sources
  *detected at every available colour* (stacked S/N >= 5 in every filter of
  the program, rule B0 below — a blue non-detection or drop-out signature
  fails B0 by construction), *extremely blue* by stacked aper02 colours
  (rule B5), and *compact but extended* by L4 shape measures (rule B2:
  resolved relative to the stellar locus, r50 <= 0.8 arcsec). Mostly
  low/intermediate-redshift star-forming or metal-poor starburst candidates
  in interpretation; **no redshift and no class is claimed** — tentative
  classes from colours+size only. Point-like very blue sources (the hot-star
  locus) are a separate tier (rule B2b), counted but never promoted to
  galaxy candidates.
- Overlap handling: any passer also matching a published highz candidate
  (Skydex index via match.py, rule "Known-object checks") is flagged; none
  is expected because highz requires blue absence and this search requires
  blue detection at S/N >= 5 in every filter.
- Cached catalogues in work/highz/cat/<prog>/ are read-only inputs, read
  directly; they are never written. Outputs live only in
  code/muse_bluecompact/, work/muse_bluecompact/, skydex/muse_bluecompact/.

## Data and filters available per program (from highz cache inventory + redcompact RULES)

L3 per-visit sky-cell coadds and their L4 catalogues, cached read-only in
work/highz/cat/<prog>/<cell>.parquet (all visits/filters of a cell
concatenated; columns include ra, dec, x_centroid, y_centroid, semimajor/
minor, fwhm, ellipticity, nn_distance, sharpness, fluxfrac_radius_50,
aper01/02/04/08 fluxes and errors, psf_flux/err, kron_flux, psf_gof,
is_extended, warning/image/psf flags, visit, filt; meta_*.csv per program).
Fluxes in nJy; AB mag = 31.4 - 2.5 log10(flux). Only the newer build
(family L) used by highz/redcompact is used.

- 1062 (EDFS): 351 cells; filters f062 f087 f106 f129 f158 f184 (NO f213).
- 1084 (PFAC): 940 cells; filters f087 f106 f129 f158 f184 (NO f062, NO f213).
- 1049 (COSMOS): 398 cells; filters f062 f158 ONLY. Blue leverage is the
  single colour F062-F158; 1049 is reported separately, never pooled.

Pivot wavelengths (um): F062 0.62, F087 0.87, F106 1.06, F129 1.29,
F158 1.58, F184 1.84, F213 2.13 (F213 absent in these three programs).

Aperture colours use aper02 (r=0.2 arcsec) fluxes divided by the
point-source encircled-energy fractions already measured for this release
(work/highz/ee_fractions.json via redcompact RULES: F062 0.80, F087 0.79,
F106 0.78, F129 0.71, F158 0.62, F184 0.52). Caveat, stated in advance:
for genuinely extended sources the point-source EE correction is only a
convention; the same r=0.2 arcsec aperture is used in every filter, so
colours are differential-aperture colours — a source whose profile grows
with wavelength will appear redder, one shrinking bluer. Pixel growth
checks (P1) measure the profile per filter separately.

## Theoretical colour justification (computed 2026-12-12 17:26 UTC, pivots only)

Blackbody AB colours (Planck f_nu at pivots, no atmosphere):

| T (K) | F062-F158 | F087-F158 | F106-F158 | F129-F158 | F158-F184 |
|---|---|---|---|---|---|
| 4000 | +0.90 | +0.17 | -0.01 | -0.06 | -0.10 |
| 6000 | -0.25 | -0.40 | -0.34 | -0.21 | -0.19 |
| 8000 | -0.78 | -0.66 | -0.49 | -0.27 | -0.23 |
| 10000 | -1.07 | -0.81 | -0.58 | -0.31 | -0.25 |
| 30000 | -1.75 | -1.15 | -0.78 | -0.40 | -0.31 |

Power-law starburst continua, f_lambda ~ lambda^beta (so
f_nu ~ lambda^(beta+2)):

| beta | F062-F158 | F087-F158 | F106-F158 | F129-F158 | F158-F184 |
|---|---|---|---|---|---|
| -1 | +1.02 | +0.65 | +0.43 | +0.22 | +0.17 |
| -2 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| -2.5 | -0.51 | -0.32 | -0.22 | -0.11 | -0.08 |
| -3 | -1.02 | -0.65 | -0.43 | -0.22 | -0.17 |

Reading: ordinary galaxies (beta ~ -1 to -2, older populations redder) sit
at F062-F158 >= ~0. A sustained slope beta <= -2.4 — the extreme blue end
of metal-poor starbursts / blue compact dwarfs — reaches
F062-F158 <= -0.51, F106-F158 <= -0.22, F158-F184 <= -0.08. Hot stars
(T >= 8000 K) reach *bluer* colours than any galaxy continuum in every
pair, which is exactly why colour alone cannot make a galaxy candidate:
the extended-size rule B2 (and the separate point-like tier B2b) is the
star/galaxy separator, and sources on the T >= 8000 K blackbody locus are
flagged "hot-star locus" (tentative class), not silently removed.
Reddening only moves sources redward, so a blue source that survives B5
is blue intrinsically (or a short-wavelength catalogue mismatch — pixel
check P2 re-examines presence in every filter).

## Merged multi-filter sample (built identically for real + controls)

Per sky cell, detections in all filters/visits are linked friends-of-friends
at 3 px in the shared cell pixel grid (0.055 arcsec/px), seeds aper02
S/N >= 5, exactly as in highz 04_master.py / redcompact 01_build.py
(re-implemented in code/muse_bluecompact/01_build.py, reading the cached
parquets in work/highz/cat read-only). Only sources >=100 px from the cell
edge are kept. Per filter and source: inverse-variance stacked aper02
flux/error over visits with a detection within 4.5 px, number of covering
visits (catalogue-density proxy), number of detections, number with
S/N>=5, first/last covering-visit dates (from meta t_mean), median
sharpness, median fluxfrac_radius_50 (r50), median fwhm, is_extended
fraction, psf_flags median, and nearest-neighbour distance from the
stacked source positions in the same cell/filter stack.
Stacking is over catalogue detections only (no forced photometry); a
source with no catalogue row in a filter has no stacked flux there and
fails B0.

Stellar calibration constants: per (program, filter), the median r50 and
fwhm of bright stacked sources (aper02 S/N >= 30, median is_extended < 0.5),
computed by the pipeline from the built sample before any colour cut
(redcompact RULES amendment 1 precedent).

## Frozen selection

All of the following, per source, using stacked aper02 (EE-corrected)
fluxes. Funnel counts are reported at every step for real and controls.

- B0 Detection at all colours: stacked S/N >= 5 in *every* filter present
  in the program (1062: f062,f087,f106,f129,f158,f184; 1084:
  f087,f106,f129,f158,f184; 1049: f062,f158), AND stacked S/N >= 8 in F158
  and (1062/1084) F184. This is the anti-dropout cut: a highz-type source
  absent in blue fails here.
- B1 Magnitude: 19.0 <= m(F158) <= 26.0 (bright end excludes saturated /
  bright-star artefacts; stated completeness limit).
- B2 Compact-extended (PRIMARY tier), reference filter F158 medians:
  - is_extended median fraction >= 0.5 in F158;
  - r50_f158 >= 1.3 x stellar median r50_f158 (resolvably broader than the
    stellar locus) AND r50_f158 <= 0.80 arcsec (compact);
  - fwhm_f158 >= 1.1 x stellar median fwhm_f158 AND fwhm_f158 <= 1.0 arcsec.
  Sharpness and psf_flags are recorded, not cut (PSF-fit flags are a poor
  extendedness discriminator).
- B2b Point-like blue tier (separate, counted, NOT primary candidates):
  colour rules B5 pass but B2 fails with ext_f158 < 0.5 and r50_f158
  within [0.5, 1.6] x stellar median. Reported as a count + colour locus;
  individual point-like sources are not claimed as galaxies (hot-star /
  white-dwarf / QSO locus). Sources passing B5 but in neither tier are
  counted as "unclassified shape" in the funnel.
- B3 Repeatability: catalogue detections (any S/N row within 4.5 px) in
  >=2 distinct visits in F158, or >=2 distinct visits in F184 (1062/1084);
  for 1049 >=2 distinct visits in F158. Distinct visit dates (MJD from
  meta) recorded per candidate; single-date sources get the latent test.
- B4 Artefact catalogue cuts:
  - >=100 px from cell edge (sample definition);
  - nearest stacked neighbour in the same cell (F158 stack) >= 1.2 arcsec;
  - > 5 arcsec from any stacked source with m(F158) <= 18.5 in the same
    cell (bright-star spike/ghost zone; pixel check re-examines).
  image_flags (including OTHER_BAD_PIXEL) are NOT a rejection (AGENTS_COMMON
  lesson: that flag cost 4 of 5 known transients in an earlier search).
- B5 Blueness (frozen candidate thresholds; each required colour must also
  be >= 3 sigma from zero: colour <= -3 x sigma_colour):
  - 1062: m(F062)-m(F158) <= -0.30 AND m(F106)-m(F158) <= -0.20 AND
    m(F158)-m(F184) <= -0.08.
  - 1084: m(F087)-m(F158) <= -0.30 AND m(F106)-m(F158) <= -0.20 AND
    m(F158)-m(F184) <= -0.08.
  - 1049 (single colour): m(F062)-m(F158) <= -0.50.
  Justification: the three-colour sets are the beta <= -2.4 starburst
  power law above, sustained over 0.62/0.87 -> 1.84 um; a single noisy
  band cannot pass. 1049 uses the stricter -0.50 because it has only one
  colour (beta -2.5 exactly). Near-miss counts at looser thresholds
  (each colour relaxed by 0.15 mag) are reported for sensitivity but do
  NOT create candidates.

## Controls (frozen; reported alongside real counts at every cut)

- C1 Colour-shuffled: within each (program, cell), the vector of non-F158
  stacked fluxes (all other filters present, with errors) is permuted as a
  block among sources with F158 S/N >= 8 and all required colours measured;
  all cuts B0-B5 re-applied. 20 realisations, seed 20261212. Destroys the
  association between a source's F158 flux/shape and its blue colours
  while preserving the colour distribution and selection machinery.
- C2 Red mirror: signs reversed (1062: F062-F158 >= +0.30, F106-F158 >=
  +0.20, F158-F184 >= +0.08; 1084 analogous; 1049: F062-F158 >= +0.50), all
  other cuts identical. NOTE stated in advance: the ordinary galaxy/star
  population is red, so C2 counts are expected to be far larger than real
  and are an asymmetry diagnostic, NOT an expectation value for the blue
  tail. The population control is C1.
- C3 Stellar locus: blackbody AB colours at the pivots for
  T = 3000, 4000, 6000, 8000, 10000, 15000, 30000 K, plus Av = 1, 3
  reddening (A_lambda ~ lambda^-1.7 shape). Reported as locus points;
  primary-tier sources within 0.15 mag (Euclidean, in the required-colour
  space) of the T >= 8000 K unreddened locus are flagged "hot-star locus".
- No injection-recovery beyond C1-C3 is promised: selection is a
  catalogue-level colour+shape cut on already-catalogued sources;
  completeness is not claimed (stated as a limit, with near-miss counts).

## Pixel verification (ALL primary-tier passers; needed L3 cells only, deleted after)

For every B0-B5 primary passer, fetch the L3 coadd(s) of its cell in F158
and F184 (1062/1084) plus the bluest colour filter (F062 for 1062, F087
for 1084), or F062+F158 for 1049, from the public bucket (Roman <=10
concurrent; range-read in memory via code/highz/l3io.py as in redcompact
04_pixel.py, no coadd retained), make cutouts, measure, then delete.
Pass requires ALL of:

- P1 Compact-extended and centred: centroid within 0.30 arcsec of the
  catalogue position (extended-source allowance) in F158 and the bluest
  filter; growth ratio f(r=0.4")/f(r=0.2") at least 1.15 x the growth of a
  bright star in the same coadd (measurably broader than a point source)
  and at most 3.0 (not a diffuse plateau/blend); no linear spike feature
  through the centre.
- P2 Present at the same sky position (within 0.30 arcsec) in every
  checked filter (F158, F184, bluest; F062+F158 for 1049) — re-tests B0
  in pixels against catalogue mismatches between filters.
- P3 No diffraction-spike alignment: no bright (m <= 18.5) source within
  15 arcsec whose spike direction (wedge test toward the brightest such
  neighbour, as in redcompact 04_pixel.py) shows a >3x toward/opposite
  mean-flux asymmetry, and no visible spike through the candidate.
- P4 No contaminating neighbour within 1.2 arcsec in the cutout brighter
  than 2 mag below the candidate (catalogue cut B4 re-checked in pixels).
- P5 Not on a detector/cell edge, gap, or flagged bad region in the cutout.
Fail on any of P1-P5 => artefact/contaminant/star, reported with reason.
Multi-visit catalogue sources: per-visit stacked fluxes give the
visit-to-visit scatter (chi2 vs constant reported, not used as a cut);
epochs used = distinct visit dates in the meta for the candidate's
cell/filters, stated per candidate. Catalogue sources in these L3
samples are stacks over visits, but the per-visit rows are retained in
the build's epoch record for each passer.

Contingency frozen in advance: if a field's primary passers exceed 250,
pixel checks run on the stated ranked subset — largest summed colour
significance (sum over required colours of |colour|/sigma_colour) among
passers with stacked F158 S/N >= 20, top 250 — and the truncation is
reported as such (redcompact amendment-2 / binaries precedent). No
exceeding source is promoted on catalogue evidence alone.

## Latent-image test

Any candidate resting on a single date (all detections on one MJD day) or
a single visit set must pass the predecessor-exposure test: reference
implementation code/transients2/21_latent_check.py (read-only reuse; same
detector+pixel in the preceding 1-2 exposures on that detector, looking
for a saturated/very bright star, roughly AB 17 or brighter). Outcome
stated per claim; for multi-visit catalogue sources the number of
distinct visit dates and the latent applicability ("not applicable —
source catalogued on N dates in M filters") is stated per candidate.
Note the standing caution: seen at two pixel positions / in several
filters on one date does NOT exclude a latent image, so single-date
candidates are tested regardless of filter count.

## Known-object checks

- Skydex index via code/skydex/match.py only (no rebuild; index refresh
  is the coordinator's): cone per candidate, radius 10 arcsec.
- SIMBAD via Harvard TAP (https://simbad.harvard.edu/simbad/sim-tap/sync)
  and NED TAP (https://ned.ipac.caltech.edu/tap/sync), read-only, generic
  User-Agent, sequential (<=4/host). Cone radius 10 arcsec; nearest match
  <=2 arcsec flagged as the counterpart. Each path first confirmed with a
  must-return control cone (z > 6.3 objects in the ULAS J1120+0641 field,
  as proven in redcompact 03_known.py) before any empty answer is trusted.
  Failures recorded as "not checked" with reason and query date.
- DESI list if on disk for PFAC (1084) matches (read-only): check
  work/highz/spec/field_redshifts_desi.csv (built by the highz agent from
  NOIRLab Data Lab; 155 non-stellar zwarn=0 objects in PFAC). A match
  within 2 arcsec with a spectroscopic redshift is reported as known.
- Matches within 2 arcsec to a known star-forming/blue-compact galaxy,
  QSO, or hot star are flagged "known" and not claimed as new. Unmatched
  means unmatched in SIMBAD/NED within 10 arcsec (and not in the on-disk
  DESI list / Skydex index), not certified new.

## Drafting

If >=1 candidate passes B0-B5 + P1-P5 + latent (where applicable) and is
not known, draft in skydex/muse_bluecompact/ (staging script with the
`if grep ...; then exit 1; fi` leftover-path test proven by a planted bad
file in a scratch dry run; offline validator
scripts/check_finding.py --offline in a scratch copy of skydex_repo;
<=95 files, <4 MB total, <=500 KB per file, <=150 KB per cutout,
short_description <= 120 chars; default three-name credit per
AGENTS_COMMON.md, as updated for the Muse wave by the coordinator).
Else draft a scoped limits-style entry only if the coordinator's usual
format fits; otherwise report none and let the coordinator decide.
No redshift or class is claimed beyond colours+size (tentative classes
only). Multi-visit sources: latent applicability stated per claim.

## Amendments

### Amendment 1, 2026-12-12 (after frozen selection and automated pixel runs; execution of P1-P5, no threshold change)
What had been seen: frozen-cut primary passers 27 rows (1062: 2, 1084: 4, 1049: 21 rows
grouping to 18 unique positions); automated P1-P5 passers 14 rows / 11 unique
positions; all 11 are multi-date (1049: 2 dates MJD 61337, 61356; 1062: 2 dates,
3 visits/filter; 1084: 6-9 dates), so the latent-image test is not applicable to
any of them (stated per candidate in the entry via epochs_summary.csv). The
automated cutout rendering (log10 clip at 1) made faint extended sources nearly
invisible, so passers were re-rendered (04b_remake.py, asinh stretch, 38 px
half-width) and every rendered panel was classified visually against the frozen
P1-P5 wording ("no visible spike", "present at the same position in every
checked filter", "compact-extended"). Visual verdicts are in
visual_verdicts.csv. This is the pixel-verification step as frozen, not a new
cut: sources failing visually on spike/mismatch/blend grounds are reported as
such and not promoted. Simbad/NED/DESI/Skydex known checks were run on the
11 unique automated passers before the visual classification was finalised;
known matches do not change any frozen threshold. No contingency (250-passer
cap) was triggered: 27 rows total.
