"""Build the muse_pfaceclipse limits entry + tables bundle + sanitised code
bundle in skydex/muse_pfaceclipse/. Code copies have the local project path
replaced BEFORE staging so the pre-sed leftover-path grep test is genuine."""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import numpy as np, pandas as pd, shutil

ROOT = "."; OUT = f"{ROOT}/work/muse_pfaceclipse/results"; FIG = f"{ROOT}/work/muse_pfaceclipse/figs"
CODE = f"{ROOT}/code/muse_pfaceclipse"
ID = "roman-pfac-eclipse-bls-search-limits"
DEST = f"{ROOT}/skydex/muse_pfaceclipse/{ID}"; os.makedirs(f"{DEST}/code", exist_ok=True)
for f in ["screen_plane.png", "injection_recovery.png", "folded_curves.png"]:
    shutil.copy(f"{FIG}/{f}", f"{DEST}/{f}")

def sanitise(txt):
    return txt.replace(".", ".").replace("USER", "USER")

# tables bundle
parts = []
def add(name, path):
    txt = open(path, errors="ignore").read()
    parts.append(f"### {name}\n" + sanitise(txt).rstrip())
add("summary.txt", f"{OUT}/summary.txt")
add("vet.csv", f"{OUT}/vet.csv")
add("vet_pixel.csv", f"{OUT}/vet_pixel.csv")
add("toggle_pixel_check.csv", f"{OUT}/toggle_pixel_check.csv")
add("audit_pixel.csv", f"{OUT}/audit_pixel.csv")
add("injection_recovery.csv", f"{OUT}/injection_recovery.csv")
add("catalogue_checks.log (sanitised)", f"{OUT}/catalogue_checks.log")
add("log_vet.txt", f"{OUT}/log_vet.txt")
open(f"{DEST}/code/tables.txt", "w").write("\n\n".join(parts) + "\n")

# sanitised code bundle
for f in ["01_bls.py", "02_vet.py", "02b_toggle_check.py", "03_figures_summary.py", "04_catalogues.py", "05_make_entry.py", "06_audit_pixel.py", "calio.py", "run_all.sh"]:
    txt = sanitise(open(f"{CODE}/{f}").read())
    open(f"{DEST}/code/{f}", "w").write(txt)
_rules_txt = sanitise(open(f"{ROOT}/work/muse_pfaceclipse/RULES.md").read())
open(f"{DEST}/code/RULES.md", "w").write(_rules_txt)

short = "BLS eclipse search of 2,649 PFAC stars: no claim-ready eclipser; recovery vs sine quantified"
assert len(short) <= 120, len(short)

entry = f"""---
id: {ID}
name: 'Roman commissioning images: Box Least Squares eclipse search of bright point sources in the PFAC deep field (program 1084), and its limits'
short_description: '{short}'
claim: 'A frozen Box Least Squares (BLS) search for periodic box-shaped eclipses was applied to the same per-exposure Level-4 catalogue light curves used by the wave-3 sine (Lomb-Scargle) census of the PFAC deep field (program 1084): 2,649 bright, isolated point sources (AB 17 to 22 in F158), 250 exposures over 12 nights from 2026-10-01 to 2026-12-07 (66.7 d) in five filters, with the deepvar ensemble-offset corrections and per-filter jitter applied exactly as documented there. The frozen BLS screen (SNR power >= 10, depth >= 0.20, depth significance >= 10, at least 6 in-eclipse points on at least 2 distinct dates and 2 distinct cycles, deep points on at least 2 dates, no single date above 70 per cent of in-eclipse points, odd-even parity consistency) passes 3 real stars and 4 time-scrambled controls of 2,649, and 0 inverted controls; all 3 real passers fail independent vetting (two pixel-digitisation artefacts and one shallow candidate whose 22 per cent catalogue dip is only 5 per cent in the pixels and whose own scrambles reach its SNR), so no eclipsing system is claim-ready. Injected box eclipses (depth 0.5, duty cycle 0.05) are detected by BLS SNR/depth alone in 45 to 82 per cent of trials versus 33 to 37 per cent passing the deepvar sine screen, and at the correct period in 1.3 to 13 per cent versus at most 1.3 per cent for the sine screen, but the frozen multi-date claim cuts reduce BLS passage to 6 to 19 per cent at periods 1.7 to 9 d because clustered sampling usually catches only one eclipse event or aliases the rest; BLS therefore beats the sine method at detecting and timing narrow eclipses in this cadence, but neither method yields a clean eclipsing-binary census here, and no candidate is claimed.'
claim_type: null-result
status: candidate
kind: eclipse-bls-search-limits
moving: false
discoverer: '@pmcao, Anna Cao, Alex Cao'
discovered_date: '2026-12-12'
viewer: data-plot
images:
  cutout: null
  cutout_label: null
  cutouts:
  - src: findings/assets/{ID}/screen_plane.png
    label: 'Frozen BLS screen plane (depth versus SNR power, dashed cuts at depth 0.20 and SNR 10) for the 2,649 real curves (blue), 2,649 within-filter time scrambles (orange) and 2,649 inverted curves (green). Real and scrambled distributions overlap almost completely at high SNR/depth because both contain the same wild catalogue outliers; the multi-date and odd-even cuts in the table reduce this to 3 real and 4 scrambled passers, none of which survives pixel vetting.'
  - src: findings/assets/{ID}/injection_recovery.png
    label: 'Eclipse injection recovery at 5 per cent duty cycle, 150 constant-star curves per configuration, identical injection recipe in both searches. Left, depth 0.5: the deepvar sine screen passes 33 to 37 per cent but almost never at the correct period (orange), while the frozen BLS screen passes 6 to 19 per cent (green) with the correct period in 1.3 to 13 per cent (red); BLS SNR/depth alone (not plotted, see text) passes 45 to 82 per cent. Right, depth 0.3: BLS frozen passage is 3 to 21 per cent with precise periods in 1.3 to 8 per cent.'
  - src: findings/assets/{ID}/folded_curves.png
    label: 'Phase-folded catalogue curves at the best BLS period for the 3 frozen-screen passers (red crosses are in-eclipse points). rid 61772: isolated -90 per cent wild-cell points. rid 819559: six deep points whose pixel apertures are constant across deep and normal catalogue exposures (see text). rid 78397: a shallow 22 per cent catalogue dip whose pixel dip is only 5 per cent. None is a coherent eclipse in the images.'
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
  value: 2,649 of 2,656 sample stars (7 fail the >=40 point / >=6 date coverage rule)
  dim: 'AB 17-22 in F158, point-like (extended fraction <=0.2), isolated (nearest neighbour >=1.5 arcsec), >=20 F158 detections; median 123 points per star; 328,365 points'
- label: BLS grid (frozen)
  value: 'P 0.30-30 d in 4 duration bands, durations 0.01-1.28 d, df=1/(10T), astropy BoxLeastSquares objective snr'
  dim: 'periods 0.30-0.80, 0.80-2, 2-6, 6-30 d with five (four in the first band) durations per band'
- label: Frozen screen passers
  value: '3 real; 4 scrambled; 0 inverted (of 2,649 each); 218/192/5 single-event diagnostics'
  dim: 'cuts in summary_rows below and in the evidence; scrambled curves preserve each star wild outliers, hence similar counts'
- label: Claim-ready after vetting
  value: '0 of 3 (pixel vetting fails rid 61772 and rid 78397; rid 819559 fails its own scramble test and its pixel toggling is constant in the images)'
  dim: 'per-star 50 scrambles, L2 pixel apertures, latent-predecessor numeric check (0 fail points)'
- label: Injection recovery (depth 0.5, duty 0.05)
  value: 'BLS frozen pass 19%/11%/6% and precise 13%/1.3%/2.0% at P=1.7/3.5/9 d; sine pass 33-37%, precise <=1.3%'
  dim: 'BLS SNR/depth alone: 82%/47%/45%; 150 constant-star curves per configuration, same subset and recipe as deepvar'
- label: 95% limits (0 claim-ready, searched sample only)
  value: 'depth 0.5 duty 0.05: <0.61% (P1.7), <1.0% (P3.5), <1.9% (P9); best case <0.24% (P0.8 duty 0.12 depth 0.3)'
  dim: 'Poisson <3.0 expected divided by 2,649 and the frozen-screen injection efficiency; no limit at depth 0.15 (efficiency 0 by the frozen depth cut)'
credit:
  observed_by: 'Nancy Grace Roman Space Telescope Wide Field Instrument, commissioning program 1084 (PFAC deep field); data processed and served by the Roman Science Operations Center at STScI (MAST). Per-exposure Level-4 light curves reused read-only from the wave-3 deepvar aggregation in this repository.'
  measured_by: '@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Muse Ember 1.1 (AI agent) on the public products'
  found_by: '@pmcao, Anna Cao and Alex Cao, with Muse Ember 1.1 (AI agent)'
data:
  survey: Roman Space Telescope WFI commissioning data, program 1084
  release: First public commissioning release (bucket listing of 2026-12-09)
viewer_data:
  export_pill: BLS beats sine at detecting narrow eclipses (45-82% vs 33-37%) but 0 of 2,649 PFAC stars is a claim-ready eclipser
  plot:
    mode: line
    x_label: Injected eclipse depth (fractional), duty 0.05
    y_label: Fraction passing the frozen screen (150 curves per period)
    y_ref: 0.5
    series:
    - label: "BLS P=0.8 d"
      color: "#257de0"
      points:
      - [0.30, 0.207, 0.0]
      - [0.50, 0.280, 0.0]
    - label: "BLS P=3.5 d"
      color: "#e07b39"
      points:
      - [0.30, 0.080, 0.0]
      - [0.50, 0.113, 0.0]
    - label: "Deepvar sine P=3.5 d (pass, any period)"
      color: "#888888"
      points:
      - [0.30, 0.087, 0.0]
      - [0.50, 0.353, 0.0]
reproduce:
  command: 'bash findings/code/{ID}/run_all.sh (from the project root in the private repository; steps: findings/code/{ID}/01_bls.py real, scramble, inverted, inject; findings/code/{ID}/02_vet.py; findings/code/{ID}/02b_toggle_check.py; findings/code/{ID}/06_audit_pixel.py; findings/code/{ID}/03_figures_summary.py; findings/code/{ID}/04_catalogues.py; findings/code/{ID}/05_make_entry.py; ranged L2 reads via findings/code/{ID}/calio.py; frozen rules in findings/code/{ID}/RULES.md; bundled tables in findings/code/{ID}/tables.txt)'
  data_inputs: 'Read-only deepvar PFAC light curves, sample, coverage, ensemble-offset and jitter tables in this repository (work/muse_deepvar/results, hashes in RULES.md); full 445-exposure program-1084 index for latent predecessors; public Roman bucket L2/L4 via ranged reads for the three passers only; Skydex index in this repository'
---

## Evidence

Rules were frozen in a dated file before any BLS search on real curves (attached as findings/code/{ID}/RULES.md), including the exact deepvar curve set with sha256 hashes (lightcurves.parquet 328,365 points over 2,656 stars; 2,649 searchable), the BLS bands and grid, the frozen screen cuts, the scrambled/inverted controls on all 2,649 stars, the injection grids, and the pixel/latent/catalogue triggers. Corrections were copied exactly from the deepvar search code, not reinvented: five (date,filter) ensemble-offset cells at or beyond 2 per cent divided out (worst 2026-12-06 F087, -5.7 per cent), per-(star,filter) median normalisation, and per-filter jitter of 1.26 to 1.66 per cent added in quadrature to the catalogue errors. One implementation bug was fixed under a dated amendment before any conclusion: astropy compute_stats raised on an empty transit set for one star in the first full run (about star 2,450); a weighted in/out-mean depth fallback at the identical ephemeris was added (2 of 2,649 stars use it, flagged stats_failed), no cut changed, and the full search was rerun. The BLS implementation is astropy BoxLeastSquares (objective snr) in four period bands (0.30-0.80, 0.80-2, 2-6, 6-30 d) because astropy requires the maximum duration to be below the minimum period in a call; durations run 0.01 to 1.28 d and the frequency step is 1/(10 x 66.7 d). No image_flags cut was applied, per the OTHER_BAD_PIXEL lesson already measured for this sample by deepvar.

## Measured

- **Real versus controls at the frozen screen.** Real: 3 passers of 2,649 (218 further stars pass SNR/depth alone but fail the multi-date/cycle/odd-even cuts and are single-event diagnostics only). Scrambled (each star once, y permuted within filter, seed 20261212): 4 passers. Inverted (y to -y): 0 passers. The scrambled passers include rid 61772 itself (SNR 136.9 scrambled versus 142.0 real), rid 99675, rid 72424 and rid 72429: because scrambling preserves each star wild outlier points, BLS can align them at some period in the large grid, so the frozen screen alone does not separate real from scrambled in this catalogue. Maxima are nevertheless similar (real SNR 142.0, scrambled 136.9; inverted maximum SNR 240.6 (rid 61772, depth 1.63) fails the frozen screen on the top-date fraction (0.86 > 0.70)).
- **The 3 real passers, vetted.** rid 61772 (RA 264.14273, Dec 73.26974; P=2.3396 d, duration 0.08 d, depth 0.750, SNR 142.0, 9 in-eclipse points on 3 dates): its own 50 scrambles reach SNR 140.7 (p=0.020, borderline) and its L2 pixel apertures in the two deepest in-eclipse exposures are 249,308 and 473,321 nJy against 254,307 and 257,856 nJy out of eclipse — the star does not dim in the images (pixel dip fraction -0.41); it is the wild-cell catalogue artefact already documented by deepvar (2026-10-07 F158 and 2026-10-14 F087 cells). rid 78397 (RA 263.65757, Dec 73.23162; P=1.5641 d, duration 0.02 d, depth 0.219, SNR 39.4, 8 in-eclipse points on 3 dates): 3 of its 50 scrambles reach or exceed its real SNR (p=0.078) and its pixel dip is 5.3 per cent against a 21.9 per cent catalogue depth, outside the frozen 50 per cent agreement window. rid 819559 (RA 265.28917, Dec 73.28851; P=0.3766 d, duration 0.01 d, depth 0.783, SNR 105.4, 6 in-eclipse points on 3 dates): the frozen pixel comparison nominally passes (dip fraction 0.72), but 5 of its 50 scrambles exceed its SNR (p=0.118) and a diagnostic pixel check through its toggling exposures shows a constant aperture (2,569-2,903 nJy in the 2026-11-06 sequence whose catalogue fluxes toggle 1,524 / 10,274 / 1,782 nJy five minutes apart, and 1,310-1,365 nJy in the 2026-10-14 pair): the catalogue fluxes at that position toggle, the image flux does not. The latent-predecessor numeric check (1.2e-4 persistence, back-1 and back-2, same detector/pixel in the full 445-exposure index) gives 0 fail points for all three passers (44 predecessor rows; one prism predecessor catalogue failed to download and is recorded as FAILED, not passed). No passer is claim-ready under the frozen rules.
- **Injections, and the comparison with the deepvar sine screen.** Box eclipses were injected into the same 150 constant-star curves (same subset, verified rid-for-rid against the deepvar injection table; same recipe y to (1+y)(1-depth)-1 inside the box) and run through the identical frozen BLS screen. At depth 0.5 and duty 0.05 (the deepvar headline case): BLS frozen-screen passage is 18.7 / 11.3 / 6.0 per cent at P=1.7 / 3.5 / 9 d, with the correct period in 13.3 / 1.3 / 2.0 per cent, against deepvar sine passage of 33.3 / 35.3 / 36.7 per cent at the correct period in 1.3 / 0 / 0 per cent. At depth 0.3, duty 0.05: BLS passage 20.7 / 8.0 / 3.3 per cent (precise 8.0 / 2.7 / 1.3), sine passage 3.3 / 8.7 / 12.7 per cent (precise at most 4.0). BLS does beat the sine screen where it matters for an eclipse census — detection by SNR/depth alone (a diagnostic decomposition, not a cut) passes 82 / 47 / 45 per cent at depth 0.5 (76 / 49 / 39 per cent at depth 0.3), and correct-period recovery rises from at most 1.3 per cent (sine) to 13.3 per cent at P=1.7 d — but the frozen multi-date claim cuts (at least 2 deep dates, top-date fraction at most 70 per cent, odd-even consistency) reject most injected eclipses in this cadence because clustered sampling catches only one event or aliases the rest (top-date failures alone are 41-64 per cent of depth-0.5 duty-0.05 trials). Extended grids: at P=0.8 d frozen passage reaches 48 per cent (depth 0.3, duty 0.12) with precise periods in 43 per cent; at P=12 d it is at most 24 per cent (duty 0.12, depth 0.5) with precise periods at most 4.7 per cent; depth 0.15 passes the frozen screen in 0 per cent at every configuration (the frozen depth cut is 0.20), although the correct period is the BLS peak in up to 51 per cent of those trials at P=0.8 d. Harmonic (P/2 or 2P) recoveries are 0-10 per cent and are tabulated in the bundle.
- **Catalogue checks.** Skydex index (10 arcsec): rid 61772 matches a PFAC T-dwarf candidate table row at 0.02 arcsec (and a grism-candidates table row at 8.4 arcsec), rid 78397 matches a T-dwarf table row at 0.01 arcsec, and rid 819559 has no match — in each case a position coincidence with another search table, not a variable-star identification. VSX: not checked for PFAC — the on-disk VSX bycatch tables (bulge shards, LMC and M13 compilations; about 369,000 rows) contain zero rows in the PFAC box (RA 263.0-265.6, Dec 72.8-73.6). SIMBAD: not checked — the Harvard TAP mirror returned HTTP 400 on the Sirius control query, so per-object queries were not trusted. Nothing has been sent to VSX or any other index.

## Inferred

Zero claim-ready eclipsing systems among the 2,649 searched bright point sources gives 95 per cent upper limits on the eclipsing fraction of 3.0/(2,649 x efficiency) using the frozen-screen injection efficiency: below 0.61 per cent at P=1.7 d, 1.0 per cent at 3.5 d and 1.9 per cent at 9 d for depth 0.5 duty 0.05, below 0.55 / 1.4 / 3.4 per cent at depth 0.3, and below 0.24 per cent in the most favourable configuration tested (P=0.8 d, duty 0.12, depth 0.3, efficiency 0.48). These limits are weaker than the deepvar sine-screen limits at the same configurations only because the frozen BLS claim cuts are stricter about event replication; at the detection level (SNR/depth) BLS is the more sensitive eclipse finder in this cadence (45-82 per cent versus 33-37 per cent at depth 0.5), and it recovers the correct period an order of magnitude more often at short periods. The limiting factor for both methods is the cadence and the catalogue: 12 clustered nights over 66.7 d catch at most one or two events of a narrow eclipse, and the per-exposure catalogue contains wild single-visit cells (whole-cell shifts up to about 100 per cent for individual stars) that both BLS and scrambling align spuriously — pixel vetting, not the periodogram, is what rejects every passer here. The three passers are therefore best read as a measurement of the catalogue artefact floor for dip searches on this aggregation, not as eclipsing candidates; rid 819559 in particular shows catalogue fluxes toggling by a factor of six between consecutive exposures at constant image flux.

## Confidence

High confidence that no eclipsing system in the searched sample passes the frozen claim-ready rules: all three screen passers fail at least one independent check (pixel apertures in L2 images, per-star scrambles, or both), the scrambled ensemble produces as many screen passers as the real data, and inverted curves produce none. Moderate confidence in the quoted limits, which rest on injection efficiencies measured through the identical screen on the same cadence and constant-star subset as the deepvar sine injections; the period-alias losses are included in those efficiencies. The BLS-versus-sine comparison is stated at both levels (frozen pass and SNR/depth detection) because the two framings rank the methods differently at P=3.5-9 d, and only the detection-level and correct-period statements favour BLS there.

## Left out

- The 195 imaging exposures of the full 445-exposure program-1084 index not in the cached 250-exposure set (mostly F158/F184 interleaved in the same visits): more events per star would improve both alias rejection and the multi-date cuts, but they are not in the aggregated product this search reuses.
- Stars outside the frozen sample (fainter than AB 22, brighter than AB 17, extended, crowded below 1.5 arcsec, near edges, or with insufficient coverage), periods below 0.30 d or above 30 d, durations outside the frozen bands, and eclipses shallower than depth 0.20 (frozen cut; depth-0.15 injections are recovered at the correct period in up to 51 per cent of P=0.8 d trials but cannot pass).
- Secondary eclipses, eccentric systems and non-box shapes are absorbed into the harmonic/alias losses quantified by the injections; no separate secondary-eclipse search was frozen or run.
- VSX and SIMBAD were not checked successfully for PFAC (see Measured); a passer that is in fact a known eclipser would be flagged only after a working cone service is available for this field. Pixel vetting used ranged L2 reads of the needed exposures only, deleted/not retained after measurement; the latent check covers the in-eclipse points of the three passers (one prism predecessor catalogue failed to download, recorded in the bundle).

## Open questions

- What produces the toggling catalogue fluxes at constant image flux (rid 819559: factors of six between consecutive exposures at the same pixel position in 2026-11-06 and 2026-10-14; rid 61772 wild cells at -90 to +103 per cent)? A source-linkage audit of the aggregated Level-4 table in those visits would settle whether these are mislinks between mosaic steps.
- Would the 195 additional exposures in the full program index, or a pixel-level (rather than catalogue-level) BLS on the 218 single-event diagnostics, recover injected eclipses at the frozen multi-date cuts without the scrambled-control flood? The injection decomposition here suggests the information bottleneck is event sampling and aliasing, not BLS power.
- At what catalogue depth do wild-cell artefacts stop dominating dip searches in this aggregation? Depth-0.15 injections at P=0.8 d are period-recovered in up to 51 per cent of trials, but the real ensemble at that depth is entirely systematics-dominated.
"""
open(f"{DEST}/{ID}.md", "w").write(entry)
print(f"wrote {DEST}/{ID}.md and code bundle ({len(os.listdir(DEST+'/code'))} code files)")
