"""Generate the Skydex draft entry (limits-framed, one tentative suspect) from result files.
Numbers pulled from funnel.csv / pixel_passed.csv / known_matches.csv / epochs_summary.csv
where a file holds them; visual verdicts from visual_verdicts.csv.
Writes skydex/muse_bluecompact/<id>/<id>.md and tables.txt.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np, pandas as pd

ID = "roman-commissioning-blue-compact-source-search-limits"
W = "work/muse_bluecompact"; OUT = f"skydex/muse_bluecompact/{ID}"
os.makedirs(OUT, exist_ok=True)
F = pd.read_csv(f"{W}/funnel.csv")
def fin(prog, control, step):
    r = F[(F.prog.astype(str) == str(prog)) & (F.control == control) & (F.step == step)]
    return float(r.n.iloc[0]) if len(r) else np.nan
def shuf(prog):
    r = F[(F.prog.astype(str) == str(prog)) & (F.control == "colour_shuffle_x20") & (F.step == "B5_blue")]
    return float(r.n.iloc[0]), float(r.sd.iloc[0])
P = pd.read_csv(f"{W}/pixel_passed.csv", dtype={"prog": str})
cand = pd.read_csv(f"{W}/candidates.csv", dtype={"prog": str})
tent = P[P.prog == "1062"].iloc[0]
s1062 = shuf("1062"); s1084 = shuf("1084"); s1049 = shuf("1049")

short = "Very blue compact sources in Roman 1062/1084/1049: no excess over controls; limits stated"
assert len(short) <= 120, len(short)

claim = (
 f"A search for very blue compact sources (detected at S/N at least 5 in every filter of the program, F062-F158 or F087-F158 at most -0.30 mag with F106-F158 at most -0.20 and F158-F184 at most -0.08, each colour at least 3 sigma, and compact-extended L4 shapes in F158) in the Roman commissioning fields 1062 (EDFS), 1084 (PFAC) and 1049 (COSMOS, F062-F158 at most -0.50 only) finds no population in excess of colour-shuffled controls: final frozen-cut counts are 2 in 1062 against {s1062[0]:.1f} +- {s1062[1]:.1f} shuffled, 4 in 1084 against {s1084[0]:.1f} +- {s1084[1]:.1f} shuffled, and 21 rows (17 unique positions) in 1049 against {s1049[0]:.0f} +- {s1049[1]:.0f} shuffled. "
 f"Pixel verification in L3 cutouts (automated growth/centroid/spike/neighbour criteria, then visual classification of asinh-stretch panels) of every frozen passer leaves one tentative suspect in 1062 (RA 58.988976, Dec -48.994842, F062-F158 = -0.92 mag): compact and broader than the stellar control in pixels, with no SIMBAD, NED or Skydex-index counterpart (the on-disk DESI PFAC list does not cover this field), seen on 2 distinct dates so the latent-image test does not apply -- but its core looks point-like, so a blue star cannot be excluded. The two automated pixel passers in 1084 are rejected visually (one blend, one spike streak) and all eight unique pixel passers in 1049 are known COSMOS galaxies or a known QSO (redshifts 0.015-2.008 in SIMBAD). No new population is claimed; colours and size only, no redshift is measured for the tentative source."
)

assets = [
 ("tentative_1062.webp", "The tentative program 1062 source (RA 58.988976, Dec -48.994842): Roman L3 F062 (left), F158 (centre), F184 (right) cutouts, 4.2 arcsec across, red cross at the catalogue position; asinh stretch. Compact bright core slightly west of the cross with a faint south-east neighbour; broader than a star by the growth test but the core looks point-like, so it is flagged suspect in the text"),
 ("colour_colour_1084.webp", "Program 1084 colour-colour density (sources with S/N at least 8 in F087, F158 and F184): red dots are the 4 frozen-cut passers, black crosses the 2 automated pixel passers (both rejected visually: blend and spike); dashed lines are the frozen thresholds; the white locus is blackbody colours (Av=0)"),
 ("rejected_1084_spike.webp", "Program 1084 passer RA 264.061373, Dec +73.387435 rejected visually: point-like core with a diagonal spike streak to the south-west in F158 and F184 (absent in F087); F087 (left), F158 (centre), F184 (right)"),
 ("rejected_1049_streak.webp", "Program 1049 passer RA 150.005306, Dec +2.296191 rejected visually: diagonal diffraction-spike streak through the source in both F062 (left) and F158 (right); SIMBAD identifies SMM J100001.3+021745 at this position"),
 ("rejected_1049_mismatch.webp", "Program 1049 passer RA 150.327703, Dec +1.916424 rejected visually: source visible in F062 (left) but essentially absent at the cross in F158 (right) -- a filter mismatch; SIMBAD identifies COSMOS2015 410210 (z=0.096)"),
]

img_yaml = "\n".join(f"  - src: findings/assets/{ID}/{a}\n    label: '{lab}'" for a, lab in assets)

md = f"""---
id: {ID}
name: 'Roman commissioning fields: very blue compact source search and its limits'
short_description: '{short}'
claim: '{claim}'
claim_type: null-result
status: candidate
kind: blue-compact-source-search-limits
moving: false
discoverer: 'Muse Ember 1.1'
discovered_date: '2026-12-12'
viewer: figure
images:
  cutout: null
  cutout_label: null
  cutouts:
{img_yaml}
  crosshair: false
  fov_arcsec: 4.2
  survey: auto
  blink_surveys: []
  scale_label: 4.2 arcsec across (cutouts)
  figure: findings/assets/{ID}/colour_colour_1084.webp
  figure_caption: 'Program 1084 colour-colour density: red dots are the 4 frozen-cut passers, black crosses the 2 automated pixel passers (both visually rejected); dashed lines are the frozen thresholds; white locus is blackbody colours (Av=0)'
coords:
  ra_deg: null
  dec_deg: null
  epoch_mjd: null
identifiers:
- Roman WFI program 1049
- Roman WFI program 1062
- Roman WFI program 1084
summary_rows:
- label: Searched (stacked sources)
  value: 2,503,208 (1062), 5,054,785 (1084), 589,695 (1049)
  dim: L3 sky-cell L4 catalogues linked across filters/visits per cell; sources at least 100 px from cell edges
- label: Frozen-cut passers (real / shuffled / red mirror)
  value: '1062: 2 / {s1062[0]:.1f}+-{s1062[1]:.1f} / {fin("1062","red_mirror","B5_blue"):,.0f}; 1084: 4 / {s1084[0]:.1f}+-{s1084[1]:.1f} / {fin("1084","red_mirror","B5_blue"):,.0f}; 1049: 21 rows (17 unique) / {s1049[0]:.0f}+-{s1049[1]:.0f} / {fin("1049","red_mirror","B5_blue"):,.0f}'
  dim: 'detected S/N at least 5 in every filter plus at least 8 in F158/F184, F158 AB 19-26, compact-extended in F158 (is_extended at least 0.5, r50 at least 1.3x stellar and at most 0.8 arcsec), at least 2 visits, neighbour and bright-star exclusions, blue colours each at least 3 sigma'
- label: Point-like blue tier (separate, not promoted)
  value: '1062: 2; 1084: 99 (41 within 0.15 mag of the T at least 8000 K blackbody locus); 1049: 74 (61 within 0.15 mag of that locus in the single colour)'
  dim: colour-passing sources with point-like F158 shapes -- the hot-star locus; counted, never claimed as galaxies
- label: Pixel verdicts (L3 cutouts, automated then visual)
  value: '1062: 1/2 pass (1 unique, tentative suspect); 1084: 2/4 pass automated, 0/2 survive visual (blend, spike); 1049: 11/21 rows = 8 unique pass automated, all 8 known'
  dim: compact-extended growth at least 1.15x the stellar control, centred within 0.3 arcsec, present in every checked filter, no visible spike, no close bright neighbour, not on an edge
- label: Known-object matches
  value: '1049 passers: all 8 unique known (SIMBAD/NED, z 0.015-2.008); 1062 tentative and both 1084 passers: no SIMBAD/NED match within 10 arcsec, no Skydex match; DESI PFAC list (1084 only) nearest 90.6 and 724.4 arcsec to the 1084 passers, not applicable to 1062'
  dim: SIMBAD Harvard TAP and NED TAP cones 2026-12-12, both must-return controls returned rows (4 and 40); Skydex index via match.py matched only three 1049 knowns, inside control tables of other entries
- label: Epochs and latent test
  value: 'All automated passers multi-date: 1049 on 2 dates (MJD 61337, 61356), 1062 tentative on 2 dates (3 visits per filter), 1084 passers on 9 and 6 dates'
  dim: latent-image test not applicable to any passer (no claim rests on a single date or visit set); per-visit fluxes in the attached tables
credit:
  observed_by: 'Nancy Grace Roman Space Telescope Wide Field Instrument, commissioning programs 1049, 1062 and 1084; data processed and served by the Roman Science Operations Center at STScI (MAST). Known-object positions: SIMBAD (Harvard TAP), NED (TAP), DESI DR1 field list for PFAC (on disk, from NOIRLab Data Lab via the high-redshift search).'
  measured_by: 'Muse Ember 1.1'
  found_by: 'Muse Ember 1.1'
data:
  survey: Roman Space Telescope WFI commissioning data, programs 1049, 1062, 1084
  release: First public commissioning release (bucket listing of 2026-12-09)
reproduce:
  command: 'See attach/ scripts and run_all.sh in the attached code bundle; they rebuild every table in the bundle from the public bucket catalogues.'
  data_inputs: 'Public Roman bucket L3 sky-cell L4 catalogues and L3 coadd images (anonymous read-only); cached L4 catalogues in the project high-redshift cache (read-only); SIMBAD Harvard TAP and NED TAP cone searches (read-only); on-disk DESI PFAC list; Skydex index via match.py'
---

## What was searched

Programs 1062 (Euclid Deep Field South; F062, F087, F106, F129, F158, F184), 1084 (PFAC deep field; F087, F106, F129, F158, F184) and 1049 (COSMOS; F062 and F158 only), from the public L3 sky-cell L4 source catalogues (cached read-only in the project high-redshift cache). No program has F213 in this release. This search is the inverse of the wave-2 red-compact search (PR 745) and is distinct from the paused high-redshift dropout search: that search required sources *absent* in blue filters blueward of a Lyman break and capped F158-F184 at 0.45 mag; here sources must be *detected at S/N at least 5 in every filter of the program* and *extremely blue* in stacked aper02 colours, with *compact-extended* shapes. A blue non-detection fails by construction, so high-redshift dropouts cannot enter. Multi-filter samples were built per sky cell (detections linked at 3 px, sources at least 100 px from cell edges, fluxes stacked over visits): 2,503,208 sources in 1062, 5,054,785 in 1084 and 589,695 in 1049. All cuts and pass/fail rules were written to a dated rules file before any blue-source count was examined (attached); the one dated amendment records the visual pixel classification step, with no threshold change.

The frozen candidate conditions are: stacked S/N at least 5 in every filter present and at least 8 in F158 and F184; F158 magnitude 19.0-26.0; compact-extended in F158 (median is_extended fraction at least 0.5, r50 at least 1.3 times the bright point-source median and at most 0.80 arcsec, FWHM at least 1.1 times the stellar median); catalogue detections in at least two visits; nearest neighbour at least 1.2 arcsec away and more than 5 arcsec from any source brighter than AB 18.5 in the cell; and blueness F062-F158 at most -0.30 mag (1062; F087-F158 at most -0.30 in 1084, which has no F062), F106-F158 at most -0.20, F158-F184 at most -0.08, each colour at least 3 sigma from zero. In 1049 the only cut is F062-F158 at most -0.50 mag. These thresholds are the sustained power-law slope f_lambda ~ lambda^-2.4 or bluer; normal galaxies (slope -1 to -2) sit at F062-F158 at least about 0 mag, while hot stars (T at least 8000 K) are bluer still -- which is why point-like blue sources are kept in a separate tier: 2 in 1062, 99 in 1084 and 74 in 1049 pass the colours with point-like shapes, 41 of the 1084 point-like sources lying within 0.15 mag of the T at least 8000 K blackbody locus. They are counted here, not claimed.

## Real against controls

| Field | Sample | After shape + repeat + artefact cuts | Final frozen cut (real) | Colour-shuffled (x20) | Red mirror |
|---|---|---|---|---|---|
| 1062 | 2,503,208 | 185,463 | 2 | {s1062[0]:.1f} +- {s1062[1]:.1f} | {fin("1062","red_mirror","B5_blue"):,.0f} |
| 1084 | 5,054,785 | 103,080 | 4 | {s1084[0]:.1f} +- {s1084[1]:.1f} | {fin("1084","red_mirror","B5_blue"):,.0f} |
| 1049 | 589,695 | 69,477 | 21 rows (17 unique) | {s1049[0]:.0f} +- {s1049[1]:.0f} | {fin("1049","red_mirror","B5_blue"):,.0f} |

No field shows an excess over its colour-shuffled control (non-F158 fluxes permuted as a block within each sky cell in 20 realisations): the real counts are *below* the shuffled counts in all three fields, dramatically so in 1049, where shuffling the F062 fluxes among extended sources produces thousands of nominally blue pairings -- blue F062 flux does not preferentially sit on extended F158 sources. The frozen selection therefore does not isolate a new population in any field; it selects the extreme blue tail of the ordinary source population (known blue galaxies in COSMOS, hot-star-locus blends and catalogue mismatches elsewhere). The red-mirror control (colours sign-reversed) passes tens of thousands in each field, as expected for a predominantly red source population; it is an asymmetry diagnostic only, not an expectation value for the blue tail. Relaxing every colour threshold by 0.15 mag (near-miss) gives 7, 4 and 27 passers respectively -- the counts stay at the few-source level in 1062/1084, so the conclusion is not a threshold-edge artefact.

## Pixel verification

Every frozen passer (27 rows) was checked in Roman L3 coadd cutouts (1062: F062, F158, F184; 1084: F087, F158, F184; 1049: F062, F158; needed coadds range-read and not retained). The automated criteria, stated in advance, are: centroid within 0.30 arcsec; growth f(0.4 arcsec)/f(0.2 arcsec) at least 1.15 times a bright star in the same coadd and at most 3.0; present at the same position in every checked filter; no diffraction-spike wedge asymmetry toward a bright neighbour; no contaminating neighbour within 1.2 arcsec; not on an edge. Automated results: 1062, 1/2 pass; 1084, 2/4 pass; 1049, 11/21 rows pass, grouping to 8 unique positions (overlapping COSMOS cells repeat one source four times). Passers were then re-rendered with an asinh stretch and classified visually against the same frozen wording (visible spike, present in every filter, single compact-extended profile). Visual outcomes: in 1049 the 8 unique passers are all known objects (next section) and most also show visual defects (a spike streak, two F158 mismatches, and blend-like profiles in three more); both 1084 passers are rejected visually -- RA 265.019189, Dec +73.108692 is a blend (bright knot north-east of the cross plus a diffuse south-west component in all filters) and RA 264.061373, Dec +73.387435 is a point-like core with a diagonal spike streak in F158/F184; the single 1062 automated passer is retained as a suspect (next section). The second 1062 passer fails the automated growth test in F158/F184 (point-like in pixels despite its catalogue extended classification).

## The tentative program-1062 source (suspect)

| RA (deg) | Dec (deg) | F158 (AB) | F062-F158 | F106-F158 | F158-F184 | r50 F158 | NN |
|---|---|---|---|---|---|---|---|
| 58.988976 | -48.994842 | 22.21 | -0.92 | -0.57 | -0.31 | 0.30 arcsec | 2.5 arcsec |

RA 58.988976, Dec -48.994842 (cell 057m50x58y65): stacked colours F062-F158 = -0.92, F106-F158 = -0.57, F129-F158 = -0.29, F158-F184 = -0.31 mag, each at least 3 sigma; catalogue F158 shape is_extended = 1.0, r50 = 0.30 arcsec (6.7 times the 1062 stellar median of 0.045 arcsec), FWHM = 0.72 arcsec; detected in all six filters at stacked S/N at least 5 (F158 S/N about 217) and catalogued in 3 visits per filter on 2 distinct dates (MJD 61312 and 61324), so no claim rests on a single visit and the latent-image test does not apply. In the L3 cutouts (attached) it is a compact bright core slightly west of the catalogue cross in F062, F158 and F184 alike, with a faint south-east neighbour about 1.3 arcsec away that the catalogue stack places 2.5 arcsec away; its growth ratio (1.50/1.71/1.76) exceeds the stellar controls in the same coadds (1.15/1.33/1.42) by about 1.3 times, i.e. measurably broader than a point source, but the core itself looks point-like, so a blue (hot) star blended with a faint neighbour cannot be excluded. No counterpart lies within 10 arcsec in SIMBAD or NED, and none in the Skydex index; the on-disk DESI list covers only PFAC, not this field. Colours this blue are consistent with a metal-poor starburst / blue compact dwarf, with a hot star, or with a compact blue galaxy; no redshift is measured and no class is asserted beyond "tentative very blue compact candidate, suspect". Given that the 1062 frozen count (2) sits far below its shuffled control ({s1062[0]:.1f} +- {s1062[1]:.1f}), this source is best read as the clean unmatched tail of the ordinary blue source population, flagged for spectroscopic follow-up rather than announced as a member of a new class.

## Program 1049: all known

The 8 unique automated pixel passers in 1049 are all known: SDSS J100219.01+022242.4 (galaxy, z = 0.222, SIMBAD and NED); COSMOS2015 410210 (galaxy, z = 0.096); COSMOS2015 486312 (z = 0.015; NED lists a star-type counterpart); COSMOS J100039.00+024236.6 (galaxy, z = 0.16); SMM J100001.3+021745 (NED galaxy z = 0.224; also the spike-streak visual rejection, attached); 2QZ J095940.1+015121 (emission-line galaxy, z = 0.251); [VV2006] J100201.5+020329 (SIMBAD QSO z = 2.008; NED WISEA counterpart z = 0.284 -- the two redshifts conflict and both are reported as found); COSMOS2015 742000 (galaxy, z = 0.597; NED lists z = 0.015). Their F062-F158 colours (-0.53 to -1.10 mag) are ordinary blue-galaxy / hot-star-locus colours at those redshifts in a two-filter field. The Skydex index matches three of these positions (queries at RA 150.299, 150.005 and 150.506) only inside control/grader tables of other entries (close-quasar-pair control sample, TDE/variable-nuclei galaxy lists, lens-candidate graded list), which are not findings about these galaxies. Nothing in 1049 is new, and with the real count far below the shuffled control no 1049 candidate is promoted.

## Known-object checks

SIMBAD (Harvard TAP) and NED (TAP) cone searches at 10 arcsec radius, 2026-12-12, each path first confirmed with a must-return control cone (z above 6.3 objects in the ULAS J1120+0641 field), which returned 4 rows in SIMBAD and 40 in NED. The on-disk DESI DR1 PFAC list (206 rows, zwarn = 0 non-stellar objects from the high-redshift search) has no match within 90 arcsec of either 1084 pixel passer (nearest 90.6 and 724.4 arcsec). The Skydex index (match.py, no rebuild) matches none of the 1062 or 1084 passer positions within 10 arcsec. "Unmatched" therefore means unmatched in SIMBAD and NED within 10 arcsec (and, for 1084, in the on-disk DESI list and the Skydex index), not certified new: SIMBAD/NED coverage of faint blue galaxies is incomplete, and dedicated blue-compact-dwarf lists were not queried as a separate service (recorded as not checked).

## What was not checked

- No F213 data exist for these three programs in this release; the reddest lever is F184 (1062/1084), and 1049 has a single colour.
- Completeness and injection recovery were not measured: the selection is a catalogue-level colour and shape cut on already-catalogued sources, and no completeness claim is made. Sensitivity is bounded by the control and near-miss counts above.
- Forced photometry was not done: sources never catalogued in a required filter cannot enter, however blue. The point-like blue tier (175 sources) was counted and locus-checked but not pixel-checked individually, by the frozen rule that it is not promoted.
- Variability is reported from catalogue fluxes only (attached epoch tables); several passers are formally inconsistent with constancy at catalogue-error level, which is also the level of aperture/deblending systematics here, and it is not used as evidence for any class.
- No spectroscopic confirmation exists for the tentative 1062 source; its star/galaxy nature is unresolved in these data.

## Reproduce

The attached code bundle contains the sample builder, the frozen selection with its three controls, the pixel verifier and re-renderer, the epoch recorder, the SIMBAD/NED cone searches with must-return controls, the on-disk DESI matcher, the figure maker and this generator, plus the dated rules file and the output tables (funnel counts at every cut for real and controls, calibration constants, blackbody and power-law locus, near-miss counts, all pixel verdicts automated and visual, known matches, DESI matches, Skydex matches and epoch summaries). `run_all.sh` lists the commands in order. L3 coadd images are not bundled; the pixel and figure scripts range-read only the needed coadds from the public bucket and retain nothing but the small cutout figures.
"""

open(f"{OUT}/{ID}.md", "w").write(md)
parts = []
for nm in ["funnel.csv", "calib.json", "locus.csv", "nearmiss.csv", "pixel_verdicts.csv", "pixel_verdicts2.csv", "visual_verdicts.csv", "known_matches.csv", "epochs_summary.csv", "desi_pfac_matches.csv", "skydex_matches.txt", "candidates.csv", "point_tier.csv"]:
    p = f"{W}/{nm}"
    if os.path.exists(p):
        parts.append(f"### {nm}\n" + open(p).read().rstrip() + "\n")
open(f"{OUT}/tables.txt", "w").write("\n".join(parts))
print("wrote", f"{OUT}/{ID}.md", len(md), "bytes; short_description", len(short))
