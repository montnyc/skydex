---
id: wise-j195159-ir-excess-fade-hendrik
name: "WISEA J195159.13+265418.1"
short_description: "Galactic-plane star lost a 1.5-mag WISE infrared excess in 2016-2018 while staying optically constant"
claim: "Candidate: the WISE source at RA 297.99642, Dec +26.90524 (l = 63.52, b = -0.05) dimmed by 1.5 mag in W1 and 1.6-1.8 mag in W2 between 2016 and 2018, its colour falling from W1-W2 = 0.23 to the photospheric 0.01; it stayed flat for six years and brightened again by 0.3 mag in the last NEOWISE visit (2024). The optical counterpart is constant to 0.02-0.03 mag in ZTF g and r over 2018-2025. Not in SIMBAD, VSX, MIRONG/WTP or Skydex; VarWISE lists it only as variable. TNS was not checked."
claim_type: new discovery
status: candidate
kind: infrared-excess-variable-star
moving: false
discoverer: "Hendrik (@Ginandstocks)"
discovered_date: "2026-12-11"
viewer: data-plot
images:
  cutout: "findings/assets/wise-j195159-ir-excess-fade-hendrik/lightcurve.webp"
  cutout_label: "Own figure from public NEOWISE-R, AllWISE and ZTF photometry (not a sky image)"
  crosshair: false
  fov_arcsec: 60
  survey: auto
coords:
  ra_deg: 297.99642
  dec_deg: 26.90524
  epoch_mjd: null
identifiers:
  - "WISEA J195159.13+265418.1"
  - "VarWISE J195159.14+265418.7"
  - "2MASS J19515913+2654180"
  - "Gaia DR3 2027167737016113664"
  - "Gaia DR3 2027167737016113152"
summary_rows:
  - label: galactic coords
    value: "l = 63.52, b = -0.05"
    dim: "Vulpecula, Galactic mid-plane; found in a random dense-field search, not a known star-forming region"
  - label: bright state
    value: "W1 10.45, W2 10.18 (AllWISE 2010)"
    dim: "peak W1 10.02, W2 9.79 (late 2015) · W1-W2 = 0.23 (2014-2016)"
  - label: fade
    value: "-1.5 mag W1, -1.6 mag W2 (2016 -> 2018)"
    dim: "plateau 2018-2023: W1 11.56 ± 0.03, W2 11.55 ± 0.04 (rms of 11 visits), W1-W2 = 0.01"
  - label: 2024
    value: "W1 11.26, W2 11.19"
    dim: "last NEOWISE visit (MJD 60450): rising again by 0.3 mag in both bands"
  - label: optical
    value: "ZTF r 16.91, g 18.58, constant"
    dim: "scatter of 30-day medians 0.016 (r) and 0.028 (g) mag, 2018-2025, including 2024"
  - label: vanished excess
    value: "W1 10.94, W2 10.54 (W1-W2 = 0.39)"
    dim: "2010 minus plateau flux; ~1500-2000 K if blackbody (assumption)"
  - label: not done
    value: "TNS not checked; no spectrum; no distance"
    dim: "Gaia DR3 has only 2-parameter solutions (close optical pair, ipd_frac_multi_peak 39 %)"
viewer_data:
  export_pill: "WISEA J195159.13+265418.1 · vanishing near-IR excess (-1.5 mag, 2016-2018), optically constant"
  plot:
    mode: timeseries
    x_label: "Year"
    y_label: "NEOWISE-R visit median (Vega mag)"
    invert_y: true
    legend_pos: bottom-left
    series:
      - label: "W1 (3.4 µm)"
        color: "#1f6fb4"
        style: "points"
        points: [[2014.330, 10.45, 0.021], [2014.820, 10.488, 0.023], [2015.320, 10.26, 0.021], [2015.811, 10.016, 0.024], [2016.318, 10.624, 0.022], [2016.794, 10.793, 0.022], [2017.322, 11.141, 0.026], [2017.781, 11.476, 0.024], [2018.319, 11.609, 0.028], [2018.769, 11.574, 0.022], [2019.324, 11.56, 0.022], [2019.774, 11.596, 0.024], [2020.322, 11.55, 0.028], [2020.771, 11.57, 0.031], [2021.319, 11.534, 0.03], [2021.768, 11.571, 0.023], [2022.324, 11.486, 0.021], [2022.773, 11.579, 0.025], [2023.321, 11.537, 0.024], [2023.770, 11.564, 0.024], [2024.318, 11.263, 0.023]]
      - label: "W2 (4.6 µm)"
        color: "#c8432b"
        style: "points"
        points: [[2014.330, 10.214, 0.023], [2014.820, 10.302, 0.021], [2015.320, 9.99, 0.021], [2015.811, 9.79, 0.021], [2016.318, 10.449, 0.023], [2016.794, 10.58, 0.021], [2017.322, 11.0, 0.021], [2017.781, 11.458, 0.024], [2018.319, 11.55, 0.027], [2018.769, 11.589, 0.03], [2019.324, 11.572, 0.023], [2019.774, 11.568, 0.023], [2020.322, 11.571, 0.027], [2020.771, 11.557, 0.027], [2021.319, 11.548, 0.023], [2021.768, 11.541, 0.024], [2022.324, 11.488, 0.023], [2022.773, 11.596, 0.025], [2023.321, 11.48, 0.023], [2023.770, 11.551, 0.023], [2024.318, 11.192, 0.023]]
      - label: "AllWISE 2010 (W1, W2)"
        color: "#64748b"
        style: "points"
        points: [[2010.33, 10.45, 0.03], [2010.33, 10.18, 0.03]]
reproduce:
  command: "python3 findings/code/wise-j195159-ir-excess-fade-hendrik/analyze.py"
  files:
    - path: "findings/code/wise-j195159-ir-excess-fade-hendrik/analyze.py"
      label: "Recomputes all numbers in this entry and the light-curve figure from the attached tables"
    - path: "findings/code/wise-j195159-ir-excess-fade-hendrik/neowise_visit_lightcurve.csv"
      label: "NEOWISE-R visit medians W1/W2 with errors, detection counts and per-visit zero points (pipeline output)"
    - path: "findings/code/wise-j195159-ir-excess-fade-hendrik/neowise_single_exposures.csv"
      label: "All NEOWISE-R single-exposure detections within 2.5 arcsec (neowiser_p1bs_psd)"
    - path: "findings/code/wise-j195159-ir-excess-fade-hendrik/allwise_2010_single_exposures.csv"
      label: "AllWISE 2010 multi-epoch photometry within 3 arcsec (allwise_p3as_mep)"
    - path: "findings/code/wise-j195159-ir-excess-fade-hendrik/ztf_30d_bins.csv"
      label: "ZTF g/r light curve, catflags = 0, 30-day medians"
    - path: "findings/code/wise-j195159-ir-excess-fade-hendrik/pipeline/pipe.py"
      label: "Search pipeline: source finding, visit binning, quality cuts, selection"
    - path: "findings/code/wise-j195159-ir-excess-fade-hendrik/pipeline/run_field.py"
      label: "Per-field run with null controls (visit permutation, W1/W2 decoupling) and injection-recovery"
    - path: "findings/code/wise-j195159-ir-excess-fade-hendrik/pipeline/summary_controls.json"
      label: "Search totals, null-control counts, injection recovery and positive-control results"
  data_inputs: "IRSA TAP: neowiser_p1bs_psd (field D05: cone of radius 0.07 deg, centre in pipeline/fields.txt), allwise_p3as_psd/mep, fp_psc, varwisepure; IRSA ZTF light-curve service; Gaia DR3 TAP; SIMBAD (Harvard mirror)"
credit:
  observed_by: "NASA WISE / NEOWISE-R, ZTF, 2MASS, Gaia (public archives)"
  measured_by: "Hendrik (@Ginandstocks) with Claude (Anthropic)"
  found_by: "Hendrik (@Ginandstocks) with Claude (Anthropic)"
data:
  survey: "NEOWISE-R single exposures + AllWISE + ZTF"
  release: "NEOWISE-R final (through 2024), AllWISE, ZTF public light curves, Gaia DR3, 2MASS PSC"
  usage_rules: "Public NASA/IPAC IRSA, ESA Gaia and ZTF archive data."
known_check:
  date: "2026-12-11"
  sources:
    - "SIMBAD (Harvard mirror TAP, 60 arcsec cone)"
    - "AAVSO VSX via VizieR CfA mirror (B/vsx/vsx, 60 arcsec)"
    - "VarWISE (IRSA varwisepure / varwiseext, 6 arcsec)"
    - "Gaia DR3 gaia_source and vari_summary"
    - "MIRONG (J/ApJS/252/32) and WTP lists (arXiv:2401.01403, arXiv:2606.31926)"
    - "Skydex main 0192b4d5 plus 362 refs/pull/* (2026-12-11 12:32 UTC); re-checked against main 64e41fd3"
    - "TNS: NOT checked (query blocked in our session, HTTP 403 on direct access)"
  result: "No entry in SIMBAD or VSX within 60 arcsec; no Gaia DR3 variability classification; not in MIRONG/WTP; no Skydex finding at these coordinates. VarWISE lists the source as variable (vartype 'cv', W1 amplitude 1.01) without further classification. TNS gap is open."
reported_to: "not yet"
---

## Evidence
- **Both bands, many epochs.** The change is seen in W1 and W2 in 21 consecutive half-year NEOWISE-R visits (each the median of ~12-17 quality-cut single exposures). The fade runs smoothly over 2016.3-2018.3 (5 visits). The six-year plateau has an rms of only 0.03 mag.
- **Independent 2010 epoch.** AllWISE single exposures (2010) give W1 = 10.45 and W2 = 10.18, matching the 2014 NEOWISE level. The source was bright for at least 2010-2016.
- **Not an artefact:**
  - no moon-masked frames in the deviating visits;
  - detections with artefact flags (diffraction, halo, ghost, latent) are excluded;
  - nb > 1 in < 1 % of detections; not saturated (W1 ≥ 10.0);
  - six neighbours within 50 arcsec in the same frames vary by only 0.05-0.14 mag and do not follow the fade;
  - the bright stars (W1 < 8) at 77-192 arcsec are steady;
  - the per-visit zero point is < 0.02 mag.
- **Where the change is.** In the bright state the NEOWISE centroid lies on 2MASS J19515913+2654180 (K = 11.25), which is also the ZTF star. In the plateau the centroid moves 0.8 arcsec towards a fainter 2MASS source 3.7 arcsec to the NE (K = 12.03, J-K = 2.4). The variable flux therefore sits at the position of the ZTF star, within about 0.5 arcsec.
- **Search controls** (60 random fields, 8.6 deg², 132 544 sources, of which 44 093 have usable W1+W2 light curves):
  - visit-order permutation gives 1.0 false hits per full run;
  - W1/W2 decoupling gives 1.3 false hits per run, against 28 real hits;
  - injected step brightenings of 0.5 mag are recovered at 92 %;
  - 14 out of 14 known WTP/MIRONG infrared flares placed in control fields were recovered blind.

  The other 27 hits were AGN variability (26) and one artefact.

## Measured
| Epoch | W1 | W2 | W1-W2 |
|---|---|---|---|
| AllWISE 2010.3 | 10.45 | 10.18 | 0.27 |
| NEOWISE 2014.3-2016.8 (bright) | 10.02-10.79 | 9.79-10.58 | 0.23 (median) |
| NEOWISE 2018.3-2023.8 (plateau, 11 visits) | 11.56 ± 0.03 | 11.55 ± 0.04 | 0.01 |
| NEOWISE 2024.3 (last visit) | 11.26 ± 0.02 | 11.19 ± 0.02 | 0.07 |

- **ZTF optical:** g = 18.58 and r = 16.91. The 30-day medians from 2018 to 2025 scatter by 0.028 mag (g) and 0.016 mag (r), with no change in 2024.
- **2MASS (1998):** J = 12.82, H = 11.75, K = 11.25 at the variable position.
- **Gaia DR3:** two 2-parameter sources, G = 17.06 and 17.38, 0.4 arcsec apart, with high multi-peak fractions. This is a close optical pair or a blend; there is no parallax.

## Inferred
- **The vanished component.** It is the 2010 flux minus the plateau flux, with W1 = 10.94, W2 = 10.54 and W1-W2 = 0.39. If it is a single blackbody, this corresponds to roughly 1500-2000 K, i.e. hot dust near the sublimation temperature. This is an assumption: no W3/W4 variability data exist after 2010.
- **The plateau** has W1-W2 ≈ 0. This is consistent with a bare stellar photosphere.
- **Possible explanations** (not decided):
  - an episode of hot circumstellar dust that dispersed and is re-forming without obscuring the star optically. Examples are an R CrB-like or other dust-forming evolved star, a variable inner disk of a young star, or dust from a collision;
  - an optically invisible, embedded long-period variable unresolved from the optical pair (within ~0.5 arcsec).
- **Physical scale:** no distance is available, so luminosity and dust mass are not estimated.

## Confidence
These are judgment calls, not computed probabilities.
- **The infrared change is real:** high.
- **It is new:** medium. It has no classification in any catalogue we checked; VarWISE only flags it as variable, and TNS was not checked.
- **The physical interpretation:** low.

## Left out
- Single exposures with cc_flags ≠ 0, moon masking, nb > 1 or saturation were excluded. Visits were kept only with a detection fraction ≥ 60 % and ≥ 4 good points.
- Pre-2010 mid-infrared data were not used.
- unTimely coadds were not used, because they end in 2020.

## Open questions
- Is the variable flux from one component of the close Gaia pair or from a hidden third source? Resolved near-infrared imaging (AO, K/L band) can tell.
- Optical and near-infrared spectra: is the star an evolved giant, a young star, or something else?
- Gaia DR4 epoch photometry (2014-2019) would show whether the optical star changed during the 2016-2018 fade.
- SPHEREx spectrophotometry or new 3-5 µm photometry would show whether the 2024 rise continues.
- TNS check still to do.

## Reproduce
- **Numbers and figure:** `python3 findings/code/wise-j195159-ir-excess-fade-hendrik/analyze.py`.
- **Full search:** `pipeline/fields.py` (seed 20261211), `pipeline/dl.py <field> <ra> <dec> <radius> <dir>` (IRSA TAP), `pipeline/run_field.py <parquet> <ra> <dec> <out.pkl>`. Field D05 is listed in `pipeline/fields.txt`. The source is #309 in that field.

## Corrections
- 2026-12-11: draft created.
