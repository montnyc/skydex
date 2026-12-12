---
id: roman-pfac-diff-transients-hendrik
name: "Six faint transient candidates in the Roman PFAC field (difference imaging)"
batch_count: 6
short_description: "Six faint new or brightening point sources in Roman's PFAC deep field, led by one rising for two months"
claim: "Candidates: six uncatalogued transients (24.7-26.1 AB at their brightest) found by difference imaging of public Roman WFI Level-2 exposures of programme 1084 (PFAC deep field) in F087/F106/F129/F184, 2026-10-01 to 2026-12-07. The lead, T23855 (RA 265.189709, Dec +73.011613), is a point source at the western end of a small elongated galaxy that brightened steadily in all five filters from 2026-10-29 to 2026-12-07 (F129 0.09 -> 0.47 µJy) and had not peaked by the last epoch; no spectra, types unknown."
claim_type: new discovery
status: candidate
kind: transient-candidates
moving: false
discoverer: "Hendrik (@Ginandstocks)"
discovered_date: "2026-12-11"
viewer: data-plot
images:
  cutout: findings/assets/roman-pfac-diff-transients-hendrik/T23855_f158_diff.webp
  cutouts:
  - src: findings/assets/roman-pfac-diff-transients-hendrik/T23855_f158_before.webp
    label: "T23855 · F158 · 2026-10-01 to 10-14 · before (median of 19 exposures)"
  - src: findings/assets/roman-pfac-diff-transients-hendrik/T23855_f158_2026-12-07.webp
    label: "T23855 · F158 · 2026-12-07 · 0.35 µJy in aperture (2 exposures)"
  - src: findings/assets/roman-pfac-diff-transients-hendrik/T23855_f158_diff.webp
    label: "T23855 · F158 · 2026-12-07 minus before"
  - src: findings/assets/roman-pfac-diff-transients-hendrik/T23855_rgb.webp
    label: "T23855 · colour F129/F158/F184 · 2026-11-06 · 18.5″"
  - src: findings/assets/roman-pfac-diff-transients-hendrik/T07334_rgb.webp
    label: "T07334 · colour F106/F129/F184 · 2026-12-01 · 18.5″"
  - src: findings/assets/roman-pfac-diff-transients-hendrik/T11921_rgb.webp
    label: "T11921 · colour F106/F129/F184 · 2026-12-01 · 18.5″"
  - src: findings/assets/roman-pfac-diff-transients-hendrik/T16725_rgb.webp
    label: "T16725 · colour F129/F158/F184 · 2026-11-06 · 18.5″"
  - src: findings/assets/roman-pfac-diff-transients-hendrik/T20586_rgb.webp
    label: "T20586 · colour F106/F129/F184 · 2026-12-01 · 18.5″"
  cutout_label: "Roman WFI L2 exposures resampled North up, East left (0.11″/px); grey frames 8.9″ shown 3x enlarged, colour frames native; dark dots are masked bad pixels"
  fov_arcsec: 8.9
  survey: auto
  blink_surveys: []
  scale_label: "grey frames 8.9″ across; colour frames 18.5″ across, ticks mark the candidate"
coords:
  ra_deg: 265.189709
  dec_deg: 73.011613
  epoch_mjd: 61381.2
identifiers:
  - "Roman-1084-T23855"
  - "Roman-1084-T07334"
  - "Roman-1084-T11921"
  - "Roman-1084-T16725"
  - "Roman-1084-T20586"
  - "Roman-1084-T23390"
summary_rows:
  - label: lead T23855
    value: "RA 265.189709 · Dec +73.011613"
    dim: "steady rise 10-29 → 12-07 in F087–F184 (F129 0.09 → 0.47 µJy ≈ 24.7 AB) · not yet at peak · 1.6″ from the centre of a small galaxy"
  - label: other candidates
    value: "T07334, T11921, T16725, T20586, T23390"
    dim: "new or rising point sources, 25.8–26.1 AB at their brightest, each seen on ≥ 2 nights in ≥ 3 filters"
  - label: search
    value: "304 slots · 1,520 differences"
    dim: "fake sources injected before alignment: ≥ 95 % recovered to 25.5 AB, 82 % at 25.5–26 (≥ 2 independent exposures)"
  - label: null control
    value: "3,808 vs 3 (S/N ≥ 8)"
    dim: "same-filter epochs close in time; the excess is mostly bright-star and roll-angle artefacts, removed by Gaia masking and stamp morphology, which the control does not test"
  - label: known objects
    value: "AT 2026amvp recovered blind"
    dim: "AT 2026amvq detected but lost to our consistency cut; AT 2026amvr below S/N 8; 6 other known PFAC transients not found"
  - label: TNS / Skydex
    value: "nothing within 1′ (TNS) / 8″ (Skydex)"
    dim: "TNS 2026-12-11 with canary SN 2011fe; Skydex main 0a06bb5 + all 404 PR heads"
viewer_data:
  export_pill: "T23855 · Roman WFI aperture photometry, 2026-10-01 to 2026-12-07"
  plot:
    mode: timeseries
    x_label: "Days since 2026-10-01"
    y_label: "Flux of T23855 in a 0.33″ aperture (µJy, includes ~0.1 µJy of underlying light)"
    x_min: -2
    x_max: 70
    y_min: 0
    y_max: 0.55
    legend_pos: top-left
    annotations:
    - x: 7
      y: 0.16
      text: "before: ~0.1 µJy, flat"
      align: center
      color: '#6b7280'
    - x: 61
      y: 0.50
      text: "F129 24.7 AB"
      align: right
      color: '#059669'
    series:
    - label: "F087"
      color: '#2563eb'
      style: points
      points: [[13, 0.05, 0.015], [66, 0.378, 0.013]]
    - label: "F106"
      color: '#0891b2'
      style: points
      points: [[9, 0.072, 0.011]]
    - label: "F129"
      color: '#059669'
      style: line+points
      points: [[2, 0.077, 0.016], [6, 0.09, 0.012], [36, 0.31, 0.018], [61, 0.468, 0.014]]
    - label: "F158"
      color: '#d97706'
      style: line+points
      points: [[0, 0.099, 0.004], [4, 0.061, 0.011], [6, 0.108, 0.007], [9, 0.101, 0.014], [13, 0.106, 0.011], [28, 0.178, 0.016], [36, 0.251, 0.015], [67, 0.348, 0.017]]
    - label: "F184"
      color: '#dc2626'
      style: line+points
      points: [[0, 0.086, 0.013], [6, 0.071, 0.022], [9, 0.068, 0.033], [13, 0.079, 0.027], [28, 0.162, 0.025], [36, 0.199, 0.017]]
reproduce:
  command: "python3 findings/code/roman-pfac-diff-transients-hendrik/build_tables.py"
  files:
    - path: findings/code/roman-pfac-diff-transients-hendrik/catalog.csv
      label: "The 6 candidates plus the blind recovery of AT 2026amvp (flagged): positions, dates, peak flux and AB, confidence, TNS result"
    - path: findings/code/roman-pfac-diff-transients-hendrik/lightcurves.csv
      label: "Per object, date and filter: mean flux of good exposures, error, AB or 3σ limit; also the rejected and low-confidence objects"
    - path: findings/code/roman-pfac-diff-transients-hendrik/build_tables.py
      label: "Rebuilds plot_points.json and the peak values offline from lightcurves.csv (stdlib)"
    - path: findings/code/roman-pfac-diff-transients-hendrik/README.md
      label: "Pipeline order, units, aperture caveat"
    - path: findings/code/roman-pfac-diff-transients-hendrik/pipeline/diffpipe2.py
      label: "Difference imaging with fake-source injection (uses diffpipe.py)"
    - path: findings/code/roman-pfac-diff-transients-hendrik/pipeline/diffpipe.py
      label: "Core image routines (download, background, alignment, matched filter, injection)"
    - path: findings/code/roman-pfac-diff-transients-hendrik/pipeline/build_slots.py
      label: "Groups overlapping exposures into slots"
    - path: findings/code/roman-pfac-diff-transients-hendrik/pipeline/mf_group.py
      label: "Shape cuts from injection, clustering, consistency, completeness"
    - path: findings/code/roman-pfac-diff-transients-hendrik/pipeline/mf_select.py
      label: "Candidate selection incl. Gaia bright-star mask (starcut.py)"
    - path: findings/code/roman-pfac-diff-transients-hendrik/pipeline/mf_lc.py
      label: "Forced photometry and stamps in every covering exposure"
    - path: findings/code/roman-pfac-diff-transients-hendrik/pipeline/persist_check.py
      label: "Detector-persistence check (rejected one earlier candidate)"
    - path: findings/code/roman-pfac-diff-transients-hendrik/stats/stats_1084.json
      label: "Cluster counts (science and control) and injection completeness"
    - path: findings/code/roman-pfac-diff-transients-hendrik/known_checks/tns_1084.json
      label: "TNS cone searches (1′) with canary SN 2011fe"
    - path: findings/code/roman-pfac-diff-transients-hendrik/known_checks/skydex_crossmatch.txt
      label: "Skydex cross-match (main 0a06bb5 and all PR heads, 2026-12-11)"
  repo: null
  data_inputs: "Public NASA Roman WFI Level-2 *_cal.asdf exposures of programme 1084 from https://stpubdata.s3.amazonaws.com/ (range requests), 2026-10-01 to 2026-12-07; Gaia DR3 for the bright-star mask."
credit:
  observed_by: "NASA Nancy Grace Roman Space Telescope, Wide Field Instrument (public early-mission data, programme 1084)"
  measured_by: "Hendrik (@Ginandstocks) with Claude (Anthropic) as AI research assistant"
  found_by: "Hendrik (@Ginandstocks) with Claude (Anthropic)"
data:
  survey: "NASA Roman Space Telescope WFI"
  release: "Public MAST/STScI S3 archive, Level-2 calibrated exposures, as of 2026-12-11"
  usage_rules: "Public NASA archive data; no proprietary period."
known_check:
  date: "2026-12-11"
  sources:
    - "IAU TNS cone search, 1′ around each position (canary SN 2011fe returned; AT 2026amvp returned at T20719)"
    - "Skydex: findings/ on main at 0a06bb5 (2026-12-11 17:56 UTC) and the changed files of all 404 PR heads, decimal and sexagesimal coordinates within 30″, plus ID strings"
    - "Gaia DR3 (G < 19) for the bright-star mask"
  result: "No TNS object within 1′ of any of the six. No Skydex entry within 8″; the nearest Skydex coordinates (8.8–27″) belong to other objects. The blind detection at 263.039835 +73.055394 is AT 2026amvp (roman-pfac-sn-r1) and is not claimed."
reported_to: "not yet"
---

## Evidence
**Lead object T23855 (265.189709 +73.011613).**
- **Rising in every filter.** The aperture flux was flat at about 0.1 µJy from 2026-10-01 to 10-14 (F158 0.099 ± 0.004 on 10-01 from 9 exposures, 0.106 ± 0.011 on 10-14). Then it rose: F158 0.178 (10-29), 0.251 (11-06), 0.348 ± 0.017 (12-07); F129 0.090 (10-07) → 0.310 (11-06) → 0.468 ± 0.014 (12-01); F184 0.079 (10-14) → 0.199 (11-06); F087 0.050 (10-14) → 0.378 (12-06). No epoch so far shows a decline.
- **On the sky, not on the detector.** In every detection night the source is equally bright in all exposures and at all detector positions (2–4 independent positions per night; `stats/persistence_check.json`), across several telescope roll angles.
- **Point-like, next to a galaxy.** The difference image is a point source at the western end of a small elongated galaxy, about 1.6″ from its centre. The "before" frame already shows a faint knot at the position (the ~0.1 µJy base level).

**The other five** were each detected on at least two nights in at least three filters, with consistent flux in all exposures of a night:
- **T07334** (265.108211 +72.896751): nothing from 10-01 to 11-06 (|flux| ≤ 0.03 µJy); 12-01 F106 0.168 ± 0.013, F129 0.136, F184 0.064; 12-06 F087 0.105; 12-07 F158 0.080. Much brighter at short wavelengths. No host visible.
- **T11921** (263.022129 +72.981823): nothing until 11-06; 12-01 F106 0.083, F129 0.061, F158 0.066; 12-06 F087 0.152 ± 0.011; 12-07 F158 0.114. Still rising.
- **T16725** (263.378992 +73.342690): nothing until 10-07; 10-14 F087 0.081, F158 0.041; 10-29 F158 0.128; then a plateau of about 0.15 µJy in F129/F158/F184 until 12-07 (F158 0.163 ± 0.016). A small galaxy lies 1.6″ south.
- **T20586** (264.627833 +72.919054): faint (0.02–0.04 µJy) in October; F158 0.060 on 11-06; 12-01 F106 0.137, F129 0.139, F184 0.114, each at three detector positions; 12-07 F158 0.168 ± 0.009.
- **T23390** (265.391134 +73.218571): 0.02 µJy in October, 0.04–0.07 on 10-29/11-06, then 0.10–0.13 µJy in F087/F106/F129/F158/F184 on 12-01 to 12-07.

**Search and controls (exact counts in `stats/stats_1084.json`).**
- 304 slots of overlapping exposures; 1,520 science differences (reference = median of exposures more than 3 days away), 66 control differences between same-filter epochs close in time.
- Fake point sources were injected into the raw exposures before alignment. Recovered with ≥ 2 independent exposures: 95–100 % from 20.5 to 25.5 AB, 82 % at 25.5–26, 30 % at 26–26.5 (F184: 73 % at 25–25.5).
- After shape cuts, ≥ 2 independent exposures, consistency and |S/N| ≥ 8: 3,808 science clusters against 3 control clusters. Most of the excess comes from artefacts that the control cannot see, because control pairs share the roll angle: saturated star cores with changing masks, diffraction spikes and halos rotating with the roll angle, and ring-shaped ghosts (mainly 12-01 F106/F129 and 12-06 F087). A Gaia mask around stars brighter than G = 17.5 (6–90″ by brightness), an amplitude cut, a "new or vanished" cut, forced photometry, stamp morphology and visual inspection reduced this to 18 point-like objects, then 10. A persistence check removed one more, and three were downgraded (see Left out). Six remain.

**Blind recovery of known objects.** AT 2026amvp was found without its position being given (our ID T20719; 12-01 F106 0.55 µJy, 24.54 AB in our aperture versus 23.98 reported to TNS). AT 2026amvq was detected (12-01 F129/F184, S/N 19) but removed by our consistency cut. AT 2026amvr had S/N 7.7, below the threshold. PFAC-SN-F1, R4, VAR-R5, SN 149014, AT 2026amwd and AT 2026amwe gave no cluster.

## Measured
Fluxes are means over the good exposures of one night in an r = 3 px (0.33″) aperture with a local annulus background, in µJy (1 MJy/sr × (0.11″)² = 0.2844 µJy), AB = 23.9 − 2.5 log10(µJy). **No aperture correction:** magnitudes are about 0.3–0.5 mag too faint, as the AT 2026amvp comparison shows. Fluxes include the light of anything underneath, and that matters most for T23855.

| ID | RA, Dec (deg) | Before | First seen | Brightest so far | Filters with detections |
|---|---|---|---|---|---|
| **T23855** (lead) | 265.189709, +73.011613 | flat ~0.10 µJy (10-01 to 10-14) | 10-29 | F129 0.468 ± 0.014 µJy ≈ 24.73 AB (12-01) | F087 F106 F129 F158 F184 |
| **T07334** | 265.108211, +72.896751 | none (10-01 to 11-06) | 12-01 | F106 0.168 ± 0.013 ≈ 25.84 AB (12-01) | F087 F106 F129 F158 F184 |
| **T11921** | 263.022129, +72.981823 | none (10-03 to 11-06) | 12-01 | F087 0.152 ± 0.011 ≈ 25.95 AB (12-06) | F087 F106 F129 F158 |
| **T16725** | 263.378992, +73.342690 | none (10-01 to 10-07) | 10-14 | F158 0.163 ± 0.016 ≈ 25.87 AB (12-07) | F087 F129 F158 F184 |
| **T20586** | 264.627833, +72.919054 | 0.02–0.04 µJy | 11-06 | F158 0.168 ± 0.009 ≈ 25.84 AB (12-07) | F106 F129 F158 F184 |
| **T23390** | 265.391134, +73.218571 | ~0.02 µJy | 10-29 (weak), 12-01 | F158 0.129 ≈ 26.13 AB (12-07) | F087 F106 F129 F158 F184 |

All per-night values are in `lightcurves.csv`.

## Inferred
- **T23855:** most likely a supernova or another slow extragalactic transient in or near the small galaxy. It has risen for at least 5 weeks without peaking. Its type and redshift are unknown.
- **T07334, T11921:** new sources appearing between 11-06 and 12-01, probably supernovae. T07334 is much brighter at short wavelengths (blue), and no host is visible.
- **T16725:** a new source with a 6-week plateau. A plateau supernova or a variable nucleus are both possible.
- **T20586, T23390:** a faint source was already there before the rise. A supernova in a faint host or a brightening galaxy nucleus (AGN) are both possible.

## Confidence
These are judgment calls, not computed probabilities. T23855: high that it is real and new on the sky. T07334, T11921, T16725, T20586: medium. T23390: low-medium (slow, small change). The false-positive rate of the batch is not quantified. The control run does not cover roll-angle artefacts, and one earlier candidate turned out to be detector persistence.

## Left out
- **T19176** (265.024404 +72.840975): rejected. All detections are on one detector position (WFI08), and in each filter sequence only the first exposure is bright (0.23–0.31 µJy) while the following exposures show about 0.05 µJy. This is detector persistence.
- **Low confidence, not claimed:** T24310, T24299, T23515. Each was detected on 12-06 in F087 only; on 12-07 in F158 only one of two exposures shows the signal. T21149, T20601 and T21105 appear on 12-01 only. T23347, T23437 and T23884 appear on 12-06 F087 only, the night with ring ghosts.
- **Rejected artefacts:** T20487 (12-01 F106/F129 signal, but nothing in 28 F158 exposures of the same night), six ring ghosts, and all the brightest clusters (bright stars and spikes).
- **Not checked one by one:** 322 changes of already existing sources (variable stars or AGN), and 1,116 "new or vanished" clusters that failed the consistency cut. The loss of AT 2026amvq shows that this cut also removes real objects.
- F158 was searched only in 11 slots around known transients (recovery test). Programme 1043 and the 1042↔1096 F184 pair were searched in the same way and gave no candidate.

## Open questions
- Later PFAC epochs would show whether T23855, T11921 and T20586 peak and fade like supernovae.
- An aperture correction, measured on stars, would put the magnitudes on an absolute scale.
- A control that includes roll-angle changes, and a per-sequence persistence test inside the pipeline, would quantify the false-positive rate.

## Reproduce
`findings/code/roman-pfac-diff-transients-hendrik/README.md` lists the pipeline order. `build_tables.py` rebuilds the plot points and peak values offline from `lightcurves.csv`. The pipeline scripts download the public cal files by HTTPS range request from `stpubdata.s3.amazonaws.com`. Raw images and stamp arrays are not included.
