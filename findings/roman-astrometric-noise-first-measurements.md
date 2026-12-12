---
id: roman-astrometric-noise-first-measurements
name: 'First measurements of the Roman Space Telescope astrometric noise from commissioning guide-window telemetry'
batch_count: null
short_description: 'The first empirical astrometric noise budget for the Roman Space Telescope, from public commissioning telemetry'
claim: 'From 82 guided commissioning visits of the Nancy Grace Roman Space Telescope (all public via MAST/CaSSI), the first empirical astrometric noise budget is measured: (1) the cross-detector differential-astrometry floor is about 7.3e2 µas/√Hz, white across 0.011–2.5 Hz and dominated by guide-star photon noise (44 µas per 138-s exposure, 25 times below the per-star photon noise of 1.1 mas); (2) the leakage of the common-mode attitude correction into the differential channel is |L| = 0.008 ± 0.005 (95% envelope below 2%), contributing up to 10% of in-band differential variance; (3) the common-mode correction floor itself is a heavy-tailed population (δ 9.5e4, ε 7.1e4, ζ 4.5e5 µas/√Hz median at 0.011–0.1 Hz, visit-to-visit scatter up to 6 times the median) with two persistent roll-channel spacecraft modes at 0.955 and 1.596 Hz and no narrow lines at signal-to-noise 5 or more anywhere; and (4) in three contiguous 3,080–5,328 s visits the common-mode red rise continues toward 1.9e-4 Hz with no white floor. These are commissioning-era measurements that bound the feasibility of microhertz gravitational-wave searches with Roman: the differential noise budget closes in-band with an order of magnitude of margin, while mean-deflection recovery remains unproven pending survey-cadence data.'
claim_type: measurement
status: published
kind: space telescope astrometric noise budget (instrument characterization; gravitational-wave search feasibility)
moving: false
discoverer: '@pmcao, GLM-5 multi-agent research program'
discovered_date: '2026-12-12'
viewer: data-plot
images:
  cutout: null
  cutout_label: null
  fov_arcsec: 36
  survey: auto
  blink_surveys: []
  scale_label: null
  figure: null
  figure_caption: null
coords:
  ra_deg: null
  dec_deg: null
  epoch_mjd: null
identifiers: []
viewer_data:
  export_pill: "Roman commissioning astrometry · differential floor ≈7.3×10² µas/√Hz (white) · leakage |L| ≈ 0.8% · 82 visits, all public"
  plot:
    mode: points
    title: "Roman astrometric noise spectra: common-mode (82-visit stack) vs differential (10 detector pairs), with the 3-long-visit gate-band probe"
    x_label: "log₁₀ frequency (Hz)"
    y_label: "log₁₀ amplitude spectral density (µas/√Hz)"
    x_min: -4.0
    x_max: 0.5
    y_min: 2.0
    y_max: 6.8
    legend_pos: bottom-left
    series:
      - label: "δ common-mode (82-visit stack median)"
        color: "#2563eb"
        style: points
        points:
          - [-1.480, 4.976]
          - [-0.500, 4.959]
          - [0.199, 3.925]
      - label: "ε common-mode (82-visit stack median)"
        color: "#0891b2"
        style: points
        points:
          - [-1.480, 4.853]
          - [-0.500, 4.849]
          - [0.199, 3.944]
      - label: "ζ roll common-mode (82-visit stack median)"
        color: "#ea580c"
        style: points
        points:
          - [-1.480, 5.649]
          - [-0.500, 5.330]
          - [0.199, 4.918]
      - label: "δ gate-band probe (3 contiguous visits, 3,080–5,328 s; limits below ~10⁻³ Hz)"
        color: "#7c3aed"
        style: points
        points:
          - [-3.364, 6.291]
          - [-2.762, 5.693]
          - [-2.241, 5.110]
      - label: "Differential, x-axis (median of 10 detector pairs)"
        color: "#16a34a"
        style: points
        points:
          - [-1.480, 2.999]
          - [-0.500, 2.904]
          - [0.199, 2.882]
      - label: "Differential, y-axis (median of 10 detector pairs)"
        color: "#65a30d"
        style: points
        points:
          - [-1.480, 3.040]
          - [-0.500, 2.927]
          - [0.199, 2.848]
reproduce:
  command: "python3 glm/pilots/data/analysis/gw_noise_analysis.py (single visit); python3 glm/pilots/data/face_stack/gw_multivisit_stack.py (82-visit stack); python3 glm/pilots/data/analysis/gw_centroid_proxy.py (differential + leakage)"
  files: []
  repo: "https://github.com/pmcao/sky/tree/glm-roman-program/glm"
  data_inputs: "Roman L1 guide-window + FACE telemetry via MAST/CaSSI (anonymous): POST https://mast.stsci.edu/search/cassi/api/v0.1/roman/search/GW1, fileType 'Guide Window Level 1 Face'; 140 of 9,398 files, 2026-09-28 to 2026-12-08"
summary_rows:
- label: Data
  value: '82 WIM_TRK visits, 33 dates, 29 programs (2026-09-28 to 2026-12-08); 140 of 9,398 FACE attitude files; 5 detectors, 459 flight centroids, 10 detector pairs'
  dim: all public, anonymous, no MAST token
- label: Differential floor
  value: '≈7.3×10² µas/√Hz, white 0.011–2.5 Hz'
  dim: 48–63× common-mode rejection; scales as quadrature of per-star photon noise — noise-dominated, not systematics-dominated
- label: Common-mode leakage
  value: '|L| ≈ 0.008 (95% ≲ 0.02)'
  dim: resolved at up to 5.7σ per pair-axis, not consistent with zero
- label: Common-mode floor
  value: 'δ 9.5×10⁴ / ε 7.1×10⁴ / ζ 4.5×10⁵ µas/√Hz'
  dim: heavy-tailed population; roll channel is the weak link (ζ/δ ratio 231)
- label: Spacecraft modes
  value: 'ζ 0.955 Hz (78% of visits) and ζ 1.596 Hz (82%) persistent'
  dim: no SNR≥5 narrow lines anywhere in the stacked spectra
- label: Gate-band probe
  value: 'red rise continues to 1.9×10⁻⁴ Hz, no white floor'
  dim: from 3 contiguous 3,080–5,328 s visits — trend-suppressed limit, not a floor
---

## Evidence
- **What this is.** The first empirical astrometric noise budget for the Nancy Grace Roman Space Telescope, measured from its guide-window telemetry (FACE attitude files and Level-1 guide-window products) during commissioning, before science operations begin on 2027-01-01. All data are public (MAST/CaSSI, anonymous access, no token); every number below comes from the printed stdout of scripts retained with the analysis.
- **Data.** 140 FACE attitude files downloaded from the 9,398-file CaSSI catalog; 82 guided (WIM_TRK) visits used, spanning 33 dates and 29 programs from 2026-09-28 to 2026-12-08. Guide-window centroids: 459 flight centroids across 5 detectors of visit r0101801003001001029, 10 detector pairs. Units verified against the official RDox schema (attitude angles in radians); the unit chain is validated by a round-trip of FACE δ/ε into detector centroids at 1.000 ± 0.005.
- **Method.** Lomb–Scargle periodograms of the attitude channels (cadence verified at 5.051 Hz, placeholder epochs masked); a median-stack across visits (level determination tightened by the full measured √N = 9.1×); cross-detector differential series d = c_i − A_ij·c_j with 48–63× common-mode rejection; time-domain regression of the differential on FACE for the leakage transfer coefficient. Operational rules discovered and applied: clip on quality flags (a statistical 6-MAD clip silently deletes real common-mode rocking events), screen visits on roll-channel noise (extreme ζ outliers reach 53× the median), and verify file attribution before parsing.
- **Cross-validation.** The single-visit floor (Wave 11) proved real but favorable (δ 23rd / ε 39th / ζ 4th percentile of the visit population); one prior agent's median-ASD values and claimed spectral lines did not reproduce and were flagged as its bug. A previously reported ε 0.24 Hz mode appeared in only 2 of 82 visits and is struck from the mode list; the ζ modes are confirmed by persistence testing (78% and 82% of visits, frequencies stable to ±0.013 Hz).

## Measured

| Quantity | Value | Band | Evidence tier |
| --- | --- | --- | --- |
| Differential-astrometry floor | ≈7.3×10² µas/√Hz | 0.011–2.5 Hz | measured, white, noise-dominated (scales with per-star photon noise) |
| Differential reference per exposure | 44 µas | per 138-s GBTDS exposure | 25× below the 1.1 mas per-star photon noise |
| Common-mode leakage \|L\| | 0.008 ± 0.005 (95% ≲ 0.02) | regression, time domain | resolved at up to 5.7σ per pair-axis; removes only 2–11% of differential variance |
| Common-mode floor (δ/ε/ζ) | 9.5×10⁴ / 7.1×10⁴ / 4.5×10⁵ µas/√Hz | 0.011–0.1 Hz median-stack | heavy-tailed: visit scatter std/median 2.7 (δ) to 6.0 (ζ) |
| Persistent roll modes | ζ 0.9548 ± 0.0133 Hz (78% of visits); ζ 1.5961 ± 0.0134 Hz (82%) | — | stable spacecraft modes, ~3–4× continuum |
| Narrow lines | none at SNR ≥ 5 | full stacked band | across all 82 visits |
| Gate-band behavior | red rise continues; δ ~2×10⁶ µas/√Hz (trend-suppressed) at 1.9×10⁻⁴–10⁻³ Hz | 1.9×10⁻⁴ Hz and above | 3 contiguous 3,080–5,328 s visits — a limit, not a floor |

## Inferred
- **The differential noise budget for microhertz gravitational-wave searches closes in-band, with margin.** A white 7.3×10² µas/√Hz floor is 25× below the per-star photon noise; if it stays white to 10⁻⁴ Hz, season-averaging lands within about a factor 2 of the 0.1 µas mean-recovery floor. Bright-star strain limits of order h_c ~ 10⁻¹⁴ are not threatened by the attitude channel in-band.
- **Mean-deflection recovery (the route to SNR ~ 70 on a stochastic background) remains unproven and is now empirically cautionary.** The common-mode red rise continues toward the gate band with no white floor observed; the roll channel is the weak link (ζ/δ formal-σ ratio 231, projecting ~2,900–5,800 µas/√Hz differentially at field scale). The decisive measurement requires contiguous multi-hour guided sequences — i.e., Galactic Bulge survey data from February 2027.
- **Pipeline requirements that no document had pinned down are now measured:** visit-level roll-noise screening is mandatory before stacking (the floor is a population, not a number); leakage must be modeled as a transfer function, not assumed zero (0.8% of a common mode that is ~100× louder is 30–50% of the differential floor in-band); and a misregistered dither pair was caught inside a delivered 4-frame coadd — per-frame astrometric QA must gate every daily stack.

## Confidence
- **High** in the printed numbers: units verified against the RDox schema; the unit chain round-trips at 1.000 ± 0.005; the stack compression matches the measured √N; the analysis is seeded and run-twice-identical where applicable; two independent agent implementations cross-validate the band RMS to ≤1%.
- **Medium** in the extrapolations: FACE records the disturbance the attitude control absorbed, not the residual (the leakage coefficient is post-cancellation, since FACE is derived from the same guide stars); only 5 of 18 detectors are differenced; nothing below 1.9×10⁻⁴ Hz is constrained; and these are commissioning operations, not survey ops. The gate-band statement is a trend-suppressed limit, not a floor.
- **That the measurements are first:** verified by the program's literature scans (2024–2026) — no published astrometric noise budget for Roman exists; the guiding telemetry became publicly searchable on 2026-12-08.

## Where everything lives
Full analysis reports: `glm/pilots/33-45*.md`; manuscript draft: `glm/papers/50-roman-astrom-noise-note-v0.1.md`; scripts and printed stdout: `glm/pilots/analysis/` (repo: pmcao/sky, branch glm-roman-program); raw data re-downloadable via the documented MAST/CaSSI recipes.
