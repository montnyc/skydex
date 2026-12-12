---
id: tess-qlp-single-duo-transit-candidates-hendrik
name: 3 TESS single/duo-transit giant-planet candidates from blind QLP searches (north and south)
batch_count: 3
short_description: 'Three transiting-planet candidates from blind TESS single-event searches: a 20.4 d, a duo-transit and a 32.2 d object'
subtitle: TESS QLP + TESS-SPOC/TGLC + own TESScut photometry · lead TIC 60649942 (P = 20.37 d) · TIC 435235950 (duo, 725.5 d apart) · TIC 91638966 (weaker, P = 32.23 d)
claim: 'Three transiting-planet candidates from two blind single-event searches of TESS QLP full-frame-image light curves of faint dwarfs (Tmag 12 to 13.5), none of them in the TOI, CTOI, NASA Exoplanet Archive, SIMBAD-type or Skydex lists checked on 2026-12-11. Lead: TIC 60649942 shows three flat-bottomed 11 ppt, 5.6 h transits (sectors 55, 55, 82) on one period of 20.37054 d; about 1.6 Rjup if on target. Second: TIC 435235950 shows two 25 ppt, 6 h transits 725.50 d apart (sectors 56 and 83); 28 periods between 25.9 and 725.5 d remain; about 1.2 Rjup. Weaker side candidate: TIC 91638966 shows three 4 ppt, 4.5 h dips (sectors 3, 30, 104) on one period of 32.2273 d; each dip is weak (box SNR 4 to 11) and the period rests on the weakest, sector-3 dip; about 10 Rearth. All dips are seen in at least two independent photometry sources with difference images on the star and no secondary eclipse. Stellar or brown-dwarf companions and blends are not excluded for any of them.'
claim_type: new discovery
status: candidate
kind: transiting planet candidates
moving: false
discoverer: Hendrik (@Ginandstocks)
discovered_date: '2026-12-11'
viewer: data-plot
images:
  cutout: findings/assets/tess-qlp-single-duo-transit-candidates-hendrik/tic-60649942.webp
  cutouts:
  - src: findings/assets/tess-qlp-single-duo-transit-candidates-hendrik/tic-60649942.webp
    label: 'Lead, TIC 60649942: the three transits (QLP black, TESS-SPOC blue, own TESScut green) and difference images'
  - src: findings/assets/tess-qlp-single-duo-transit-candidates-hendrik/tic-435235950.webp
    label: 'TIC 435235950: the two transits 725.5 d apart and difference images'
  - src: findings/assets/tess-qlp-single-duo-transit-candidates-hendrik/tic-91638966.webp
    label: 'Weaker side candidate, TIC 91638966: the three shallow dips (S3, S30, S104) and difference images'
  cutout_label: Own figures from TESS data (not sky images)
coords:
  ra_deg: 329.530968
  dec_deg: 14.878586
  epoch_mjd: 57388.0
identifiers:
- TIC 60649942
- Gaia DR3 1768638601593132032
- 2MASS J21580741+1452427
- UCAC4 525-145147
- TIC 435235950
- Gaia DR3 2813440493572665088
- 2MASS J23273393+1434092
- UCAC4 523-151273
- TIC 91638966
- Gaia DR3 4953642797616088192
- 2MASS J02385512-3649234
- UCAC4 266-002708
- WISE J023855.14-364923.5
summary_rows:
- label: lead
  value: TIC 60649942 · P = 20.37054 d · 3 transits (S55, S55, S82)
  dim: 11.0-11.8 ppt, 5.6 h, flat bottom; about 1.6 Rjup on a 1.55 Rsun G star; TESS-SPOC 43 sigma; confidence moderate (judgment)
- label: second
  value: TIC 435235950 · duo-transit S56/S83, 725.50 d apart
  dim: 24.8 and 26.0 ppt, 5.6 and 6.2 h, U-shaped; 28 allowed periods 25.9-725.5 d; about 1.2 Rjup on a 0.77 Rsun K dwarf; confidence moderate (judgment)
- label: weaker side candidate
  value: TIC 91638966 · P = 32.2273 d · 3 dips (S3, S30, S104)
  dim: 4 ppt, 4.5 h, about 10 Rearth; single-dip box SNR 4-11; the period depends on the weak sector-3 dip; confidence moderate to low (judgment)
- label: searches
  value: 'part B (north): 502,409 QLP light curves of S82-86 and the northern half of S91/92; part A (south): 202,199 QLP light curves of S104'
  dim: dwarfs, Tmag 12-13.5; part B only stars with 1-2 QLP sectors
- label: sensitivity
  value: deep events only
  dim: 'part B injection: 40 per cent recovered at 4-10 ppt, 85 per cent at 10-20 ppt (S82-86), lower in S91/92; part A: about 24 per cent at expected SNR 7.5-10, 70 per cent above SNR 15'
- label: known-TOI recovery
  value: part B 81 per cent (exp. SNR 10-20) and 88 per cent (> 20) per transit; part A 73 per cent per transit, 95 per cent per TOI (exp. SNR >= 10)
- label: false-alarm control
  value: mirrored-flux control not clean in either search
  dim: flares, asteroid crossings and scattered light become dips; candidates rest on individual vetting, not on search statistics
- label: not done
  value: no high-resolution imaging, spectra or radial velocities; VSX check incomplete
viewer_data:
  plot:
    mode: phase
    x_label: Hours from mid-transit
    y_label: Relative flux (ppt)
    series:
    - label: 'TIC 60649942: TESS QLP sector 55, 30-minute bins'
      style: points
      points:
      - - -11.652
        - 0.57
      - - -11.235
        - -1.15
      - - -10.735
        - 2.08
      - - -10.152
        - 0.97
      - - -9.652
        - -2.37
      - - -9.235
        - 0.41
      - - -8.652
        - 0.48
      - - -8.152
        - 0.01
      - - -7.652
        - -0.3
      - - -7.152
        - 1.39
      - - -6.068
        - -0.71
      - - -5.735
        - -0.5
      - - -5.235
        - -2.06
      - - -4.568
        - 0.69
      - - -3.651
        - -1.84
      - - -3.151
        - 0.35
      - - -2.651
        - -2.08
      - - -2.235
        - -6.9
      - - -1.651
        - -10.34
      - - -0.651
        - -13.12
      - - -0.235
        - -10.67
      - - 0.265
        - -11.44
      - - 0.849
        - -11.93
      - - 1.432
        - -10.85
      - - 1.849
        - -9.62
      - - 2.349
        - -6.67
      - - 2.765
        - 0.47
      - - 3.265
        - -1.2
      - - 3.849
        - 0.98
      - - 4.349
        - -0.7
      - - 4.849
        - 1.19
      - - 5.349
        - 0.28
      - - 5.849
        - 1.18
      - - 6.265
        - -1.12
      - - 7.849
        - -0.26
      - - 8.349
        - 0.44
      - - 8.849
        - 1.17
      - - 9.932
        - -1.99
      - - 10.349
        - 0.1
      - - 10.849
        - 0.97
      - - 11.266
        - -2.18
      - - -11.647
        - -1.64
      - - -11.064
        - 0.13
      - - -10.647
        - 1.3
      - - -10.147
        - 0.54
      - - -9.481
        - -2.08
      - - -9.064
        - 2.03
      - - -8.564
        - 1.28
      - - -8.064
        - -4.05
      - - -7.564
        - -0.14
      - - -7.147
        - -2.57
      - - -6.564
        - 1.65
      - - -6.064
        - 0.23
      - - -5.564
        - 0.46
      - - -4.647
        - 1.27
      - - -4.147
        - -1.48
      - - -3.064
        - 0.99
      - - -2.564
        - -0.92
      - - -2.064
        - -9.11
      - - -0.564
        - -14.97
      - - -0.064
        - -10.06
      - - 0.936
        - -12.95
      - - 1.519
        - -8.96
      - - 1.936
        - -11.93
      - - 2.436
        - -2.59
      - - 3.019
        - -1.16
      - - 3.436
        - -0.62
      - - 3.936
        - 1.05
    - label: 'TIC 60649942: TESS QLP sector 82, 30-minute bins'
      style: points
      points:
      - - -11.781
        - 1.45
      - - -11.281
        - -0.41
      - - -10.781
        - -0.93
      - - -10.281
        - -0.04
      - - -9.781
        - 0.76
      - - -9.281
        - 0.98
      - - -8.781
        - -1.09
      - - -8.281
        - -0.17
      - - -7.781
        - -0.5
      - - -7.281
        - 0.88
      - - -6.781
        - -0.82
      - - -6.281
        - 2.34
      - - -5.781
        - -0.72
      - - -5.281
        - 1.97
      - - -4.781
        - -0.47
      - - -4.281
        - -0.08
      - - -3.781
        - -0.58
      - - -3.281
        - -0.37
      - - -2.781
        - 0.55
      - - -2.281
        - -6.04
      - - -1.781
        - -11.35
      - - -1.281
        - -11.17
      - - -0.781
        - -10.07
      - - -0.281
        - -11.63
      - - 0.219
        - -11.39
      - - 0.719
        - -12.01
      - - 1.219
        - -11.52
      - - 1.719
        - -9.19
      - - 2.219
        - -6.54
      - - 2.719
        - -0.98
      - - 3.219
        - 0.26
      - - 3.719
        - 0.72
      - - 4.219
        - -0.4
      - - 4.719
        - -0.05
      - - 5.219
        - -0.59
      - - 5.719
        - 0.03
      - - 6.219
        - -0.29
      - - 6.719
        - 1.14
      - - 7.219
        - -1.39
      - - 7.719
        - 0.32
      - - 8.219
        - 0.4
      - - 8.719
        - 0.24
      - - 9.219
        - -0.47
      - - 9.719
        - -0.17
      - - 10.219
        - 0.55
      - - 10.719
        - 0.04
      - - 11.219
        - 0.03
      - - 11.719
        - -0.43
    - label: 'TIC 435235950: TESS QLP sector 56, 30-minute bins'
      style: points
      points:
      - - -11.524
        - 0.14
      - - -11.024
        - -0.29
      - - -10.524
        - -1.46
      - - -10.024
        - -0.18
      - - -9.524
        - 3.06
      - - -9.024
        - -4.58
      - - -8.524
        - 3.81
      - - -8.024
        - -3.02
      - - -7.524
        - -0.3
      - - -7.024
        - -0.36
      - - -6.524
        - 1.97
      - - -6.024
        - -6.15
      - - -5.524
        - -2.81
      - - -5.024
        - -1.15
      - - -4.524
        - -2.79
      - - -4.024
        - -1.09
      - - -3.524
        - -0.57
      - - -3.024
        - 0.07
      - - -2.524
        - -6.05
      - - -2.024
        - -15.03
      - - -1.524
        - -22.45
      - - -1.024
        - -26.12
      - - -0.524
        - -22.56
      - - -0.024
        - -23.01
      - - 0.476
        - -28.49
      - - 0.976
        - -23.54
      - - 1.476
        - -26.55
      - - 1.976
        - -13.94
      - - 2.476
        - -5.76
      - - 2.976
        - 4.45
      - - 3.476
        - -2.07
      - - 3.976
        - 3.58
      - - 4.476
        - 0.8
      - - 4.976
        - 3.35
      - - 5.476
        - 4.95
      - - 5.976
        - 1.46
      - - 6.476
        - 2.0
      - - 6.976
        - 1.73
      - - 7.476
        - 2.78
      - - 7.976
        - 1.3
      - - 8.476
        - 1.08
      - - 8.976
        - 1.79
      - - 9.476
        - 0.41
      - - 9.976
        - -0.62
      - - 10.476
        - -1.26
      - - 10.976
        - 0.18
      - - 11.476
        - -0.11
      - - 11.976
        - 1.02
    - label: 'TIC 435235950: TESS QLP sector 83, 30-minute bins'
      style: points
      points:
      - - -11.946
        - -4.94
      - - -11.446
        - 1.83
      - - -10.946
        - -0.88
      - - -10.446
        - -0.99
      - - -9.946
        - -0.43
      - - -9.446
        - -0.48
      - - -8.946
        - 0.82
      - - -8.446
        - 1.12
      - - -7.946
        - -2.1
      - - -7.446
        - 3.54
      - - -6.946
        - 1.64
      - - -6.446
        - -0.32
      - - -5.946
        - 0.7
      - - -5.446
        - 0.27
      - - -4.946
        - 0.71
      - - -4.446
        - -3.75
      - - -3.946
        - 2.42
      - - -3.446
        - 2.15
      - - -2.946
        - -1.85
      - - -2.446
        - -11.1
      - - -1.946
        - -18.03
      - - -1.446
        - -24.39
      - - -0.946
        - -24.26
      - - -0.446
        - -26.6
      - - 0.054
        - -25.32
      - - 0.554
        - -26.61
      - - 1.054
        - -26.91
      - - 1.554
        - -23.82
      - - 2.054
        - -15.94
      - - 2.554
        - -8.9
      - - 3.054
        - 0.09
      - - 3.554
        - -1.0
      - - 4.054
        - -0.61
      - - 4.554
        - 0.83
      - - 5.054
        - -1.97
      - - 5.554
        - 0.63
      - - 6.054
        - 0.45
      - - 6.554
        - 0.47
      - - 7.054
        - -1.09
      - - 7.554
        - 0.2
      - - 8.054
        - -0.97
      - - 8.554
        - 1.02
      - - 9.054
        - 1.91
      - - 9.554
        - -1.26
      - - 10.054
        - -4.17
      - - 10.554
        - -2.89
      - - 11.054
        - 1.64
      - - 11.554
        - 1.43
    - label: 'TIC 91638966: TESS QLP sector 3, 30-minute bins'
      style: points
      points:
      - - -10.699
        - 0.78
      - - -10.199
        - 1.06
      - - -9.699
        - -0.0
      - - -9.199
        - -1.06
      - - -8.699
        - -1.48
      - - -8.199
        - 0.55
      - - -7.699
        - 1.5
      - - -6.699
        - 0.17
      - - -6.199
        - 1.86
      - - -5.699
        - 1.2
      - - -5.199
        - 0.13
      - - -4.699
        - 0.04
      - - -4.199
        - 1.55
      - - -3.699
        - -0.52
      - - -3.199
        - -1.35
      - - -2.699
        - -0.7
      - - -2.199
        - 0.01
      - - -1.699
        - -2.44
      - - -1.198
        - -2.9
      - - -0.698
        - -3.12
      - - -0.198
        - -4.65
      - - 0.302
        - -3.44
      - - 0.802
        - -3.18
      - - 1.302
        - -2.49
      - - 1.802
        - -2.21
      - - 2.302
        - -0.87
      - - 2.802
        - 2.34
      - - 3.302
        - 1.51
      - - 3.802
        - 1.4
      - - 4.302
        - -0.95
      - - 4.802
        - -0.27
      - - 5.302
        - 0.29
      - - 5.802
        - 1.21
      - - 6.302
        - -0.89
      - - 6.802
        - -1.72
      - - 7.302
        - -1.35
      - - 7.802
        - 1.61
      - - 8.302
        - 1.45
      - - 8.802
        - 1.13
      - - 9.802
        - -1.02
      - - 10.302
        - 1.26
      - - 10.802
        - -0.1
      - - 11.302
        - -0.69
      - - 11.802
        - 0.83
    - label: 'TIC 91638966: TESS QLP sector 30, 30-minute bins'
      style: points
      points:
      - - -11.515
        - -0.6
      - - -11.015
        - 0.73
      - - -10.015
        - 0.51
      - - -9.515
        - -1.49
      - - -9.099
        - 0.03
      - - -8.515
        - -1.83
      - - -8.015
        - 0.25
      - - -7.515
        - -0.31
      - - -6.932
        - 0.08
      - - -6.515
        - 1.96
      - - -6.015
        - -2.09
      - - -5.515
        - -0.57
      - - -5.015
        - -0.89
      - - -4.432
        - -0.95
      - - -4.099
        - -1.93
      - - -3.515
        - 0.01
      - - -3.015
        - 1.66
      - - -2.515
        - 1.01
      - - -1.932
        - 0.62
      - - -1.515
        - -3.73
      - - -1.015
        - -2.94
      - - -0.015
        - -5.15
      - - 0.485
        - -2.62
      - - 0.901
        - -3.64
      - - 1.485
        - -4.63
      - - 1.985
        - 0.56
      - - 2.485
        - 1.45
      - - 2.985
        - 1.85
      - - 3.485
        - 2.87
      - - 3.985
        - 4.14
      - - 4.485
        - 1.44
      - - 4.901
        - 4.6
      - - 5.485
        - 4.18
      - - 5.985
        - -0.71
      - - 6.485
        - 0.34
      - - 6.985
        - 1.22
      - - 7.485
        - 1.96
      - - 7.901
        - 1.11
      - - 8.485
        - 1.8
      - - 8.985
        - 2.74
      - - 9.401
        - 4.66
      - - 9.985
        - 5.11
      - - 10.485
        - 5.27
      - - 11.068
        - 6.06
      - - 11.485
        - -2.22
      - - 11.985
        - 1.29
    - label: 'TIC 91638966: TESS QLP sector 104, 30-minute bins'
      style: points
      points:
      - - -11.687
        - 0.88
      - - -11.194
        - 1.86
      - - -10.701
        - -0.71
      - - -10.194
        - -0.07
      - - -9.694
        - -0.96
      - - -9.194
        - 0.83
      - - -8.694
        - 1.4
      - - -8.194
        - 1.35
      - - -7.694
        - 0.4
      - - -7.187
        - -0.5
      - - -6.694
        - -0.04
      - - -6.194
        - -0.73
      - - -5.694
        - 1.87
      - - -5.194
        - 1.11
      - - -4.663
        - 0.2
      - - -4.194
        - -0.19
      - - -3.694
        - 1.18
      - - -3.194
        - 1.5
      - - -2.694
        - 0.66
      - - -2.194
        - 0.03
      - - -1.694
        - -3.77
      - - -1.194
        - -3.24
      - - -0.694
        - -3.59
      - - -0.194
        - -3.08
      - - 0.306
        - -3.66
      - - 0.806
        - -4.36
      - - 1.292
        - -3.3
      - - 1.806
        - -3.66
      - - 2.306
        - 0.3
      - - 2.806
        - -0.58
      - - 3.306
        - 0.39
      - - 3.806
        - 1.03
      - - 4.306
        - 1.68
      - - 4.806
        - -0.32
      - - 5.306
        - -0.33
      - - 5.806
        - 1.72
      - - 6.306
        - 1.38
      - - 6.806
        - 1.29
      - - 7.306
        - 0.76
      - - 7.806
        - 0.88
      - - 8.306
        - -0.52
      - - 8.806
        - 0.83
      - - 9.337
        - -0.96
      - - 9.806
        - 0.46
      - - 10.299
        - -1.16
      - - 10.806
        - -0.5
      - - 11.306
        - -0.79
      - - 11.827
        - 0.52
reproduce:
  command: python3 findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-60649942/skfig.py 60649942 out_assets out_code tic-60649942 "[[55,2799.6257,5.6],[55,2819.9974,5.2],[82,3553.3358,5.6]]" 20.37054
  files:
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/catalog.csv
    label: 'The three candidates: position, transit times, period, depth, duration, radius, checks, confidence'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-60649942/transit_data.csv
    label: 'TIC 60649942: Light-curve points plotted on this page (QLP, TESS-SPOC, own TESScut photometry)'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-60649942/candidate.json
    label: 'TIC 60649942: Transit fits, ephemeris, period aliases, pixel tests, known-object checks, search counts, injection recovery and TOI recovery'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-60649942/search.py
    label: 'TIC 60649942: Search core: binning, 1-day median detrending, box search 1-14 h, event metrics, injection'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-60649942/search_qlp.py
    label: 'TIC 60649942: Streamed search over QLP light curves from the public AWS bucket'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-60649942/analyze.py
    label: 'TIC 60649942: Automatic cuts, common-mode clusters, mirrored-flux control, injection and TOI-recovery tables'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-60649942/toi_recall_qlp.py
    label: 'TIC 60649942: Blind recovery of known TOIs with the same pipeline'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-60649942/vet.py
    label: 'TIC 60649942: Second-source light curves, TESScut own photometry and difference image, Gaia cone'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-60649942/vet_run.py
    label: 'TIC 60649942: Per-event vetting driver'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-60649942/classify.py
    label: 'TIC 60649942: Trapezoid fit, minimum period, same search in the second sector'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-60649942/duo.py
    label: 'TIC 60649942: Two-transit analysis: depth comparison, allowed periods, secondary eclipse'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-60649942/known.py
    label: 'TIC 60649942: ExoFOP, TOI/CTOI, NASA Exoplanet Archive, Gaia DR3 and Skydex lookups'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-60649942/skfig.py
    label: 'TIC 60649942: Makes the figure and transit_data.csv'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-435235950/transit_data.csv
    label: 'TIC 435235950: Light-curve points plotted on this page (QLP, TESS-SPOC, own TESScut photometry)'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-435235950/candidate.json
    label: 'TIC 435235950: Transit fits, allowed periods, secondary-eclipse test, pixel tests, known-object checks, search counts, injection recovery and TOI recovery'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-435235950/search.py
    label: 'TIC 435235950: Search core: binning, 1-day median detrending, box search 1-14 h, event metrics, injection'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-435235950/search_qlp.py
    label: 'TIC 435235950: Streamed search over QLP light curves from the public AWS bucket'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-435235950/analyze.py
    label: 'TIC 435235950: Automatic cuts, common-mode clusters, mirrored-flux control, injection and TOI-recovery tables'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-435235950/toi_recall_qlp.py
    label: 'TIC 435235950: Blind recovery of known TOIs with the same pipeline'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-435235950/vet.py
    label: 'TIC 435235950: Second-source light curves, TESScut own photometry and difference image, Gaia cone'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-435235950/vet_run.py
    label: 'TIC 435235950: Per-event vetting driver'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-435235950/classify.py
    label: 'TIC 435235950: Trapezoid fit, minimum period, same search in the second sector'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-435235950/duo.py
    label: 'TIC 435235950: Two-transit analysis: depth comparison, allowed periods, secondary eclipse'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-435235950/known.py
    label: 'TIC 435235950: ExoFOP, TOI/CTOI, NASA Exoplanet Archive, Gaia DR3 and Skydex lookups'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-435235950/skfig.py
    label: 'TIC 435235950: Makes the figure and transit_data.csv'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-91638966/transit_data.csv
    label: 'TIC 91638966: Light-curve points plotted in the figure (QLP, TGLC, TESS-SPOC, own TESScut photometry)'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-91638966/candidate.json
    label: 'TIC 91638966: Ephemeris, fits per dip and source, alias test, secondary eclipse, pixel and local differential tests, known-object checks, search counts, injection and TOI recovery'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-91638966/skfig.py
    label: 'TIC 91638966: Makes the figure and transit_data.csv from public MAST data'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-91638966/stsearch.py
    label: 'TIC 91638966: Search core: biweight detrending, box search 2-14 h, event metrics, injection'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-91638966/run_sector.py
    label: 'TIC 91638966: Streamed search over all QLP light curves of a sector, with mirrored-flux control and injections'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-91638966/agg.py
    label: 'TIC 91638966: Common-mode time windows per camera/CCD and automatic cuts'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-91638966/calib.py
    label: 'TIC 91638966: Injection recovery and mirrored-flux control tables'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-91638966/recall.py
    label: 'TIC 91638966: Blind recovery of known TOIs'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-91638966/select_cands.py
    label: 'TIC 91638966: Single and double events per star, simultaneous events on neighbours'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-91638966/prefilter.py
    label: 'TIC 91638966: Pre-selection for vetting'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-91638966/fetch.py
    label: 'TIC 91638966: All QLP / TGLC / eleanor-lite / TESS-SPOC light curves of a star from MAST'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-91638966/vet.py
    label: 'TIC 91638966: Depth and SNR per source, further events in all sectors, plots'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-91638966/pixcheck.py
    label: 'TIC 91638966: TESScut difference image, centroid, momentum dumps, own photometry'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-91638966/vet_batch.py
    label: 'TIC 91638966: Batch vetting driver'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-91638966/summarize.py
    label: 'TIC 91638966: Vetting summary table'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-91638966/final_vet.py
    label: 'TIC 91638966: Final vetting: fits, secondary eclipse, odd/even, catalogues, asteroids'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-91638966/fitcand.py
    label: 'TIC 91638966: Trapezoid fit with block bootstrap, radius'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-91638966/xmatch.py
    label: 'TIC 91638966: TOI, CTOI, NASA Exoplanet Archive, PHT, TESS EB, VSX and Gaia DR3 lookups'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-91638966/skydex.py
    label: 'TIC 91638966: Skydex lookup over main and pull-request heads'
  - path: findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-91638966/asteroid.py
    label: 'TIC 91638966: Asteroid check with JPL sb_ident and Horizons (observer TESS)'
  repo: null
  data_inputs: TESS QLP, TGLC and TESS-SPOC FFI light curves from s3://stpubdata/mast/hlsp/ and the MAST HLSP download API (no login); TESScut cutouts from mast.stsci.edu/tesscut; TIC 8 from s3://stpubdata/tess/public/hats/tic
credit:
  observed_by: NASA TESS mission
  measured_by: Hendrik (@Ginandstocks) with Claude (Anthropic) as AI research assistant
  found_by: Hendrik (@Ginandstocks) with Claude (Anthropic)
data:
  survey: NASA TESS (FFI)
  release: QLP (Huang et al. 2020) sectors 3, 4, 30, 55, 56, 82, 83, 97, 104; TESS-SPOC FFI (Caldwell et al. 2020) sectors 30, 55, 56; TGLC (Han & Brandt 2023) sector 3
  usage_rules: Public MAST HLSP data; cite TESS, QLP, TGLC and TESS-SPOC.
known_check:
  date: '2026-12-11'
  sources:
  - 'TIC 60649942: ExoFOP target page (JSON): no TOI, no CTOI, no confirmed planet, no follow-up imaging, spectroscopy or time series, no files'
  - 'TIC 60649942: ExoFOP TOI list (8183 rows) and CTOI list (5139 rows), 60 arcsec: no match'
  - 'TIC 60649942: NASA Exoplanet Archive pscomppars, 60 arcsec: no match'
  - 'TIC 60649942: SIMBAD (simbad.cfa.harvard.edu TAP, query path verified on SS Cyg): no object within 60 arcsec'
  - 'TIC 60649942: Gaia DR3: RUWE 0.99, non_single_star 0, no nss_two_body_orbit, vari_classifier_result or vari_eclipsing_binary entry'
  - 'TIC 60649942: Planet Hunters TESS: published candidates are on the CTOI list (no match); the VizieR tables were not reachable'
  - 'TIC 60649942: Skydex (macrogrants/skydex) main at 5fcf38aa (2026-12-11 14:14 UTC) and all 372 pull-request heads: no match for the TIC, Gaia ID or coordinates'
  - 'TIC 60649942: NOT checked: AAVSO VSX (CDS VizieR blocked, AAVSO API behind Cloudflare, the CfA VizieR mirror returned nothing even for the SS Cyg control), MAST TCE lists, literature search, ground-based surveys (WASP, HATNet, KELT, ZTF light curves)'
  - 'TIC 435235950: ExoFOP target page (JSON): no TOI, no CTOI, no confirmed planet, no follow-up imaging, spectroscopy or time series, no files'
  - 'TIC 435235950: ExoFOP TOI list (8183 rows) and CTOI list (5139 rows), 60 arcsec: no match'
  - 'TIC 435235950: NASA Exoplanet Archive pscomppars, 60 arcsec: no match'
  - 'TIC 435235950: SIMBAD (simbad.cfa.harvard.edu TAP, query path verified on SS Cyg): only "UCAC4 523-151273", type * (no variable type), 0.56 arcsec'
  - 'TIC 435235950: Gaia DR3: RUWE 1.31, non_single_star 0, no nss_two_body_orbit; phot_variable_flag VARIABLE, vari_classifier_result SOLAR_LIKE; no vari_eclipsing_binary entry'
  - 'TIC 435235950: Planet Hunters TESS: published candidates are on the CTOI list (no match); the VizieR tables were not reachable'
  - 'TIC 435235950: Skydex (macrogrants/skydex) main at 5fcf38aa (2026-12-11 14:14 UTC) and all 372 pull-request heads: no match for the TIC, Gaia ID or coordinates'
  - 'TIC 435235950: NOT checked: AAVSO VSX (CDS VizieR blocked, AAVSO API behind Cloudflare, the CfA VizieR mirror returned nothing even for the SS Cyg control), MAST TCE lists, literature search, ground-based surveys (WASP, HATNet, KELT, ZTF light curves)'
  - 'TIC 91638966: ExoFOP target page (JSON): no TOI, no CTOI, no confirmed planet, no follow-up imaging, spectroscopy or time series, no files'
  - 'TIC 91638966: ExoFOP TOI list (8183 rows) and CTOI list (5139 rows), 42 arcsec: no match'
  - 'TIC 91638966: NASA Exoplanet Archive pscomppars, by TIC: no match'
  - 'TIC 91638966: Planet Hunters TESS: Eisner et al. 2021 table (arXiv 2011.13944) and PHT CTOIs: no match'
  - 'TIC 91638966: TESS EB catalogue (Prsa et al. 2022, VizieR J/ApJS/258/16 via CfA mirror): not listed'
  - 'TIC 91638966: SIMBAD (simbad.cfa.harvard.edu TAP, query path verified on SS Cyg): no object within 60 arcsec'
  - 'TIC 91638966: Gaia DR3: RUWE 0.90, non_single_star 0, no nss_two_body_orbit, nss_acceleration_astro, vari_classifier_result, vari_eclipsing_binary or vari_rotation_modulation entry'
  - 'TIC 91638966: AAVSO VSX via the CfA VizieR mirror: no entry within 60 arcsec (query during vetting); a repeat with an SS Cyg control at the end failed (mirror timeout), so this check is not fully verified'
  - 'TIC 91638966: JPL sb_ident + Horizons (observer TESS): no asteroid within the field at any of the three times'
  - 'TIC 91638966: Skydex (macrogrants/skydex) main at 5fcf38aa (2026-12-11 14:14 UTC) and all 372 pull-request heads: no match for the TIC, Gaia ID or coordinates'
  - 'TIC 91638966: NOT checked: MAST TCE lists, literature search, ground-based surveys (WASP, HATNet, KELT, ASAS-SN light curves)'
  result: None of the three is in a planet-candidate list checked; none has a SIMBAD variable type; Gaia shows no binarity signal (TIC 435235950 is an active, solar-like variable).
reported_to: not yet
---

## Evidence
- This entry combines three candidates from two blind single-event searches of TESS QLP light curves, so that they appear as one batch. Part B covered the northern ecliptic hemisphere: sectors 82-86 and the northern half of 91/92, stars seen in only 1-2 QLP sectors. Part A covered the south: sector 104. Both searches used dwarfs with Tmag 12 to 13.5, had the same vetting aims and were run independently. Per-candidate evidence follows; the table is findings/code/tess-qlp-single-duo-transit-candidates-hendrik/catalog.csv.
- Ranking: TIC 60649942 is the lead (three strong transits, one period, two photometry pipelines plus own photometry). TIC 435235950 is second (two strong, equal transits; period open). TIC 91638966 is explicitly a weaker side candidate: each dip is weak, and its period depends on the weakest dip in sector 3.

### Lead: TIC 60649942 (P = 20.37 d, three transits)

**Evidence**

- Found in a blind single-event search of 502,409 TESS QLP light curves from the newest northern sectors (82 to 86 and the northern half of 91 and 92). The search used stars seen in only one or two QLP sectors, with Tmag 12 to 13.5. The event in sector 82 passed all automatic cuts at box SNR 31. The same search run on the star's only other QLP sector (55) found two more events of the same depth 20.37 d apart.
- All three transits have the same depth within 0.8 sigma and the same duration within the errors. They have flat bottoms (T23/T14 0.63 to 0.74).
- The 733.7 d between the second sector-55 transit and the sector-82 transit is 36 x 20.3708 d. The three mid-times lie on one line within 2 minutes. Periods of P/2 to P/5 would put transits into data that show no dip.
- Independent photometry: TESS-SPOC PDCSAP shows the first transit at 43 sigma. Our own 3x3-pixel TESScut photometry, with its own background, shows all three. Difference images are centred on the star within 0.2 px (4 arcsec) in both sectors.
- No secondary eclipse above 3 sigma at phase 0.5. The nearest momentum dump is 23 h from the sector-82 transit. Common-mode check: the event time is not among the times where many stars dip at once.
- The only Gaia DR3 neighbour bright enough to cause an 11 ppt dip (if fully eclipsed) is 50 arcsec away (G 16.8, 4.3 mag fainter). It lies outside the difference-image peak.

**Measured**

- Position (TIC/Gaia DR3, J2000, epoch 2016.0): RA 329.530968, Dec +14.878586. Ecliptic latitude +25.5 deg.
- Transit mid-times BTJD (BJD - 2457000): 2799.6257 (S55), 2819.9974 (S55), 3553.3358 (S82).
- Depths from trapezoid fits to QLP SAP: 11.4 +- 0.4, 11.8 +- 0.6, 11.0 +- 0.3 ppt. Durations: 5.66, 5.21, 5.56 h.
- Ephemeris: T0 = BTJD 2799.6257, P = 20.37054 d (no formal error; residuals -1.6, +1.7, 0.0 min).
- Host from TIC 8.2: Tmag 12.08, Teff 5690 K, R 1.55 Rsun, log g 4.06, contamination ratio 0.008. Gaia DR3 parallax 1.93 mas (about 520 pc), RUWE 0.99.

**Inferred**

- Radius if the signal is on the star and undiluted: sqrt(depth) x R* = about 18 Rearth (1.6 Rjup). The error is about +-15 per cent from the stellar radius alone. That is large for a planet around a G subgiant but within the range of inflated warm Jupiters. A late-M dwarf or brown dwarf has the same radius.
- For a central transit at P = 20.37 d around this star (mass about 1.0 Msun from log g), the expected duration is about 7.7 h. The observed 5.6 h implies an impact parameter of about 0.7 for a circular orbit.

**Confidence**

- Judgment call: moderate. That the signal is real, periodic and on this star is likely: three transits, three photometry sources, difference images on target. Whether the companion is a planet is open. The size alone (1.6 Rjup) does not separate a giant planet from a small star.

**Left out**

- The search is sensitive only to deep events. Injected single transits of 4 to 10 ppt were recovered at 40 per cent in sectors 82 to 86, 10 to 20 ppt at 85 per cent. Smaller planets in this star sample were not searched effectively.
- The mirrored-flux control is not clean: flares, asteroid crossings and scattered light become dips when mirrored, and the control yields more events than the real data. The population of automatically selected events is therefore not significant. This candidate rests on the individual checks above, not on the search statistics.
- Known TOIs were recovered by the same pipeline at 81 per cent (expected single-transit SNR 10 to 20, n = 312) and 88 per cent (SNR > 20, n = 90).
- No high-resolution imaging, no spectra, no radial velocities. No limb-darkened fit and no Gaia DR4 epoch photometry were used.

**Open questions**

- Radial velocities: a 1.6 Rjup planet at 20 d gives tens to a few hundred m/s, a stellar companion km/s.
- Next transits: BTJD 2799.6257 + n x 20.37054. The timing error grows by roughly 0.1 d per year, because the period has no formal error yet.
- High-resolution imaging to rule out a bound or background eclipsing binary within 4 arcsec.

### Second: TIC 435235950 (duo-transit, 725.5 d apart)

**Evidence**

- Found in a blind single-event search of 502,409 TESS QLP light curves from the newest northern sectors (82 to 86 and the northern half of 91 and 92). The search used stars seen in only one or two QLP sectors, with Tmag 12 to 13.5. The sector-83 event passed all automatic cuts at box SNR 39. The same search on the star's only other QLP sector (56) found an event of the same depth (box SNR 29).
- Depths agree within 1.0 sigma (24.8 +- 0.9 and 26.0 +- 0.7 ppt). Durations are 5.6 and 6.2 h. Both transits are U-shaped (T23/T14 0.45 to 0.52), not V-shaped.
- Independent photometry: TESS-SPOC PDCSAP shows the sector-56 transit (ingress and bottom; the rest falls into a SPOC gap). Our own 3x3-pixel TESScut photometry shows both transits completely (26.7 and 24.6 ppt). Difference images are centred on the star within 0.3 px in both sectors.
- No secondary eclipse above 3.1 sigma at phase 0.5 of any allowed period that falls into the data. Momentum dumps are more than 40 h from both events. Common-mode check: neither event time is one where many stars dip at once.
- The only Gaia DR3 neighbour within 63 arcsec bright enough to make the dip if fully eclipsed is 44 arcsec away (G 16.6, 3.2 mag fainter). It is outside the difference-image peak.

**Measured**

- Position (TIC/Gaia DR3, J2000, epoch 2016.0): RA 351.891408, Dec +14.569037. Ecliptic latitude +16.6 deg.
- Mid-times BTJD (BJD - 2457000): 2850.5608 (S56), 3576.0582 (S83). Separation 725.497 d.
- Allowed periods (d): 725.5, 362.7, 241.8, 181.4, 145.1, 120.9, 103.6, 90.7, 80.6, 72.5, 66.0, 60.5, ... down to 25.9 (28 in total, list in candidate.json).
- Host from TIC 8.2: Tmag 12.65, Teff 4597 K, R 0.77 Rsun, log g 4.53, contamination ratio 0.011. Gaia DR3 parallax 4.45 mas, RUWE 1.31.
- QLP covers this star only in sectors 56 and 83.

**Inferred**

- Radius if on the star and undiluted: about 13.5 Rearth (1.2 Rjup), +-15 per cent from the stellar radius alone. That is typical for a giant planet, a brown dwarf or a very late M dwarf.
- Period preference (circular orbit, stellar density from TIC): a central transit would last 6.2 h at P of about 63 d. At the longest allowed periods (hundreds of days) the observed 6 h would need an impact parameter close to 1, which the U shape argues against. Periods of roughly 26 to 150 d are therefore more likely than the longest aliases. This is not a measurement.

**Confidence**

- Judgment call: moderate. Two transits of equal depth and duration, three photometry sources and on-target difference images make a real astrophysical signal on this star likely. The nature of the companion and the period are open.

**Left out**

- The search is sensitive only to deep events. Injected single transits of 4 to 10 ppt were recovered at 40 per cent in sectors 82 to 86, 10 to 20 ppt at 85 per cent.
- The mirrored-flux control is not clean (flares and asteroid crossings become dips) and yields more events than the real data. The population of automatically selected events is therefore not significant. This candidate rests on the individual checks above.
- Known TOIs were recovered by the same pipeline at 81 per cent (expected single-transit SNR 10 to 20, n = 312) and 88 per cent (SNR > 20, n = 90). The same pipeline also found the known duo-transit CTOI 150853645.01 (P = 730.5 d) without prior knowledge.
- Gaia flags the star as an active variable (SOLAR_LIKE). Spot modulation is visible in the light curves but does not mimic a 6 h, 2.5 per cent box.
- No high-resolution imaging, spectra or radial velocities.

**Open questions**

- Which of the 28 periods is real? Future TESS sectors on this field, or ground-based photometry at the predicted times of the shorter aliases, can decide.
- Radial velocities to separate a planet from a brown dwarf or star.
- High-resolution imaging to rule out a nearby eclipsing binary within 6 arcsec.

### Weaker side candidate: TIC 91638966 (P = 32.23 d, three shallow dips)

**Evidence**

- Found in a blind single-event search of 202,199 TESS QLP light curves of sector 104 (dwarfs with Tmag 12 to 13.5, southern ecliptic hemisphere). The sector-104 dip passed all automatic cuts at box SNR 10.7.
- Vetting searched all other QLP sectors of the star (3, 4, 30, 97) and the TGLC and TESS-SPOC light curves of the event sectors. It found two more dips of the same depth and duration: sector 3 (QLP and TGLC) and sector 30 (QLP and TESS-SPOC). Our own TESScut aperture photometry shows all three.
- The mid-times lie on one straight line within 2 minutes: 741.23 d = 23 x 32.2273 d and 2062.55 d = 64 x 32.2273 d. Periods P/2 to P/12 would put transits into QLP or TESS-SPOC data that show no dip (5 to 59 predicted transits each). A period found by the same fit at 13.48 d is excluded by flat data in sectors 3 and 30. No longer period fits all three times. The predicted transit in sector 97 (BTJD 3962.97) falls on a strong ramp at the start of a data segment and gives no information.
- Depths per dip (median over the sources): 4.2, 4.2 and 3.6 ppt. Odd and even transits (cycles 23 and 87 against cycle 0) agree within the errors.
- No secondary eclipse at phase 0.5: -0.02 +- 0.16 ppt from 7 measurements.
- Difference images are centred on the star in all three sectors (0.45, 0.21, 0.20 px; 1 px = 21 arcsec). The nearest Gaia DR3 source is 76 arcsec away. Momentum dumps are 3.0, 3.5 and 3.4 d from the dips. The background shows no change during the dips.
- Local control: the same 3x3-pixel photometry on 5 to 8 other stars in the same 41x41-pixel TESScut cutout shows no dip at any of the three times.

**Measured**

- Position (TIC/Gaia DR3, J2000, epoch 2016.0): RA 39.7296872, Dec -36.8232040. Ecliptic latitude -48.9 deg.
- Mid-times BTJD (BJD - 2457000): 1384.794 (S3), 2126.022 (S30), 4188.572 (S104).
- Ephemeris: T0 = BTJD 1384.7937 +- 0.0035, P = 32.22733 +- 0.00007 d (residuals +1.8, -0.6, +0.3 min).
- Depth 4.0 +- 1.0 ppt, duration 4.5 +- 1.0 h (median of trapezoid fits over all sources and dips; the spread between sources is part of the error).
- Host from TIC 8.2: Tmag 12.53, Teff 6045 K, R 1.48 +- 0.07 Rsun, M 1.12 Msun, log g 4.14, contamination ratio 0.0007. Gaia DR3 G 12.93, BP-RP 0.77, parallax 1.43 mas, RUWE 0.90, radial velocity 54 km/s.

**Inferred**

- Radius if the dips are on the star and undiluted: sqrt(depth) x R* = 10.2 +- 1.3 Rearth (0.9 Rjup).
- For a central transit at P = 32.2 d around this star the expected duration is about 8 h. The observed 4.5 h implies an impact parameter of about 0.8 for a circular orbit. With limb darkening at such an impact parameter the true radius ratio is somewhat larger than sqrt(depth).

**Confidence**

- Judgment call: moderate to low. For: three dips of the same depth and shape, years apart, on one period that excludes all shorter aliases; each dip in two or three photometry sources; difference images on target; no secondary eclipse; no catalogue entry. Against: every single dip is weak (box SNR 4 to 11), and the sector-3 dip, which sets the period, is the weakest (2.2 sigma in a simple 3x3-pixel aperture). Early sector 3 also shows more dips across many stars than usual (386 events against a median of 41 per 0.2-d bin at that time), although the neighbouring stars in the same cutout are flat.

**Left out**

- Without the sector-3 dip only two dips remain (sectors 30 and 104), and then many periods of 2062.55 d / n would be allowed.
- The search did not run on sectors 3, 4, 30 or 97 directly. The two earlier dips were found during vetting, which looks only at this star.
- Injected single transits were recovered at about 24 per cent at expected SNR 7.5 to 10 and about 70 per cent above SNR 15 (199,309 injections). Known TOI transits with expected SNR >= 10 were recovered at 73 per cent per transit and 95 per cent per TOI.
- The mirrored-flux control is dominated by asteroid crossings near the ecliptic and is not a clean false-alarm rate. This candidate rests on the individual checks above, not on the search statistics.
- No high-resolution imaging, no spectra, no radial velocities. No limb-darkened fit.

**Open questions**

- Next transits: BTJD 1384.7937 + n x 32.22733. The timing error is about 0.004 d plus 0.00007 d per cycle (about 16 min at the end of 2027), if the period is right.
- A transit observed from the ground (4 ppt, 4.5 h, Tmag 12.5) at a predicted time would test the period directly.
- Radial velocities: a 0.9 Rjup planet at 32 d gives tens of m/s; a stellar companion would give km/s.

## Measured
- See the per-candidate blocks above and catalog.csv. Times are BTJD = BJD - 2457000; depths come from QLP and are not corrected for dilution (TIC contamination ratios 0.008, 0.011 and 0.0007).

## Inferred
- Radii use sqrt(depth) x TIC radius, about +-15 per cent from the stellar radius alone. A giant planet, a brown dwarf and a late-M dwarf cannot be told apart by size.

## Confidence
- Judgment calls: TIC 60649942 moderate, TIC 435235950 moderate, TIC 91638966 moderate to low.

## Left out
- Both searches are sensitive only to deep single events at these magnitudes. Small planets were not searched effectively; this is not a null result for them.
- The mirrored-flux control is not a clean false-alarm rate in either search (flares, asteroid crossings and scattered light become dips). The candidates rest on individual vetting.
- Part B (north) also found the known duo-transit CTOI 150853645.01 and TOI 7342.01 without prior knowledge. It also found a possible second transit of the single-transit CTOI 188902169.01 in sector 83; that object is already listed and is not part of this entry.
- VSX could not be checked reliably: CDS VizieR is blocked, the AAVSO API sits behind Cloudflare, and the CfA mirror failed its SS Cyg control at the end.

## Open questions
- Radial velocities and high-resolution imaging for all three.
- TIC 435235950: which of the 28 periods is real. TIC 91638966: confirm the period with a ground-based transit at a predicted time.

## Reproduce
`python3 findings/code/tess-qlp-single-duo-transit-candidates-hendrik/tic-60649942/skfig.py ...` and the analogous scripts in tic-435235950/ and tic-91638966/ download the public light curves and TESScut cutouts and rebuild the figures and transit_data.csv (commands in the reproduce block). The search and vetting pipelines of both parts are in the subfolders; their numbers are in each candidate.json.

## Corrections
- 2026-12-12: merged from three single drafts (tic-60649942-warm-giant-candidate-hendrik, tic-435235950-duotransit-candidate-hendrik, tic-91638966-32d-candidate-hendrik) into one batch; not submitted.
