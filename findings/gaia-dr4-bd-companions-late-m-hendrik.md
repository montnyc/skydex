---
id: gaia-dr4-bd-companions-late-m-hendrik
name: 10 Gaia DR4 brown-dwarf companion candidates around late-M dwarfs within 100 pc
batch_count: 10
short_description: Astrometric orbits of 36–68 Jupiter-mass companions to nearby M5–M6 dwarfs that fall outside the DPAC candidate lists
subtitle: Gaia DR4 NSS orbits + own fit to DR4 epoch astrometry · P = 545–1453 d · 67–95 pc · no RVs
claim: 'Candidates: 10 brown-dwarf companions (36–68 M_Jup) in Gaia DR4 astrometric orbits around M5–M6 dwarfs at 67–95 pc. Not in the Gaia DR4 exoplanet or brown-dwarf candidate lists, nor in other catalogues
  or papers we checked. Our own fit to the DR4 epoch astrometry confirms every orbit. The substellar nature is an assessment, not an RV confirmation.'
claim_type: new discovery
status: candidate
kind: brown-dwarf-companion-candidates
moving: false
discoverer: Hendrik (@Ginandstocks)
discovered_date: '2026-12-11'
viewer: data-plot
images:
  cutout: findings/assets/gaia-dr4-bd-companions-late-m-hendrik/overview_mass_period.webp
  cutouts:
  - src: findings/assets/gaia-dr4-bd-companions-late-m-hendrik/overview_mass_period.webp
    label: 'Mass vs period: this entry (blue) against the other Gaia DR4 30–80 M_Jup companions within 100 pc that pass the same cuts'
  - src: findings/assets/gaia-dr4-bd-companions-late-m-hendrik/orbit_527774003768989056.webp
    label: Gaia DR4 527774003768989056 · P=1148 d · M2=36 M_Jup · folded epoch astrometry, photocentre orbit, periodogram
  - src: findings/assets/gaia-dr4-bd-companions-late-m-hendrik/orbit_1578872450941304448.webp
    label: 2MASS J12552126+5845535 · P=1065 d · M2=47 M_Jup · folded epoch astrometry, photocentre orbit, periodogram
  - src: findings/assets/gaia-dr4-bd-companions-late-m-hendrik/orbit_6598279405541092480.webp
    label: LEHPM 4522 · P=1025 d · M2=50 M_Jup · folded epoch astrometry, photocentre orbit, periodogram
  - src: findings/assets/gaia-dr4-bd-companions-late-m-hendrik/orbit_4708396694680795008.webp
    label: SIPS J0032-6430 · P=545 d · M2=56 M_Jup · folded epoch astrometry, photocentre orbit, periodogram
  - src: findings/assets/gaia-dr4-bd-companions-late-m-hendrik/orbit_4663689211887905792.webp
    label: Gaia DR4 4663689211887905792 · P=682 d · M2=61 M_Jup · folded epoch astrometry, photocentre orbit, periodogram
  - src: findings/assets/gaia-dr4-bd-companions-late-m-hendrik/orbit_6364396205526323200.webp
    label: Gaia DR4 6364396205526323200 · P=1453 d · M2=63 M_Jup · folded epoch astrometry, photocentre orbit, periodogram
  - src: findings/assets/gaia-dr4-bd-companions-late-m-hendrik/orbit_5064272702665218688.webp
    label: Gaia DR4 5064272702665218688 · P=1014 d · M2=64 M_Jup · folded epoch astrometry, photocentre orbit, periodogram
  - src: findings/assets/gaia-dr4-bd-companions-late-m-hendrik/orbit_841284969737323264.webp
    label: 2MASS J11394260+5423290 · P=1257 d · M2=68 M_Jup · folded epoch astrometry, photocentre orbit, periodogram
  - src: findings/assets/gaia-dr4-bd-companions-late-m-hendrik/orbit_5129707010456089728.webp
    label: Gaia DR4 5129707010456089728 · P=1190 d · M2=68 M_Jup · folded epoch astrometry, photocentre orbit, periodogram
  - src: findings/assets/gaia-dr4-bd-companions-late-m-hendrik/orbit_6563752403967129216.webp
    label: Gaia DR4 6563752403967129216 · P=829 d · M2=68 M_Jup · folded epoch astrometry, photocentre orbit, periodogram
  cutout_label: Own figures from Gaia DR4 data (not sky images)
coords:
  ra_deg: 193.838206
  dec_deg: 58.765361
identifiers:
- Gaia DR4 527774003768989056
- Gaia DR4 1578872450941304448
- 2MASS J12552126+5845535
- Gaia DR4 6598279405541092480
- LEHPM 4522
- Gaia DR4 4708396694680795008
- SIPS J0032-6430
- Gaia DR4 4663689211887905792
- Gaia DR4 6364396205526323200
- Gaia DR4 5064272702665218688
- Gaia DR4 841284969737323264
- 2MASS J11394260+5423290
- Gaia DR4 5129707010456089728
- Gaia DR4 6563752403967129216
summary_rows:
- label: lead
  value: 2MASS J12552126+5845535 · Gaia DR4 1578872450941304448
  dim: M5.6 dwarf, 93 pc · P = 1065 ± 10 d · e = 0.38 · M2 = 47.3 (+2.4/−2.5) M_Jup
- label: batch
  value: 10 companions, M2 = 36–68 M_Jup
  dim: P = 545–1453 d · d = 67–95 pc · all hosts M5–M6 dwarfs, M1 = 0.10–0.15 M_sun, G = 17.1–18.4
- label: orbit check
  value: own fit to DR4 epoch astrometry reproduces P, e, a0
  dim: ΔBIC(orbit − single star) = 1561–10296 · χ²_red = 0.80–1.46 · ≥1.3 cycles in the 66-month baseline
- label: why not in DPAC lists
  value: p_dark capped at ≈0.82 for late-M hosts
  dim: DPAC BDASOI selection in our sample has p_dark ≥ 0.91; DR4 nss_masses already excludes a luminous companion (m2_upper < 80 M_Jup at the highest allowed flux ratio)
- label: not done
  value: no RV confirmation
  dim: Gaia RVS too faint for these hosts (G = 15.5–18.4); no archival RVs found. Expected K1 ≈ 2–10 km/s
viewer_data:
  export_pill: 10 BD companion candidates · Gaia DR4 astrometric orbits · late-M hosts < 100 pc
  plot:
    mode: scatter
    x_label: Orbital period [d]
    y_label: Companion mass M2 [M_Jup] (Gaia DR4 nss_masses)
    x_log: true
    legend_pos: bottom-right
    series:
    - label: Already known or DPAC-listed, same cuts (81)
      color: '#94a3b8'
      style: points
      points:
      - - 993.1
        - 39.6
        - 3.89
      - - 129.3
        - 62.45
        - 6.27
      - - 145.3
        - 69.14
        - 3.01
      - - 579.5
        - 58.75
        - 2.28
      - - 671.6
        - 61.83
        - 7.02
      - - 498.5
        - 61.17
        - 1.43
      - - 156.0
        - 62.38
        - 4.73
      - - 248.7
        - 55.86
        - 1.66
      - - 335.5
        - 62.18
        - 2.66
      - - 1948.3
        - 69.53
        - 0.84
      - - 168.7
        - 36.46
        - 2.33
      - - 1338.3
        - 49.27
        - 0.72
      - - 1490.0
        - 32.3
        - 0.44
      - - 210.1
        - 71.87
        - 3.01
      - - 503.7
        - 47.59
        - 1.05
      - - 87.0
        - 68.18
        - 9.06
      - - 1464.7
        - 46.52
        - 3.85
      - - 30.4
        - 60.28
        - 9.65
      - - 427.3
        - 72.16
        - 7.87
      - - 1099.6
        - 74.06
        - 1.47
      - - 1455.3
        - 69.97
        - 6.5
      - - 1637.6
        - 67.14
        - 7.14
      - - 531.1
        - 65.17
        - 11.88
      - - 442.9
        - 71.65
        - 2.51
      - - 473.2
        - 65.24
        - 2.39
      - - 955.1
        - 69.83
        - 5.41
      - - 224.3
        - 69.9
        - 9.44
      - - 966.1
        - 57.6
        - 0.77
      - - 273.5
        - 69.0
        - 4.03
      - - 516.0
        - 71.18
        - 3.52
      - - 567.9
        - 49.62
        - 6.98
      - - 796.5
        - 70.54
        - 1.56
      - - 667.1
        - 74.23
        - 2.26
      - - 235.5
        - 65.83
        - 3.17
      - - 1192.8
        - 47.48
        - 0.65
      - - 808.5
        - 55.43
        - 0.84
      - - 499.2
        - 31.63
        - 4.41
      - - 552.7
        - 57.74
        - 4.27
      - - 485.9
        - 72.61
        - 2.33
      - - 483.7
        - 55.28
        - 12.04
      - - 233.6
        - 70.57
        - 2.45
      - - 1429.3
        - 34.39
        - 0.74
      - - 1275.3
        - 65.57
        - 6.92
      - - 573.8
        - 77.17
        - 1.24
      - - 409.1
        - 74.51
        - 2.39
      - - 485.2
        - 66.01
        - 4.15
      - - 305.0
        - 42.83
        - 4.74
      - - 1197.5
        - 65.27
        - 2.47
      - - 268.3
        - 62.66
        - 6.31
      - - 490.0
        - 76.73
        - 1.91
      - - 414.2
        - 42.94
        - 1.5
      - - 237.2
        - 55.42
        - 3.95
      - - 804.3
        - 31.06
        - 2.1
      - - 11.3
        - 64.58
        - 3.75
      - - 306.3
        - 61.83
        - 8.05
      - - 412.7
        - 71.49
        - 1.81
      - - 1706.1
        - 48.65
        - 0.75
      - - 263.9
        - 73.53
        - 1.42
      - - 444.8
        - 73.28
        - 1.21
      - - 1240.1
        - 61.42
        - 0.83
      - - 417.7
        - 75.55
        - 4.3
      - - 52.8
        - 68.47
        - 2.11
      - - 275.6
        - 57.0
        - 4.61
      - - 564.8
        - 69.01
        - 2.66
      - - 564.7
        - 50.16
        - 4.89
      - - 1920.5
        - 50.49
        - 0.78
      - - 79.4
        - 51.88
        - 3.26
      - - 69.2
        - 53.27
        - 3.83
      - - 424.3
        - 60.98
        - 6.95
      - - 556.4
        - 55.71
        - 2.22
      - - 292.0
        - 66.2
        - 8.31
      - - 690.9
        - 55.61
        - 5.22
      - - 1533.4
        - 32.32
        - 0.54
      - - 84.6
        - 57.65
        - 9.9
      - - 264.6
        - 68.73
        - 3.78
      - - 85.0
        - 47.43
        - 3.4
      - - 1127.7
        - 68.01
        - 1.0
      - - 99.9
        - 74.61
        - 4.29
      - - 329.9
        - 57.11
        - 4.95
      - - 768.5
        - 43.45
        - 3.98
      - - 431.2
        - 48.8
        - 6.9
    - label: Other candidates, not claimed here (161)
      color: '#f4a261'
      style: points
      points:
      - - 1322.2
        - 70.62
        - 1.45
      - - 629.1
        - 74.81
        - 1.41
      - - 52.0
        - 73.32
        - 2.97
      - - 777.4
        - 63.69
        - 7.82
      - - 1730.5
        - 72.63
        - 2.39
      - - 1813.7
        - 73.49
        - 4.08
      - - 1442.3
        - 61.1
        - 1.54
      - - 1139.4
        - 45.69
        - 2.37
      - - 195.1
        - 65.7
        - 8.15
      - - 651.6
        - 44.84
        - 1.43
      - - 1112.2
        - 41.95
        - 2.88
      - - 992.1
        - 70.96
        - 6.2
      - - 1997.8
        - 62.03
        - 3.13
      - - 1579.6
        - 44.33
        - 1.27
      - - 154.7
        - 69.44
        - 5.96
      - - 1402.5
        - 70.26
        - 2.27
      - - 633.9
        - 73.17
        - 2.71
      - - 1391.1
        - 73.39
        - 1.82
      - - 926.5
        - 42.94
        - 2.29
      - - 1102.4
        - 67.5
        - 2.65
      - - 961.3
        - 43.42
        - 10.28
      - - 1246.0
        - 62.48
        - 7.41
      - - 1377.9
        - 62.71
        - 2.9
      - - 1910.1
        - 69.57
        - 4.33
      - - 1439.9
        - 73.5
        - 2.32
      - - 651.9
        - 75.24
        - 1.52
      - - 1869.5
        - 41.08
        - 1.29
      - - 86.1
        - 70.55
        - 5.5
      - - 859.1
        - 68.21
        - 2.71
      - - 1359.5
        - 75.63
        - 1.16
      - - 1864.4
        - 70.02
        - 6.83
      - - 81.7
        - 67.41
        - 9.26
      - - 1058.3
        - 73.72
        - 1.56
      - - 1639.7
        - 68.69
        - 1.38
      - - 1822.5
        - 59.96
        - 4.08
      - - 920.4
        - 41.16
        - 0.8
      - - 66.0
        - 69.85
        - 4.48
      - - 940.6
        - 73.28
        - 2.68
      - - 885.5
        - 69.66
        - 2.05
      - - 206.4
        - 59.72
        - 4.79
      - - 66.7
        - 62.2
        - 3.96
      - - 1381.8
        - 62.75
        - 3.2
      - - 1987.1
        - 56.9
        - 3.21
      - - 323.9
        - 73.98
        - 3.35
      - - 1203.8
        - 77.41
        - 1.71
      - - 203.6
        - 61.35
        - 2.19
      - - 1013.6
        - 51.49
        - 3.46
      - - 1831.6
        - 57.08
        - 1.69
      - - 1597.8
        - 70.14
        - 2.0
      - - 300.6
        - 61.45
        - 4.32
      - - 558.2
        - 72.06
        - 2.8
      - - 1011.1
        - 74.23
        - 1.49
      - - 345.0
        - 40.38
        - 6.37
      - - 875.7
        - 56.24
        - 1.79
      - - 1391.8
        - 62.92
        - 1.25
      - - 10.2
        - 51.91
        - 5.41
      - - 1768.3
        - 71.1
        - 1.93
      - - 194.8
        - 58.95
        - 9.11
      - - 237.2
        - 65.92
        - 7.65
      - - 660.6
        - 75.88
        - 2.2
      - - 1054.3
        - 67.36
        - 1.9
      - - 280.3
        - 66.69
        - 4.24
      - - 977.9
        - 46.97
        - 0.99
      - - 1814.2
        - 73.42
        - 4.58
      - - 1264.2
        - 72.06
        - 6.21
      - - 1620.4
        - 70.59
        - 2.09
      - - 653.4
        - 53.19
        - 4.11
      - - 1370.6
        - 60.81
        - 2.27
      - - 525.8
        - 44.21
        - 2.43
      - - 1043.6
        - 69.51
        - 2.67
      - - 101.1
        - 72.78
        - 2.84
      - - 975.5
        - 74.96
        - 4.1
      - - 1208.3
        - 66.98
        - 1.52
      - - 1565.6
        - 69.78
        - 2.71
      - - 1148.0
        - 72.59
        - 3.35
      - - 144.2
        - 64.5
        - 2.5
      - - 1622.5
        - 62.56
        - 4.08
      - - 71.3
        - 67.57
        - 7.56
      - - 470.5
        - 69.72
        - 5.3
      - - 309.2
        - 70.74
        - 5.54
      - - 1369.4
        - 57.93
        - 1.91
      - - 827.7
        - 63.86
        - 1.48
      - - 86.6
        - 62.4
        - 5.79
      - - 1313.7
        - 75.77
        - 1.94
      - - 80.1
        - 71.3
        - 5.66
      - - 526.0
        - 73.93
        - 5.03
      - - 1086.7
        - 76.82
        - 2.39
      - - 1212.8
        - 70.62
        - 1.77
      - - 1055.2
        - 68.9
        - 2.31
      - - 864.3
        - 63.44
        - 3.08
      - - 426.7
        - 72.51
        - 3.95
      - - 835.8
        - 59.2
        - 2.16
      - - 802.3
        - 59.34
        - 3.24
      - - 1664.3
        - 71.18
        - 1.15
      - - 1149.8
        - 74.66
        - 2.18
      - - 1294.6
        - 76.1
        - 1.76
      - - 1702.1
        - 68.2
        - 4.7
      - - 1048.6
        - 69.41
        - 8.09
      - - 870.0
        - 75.0
        - 1.88
      - - 784.0
        - 52.33
        - 13.84
      - - 1672.3
        - 67.41
        - 1.61
      - - 637.5
        - 45.73
        - 2.53
      - - 419.6
        - 57.32
        - 6.43
      - - 501.2
        - 65.51
        - 3.28
      - - 828.2
        - 63.59
        - 6.27
      - - 671.3
        - 74.08
        - 2.79
      - - 40.6
        - 64.78
        - 4.62
      - - 34.8
        - 62.17
        - 6.52
      - - 12.5
        - 62.17
        - 3.07
      - - 651.8
        - 62.7
        - 2.23
      - - 825.9
        - 61.73
        - 2.46
      - - 865.4
        - 75.7
        - 1.6
      - - 20.2
        - 47.21
        - 5.85
      - - 1066.5
        - 62.24
        - 1.73
      - - 1561.7
        - 58.66
        - 1.32
      - - 1193.2
        - 60.56
        - 4.33
      - - 1664.1
        - 42.51
        - 1.61
      - - 67.1
        - 67.13
        - 4.42
      - - 1887.7
        - 76.55
        - 1.78
      - - 879.8
        - 71.49
        - 2.1
      - - 271.2
        - 60.25
        - 5.53
      - - 1160.6
        - 60.67
        - 5.11
      - - 569.9
        - 60.51
        - 2.02
      - - 1107.9
        - 49.88
        - 1.49
      - - 642.4
        - 48.81
        - 4.25
      - - 967.1
        - 52.43
        - 1.09
      - - 1113.4
        - 73.96
        - 3.57
      - - 191.5
        - 71.5
        - 3.62
      - - 1086.7
        - 33.03
        - 2.87
      - - 1603.9
        - 63.74
        - 2.18
      - - 1222.7
        - 75.02
        - 1.7
      - - 292.0
        - 62.49
        - 11.03
      - - 10.9
        - 48.26
        - 12.24
      - - 521.8
        - 65.57
        - 14.16
      - - 112.3
        - 65.04
        - 11.35
      - - 2551.9
        - 35.93
        - 1.71
      - - 2079.1
        - 68.4
        - 2.89
      - - 2529.0
        - 74.51
        - 2.09
      - - 2503.5
        - 59.75
        - 4.25
      - - 2030.2
        - 62.44
        - 3.33
      - - 2168.5
        - 41.22
        - 1.18
      - - 411.4
        - 57.19
        - 7.95
      - - 28.6
        - 50.35
        - 7.78
      - - 14.1
        - 47.89
        - 7.42
      - - 1775.6
        - 67.63
        - 6.6
      - - 2447.7
        - 70.24
        - 1.57
      - - 2157.2
        - 70.33
        - 2.87
      - - 2025.8
        - 39.64
        - 0.89
      - - 2004.4
        - 71.43
        - 4.15
      - - 2917.1
        - 58.8
        - 2.68
      - - 299.1
        - 60.13
        - 15.87
      - - 2216.2
        - 66.29
        - 5.89
      - - 2330.8
        - 55.93
        - 1.23
      - - 2229.7
        - 71.73
        - 2.14
      - - 2373.2
        - 69.08
        - 3.91
      - - 323.9
        - 67.67
        - 11.55
      - - 2586.5
        - 64.2
        - 2.73
      - - 29.2
        - 35.4
        - 6.04
      - - 2378.4
        - 76.26
        - 2.15
      - - 2003.8
        - 60.05
        - 1.18
      - - 2192.7
        - 56.54
        - 3.97
    - label: This entry (10)
      color: '#257de0'
      style: points
      points:
      - - 681.5
        - 60.88
        - 1.96
      - - 1147.7
        - 36.18
        - 1.18
      - - 1064.8
        - 47.28
        - 2.49
      - - 544.8
        - 56.06
        - 2.82
      - - 828.6
        - 68.0
        - 2.77
      - - 1025.0
        - 49.84
        - 1.45
      - - 1257.2
        - 67.67
        - 3.19
      - - 1452.6
        - 63.42
        - 2.37
      - - 1013.9
        - 64.03
        - 2.56
      - - 1189.8
        - 67.92
        - 2.1
reproduce:
  command: null
  files:
  - path: findings/code/gaia-dr4-bd-companions-late-m-hendrik/catalog.csv
    label: 'All 10 systems: Gaia IDs, position, parallax, DR4 orbit (P, e, a0, i, significance, GoF), M1, M2 from DR4 nss_masses and from our epoch-astrometry fit, ΔBIC, p_dark, DR3 RUWE'
  repo: null
  data_inputs: 'Gaia DR4 via the ESA Gaia archive TAP (gea.esac.esa.int, no login): gaiadr4.nss_two_body_orbit, nss_masses, gaia_source, dr3_neighbourhood, gaia_exoplanet_candidates, nss_orbital_alternative_validation_criteria_k1_a0,
    gbms; epoch astrometry via the archive DataLink service (RETRIEVAL_TYPE=EPOCH_ASTROMETRY).'
credit:
  observed_by: ESA Gaia (Data Release 4, Gaia Collaboration / DPAC)
  measured_by: Hendrik (@Ginandstocks) with Claude (Anthropic) as AI research assistant
  found_by: Hendrik (@Ginandstocks) with Claude (Anthropic)
data:
  survey: ESA Gaia
  release: Gaia DR4 (2026-12), archive state as of 2026-12-11
  usage_rules: Public ESA Gaia data; cite the Gaia Collaboration and DR4 papers.
known_check:
  date: '2026-12-11'
  sources:
  - Gaia DR4 gaia_exoplanet_candidates (9,595 entries, DPAC, arXiv:2612.15775) and the 2,092 Gaia-BDASOI in nss_orbital_alternative_validation_criteria_k1_a0 (arXiv:2612.06171); all other gaiadr4 tables
    with source_id scanned
  - 'Gaia DR3 NSS: nss_two_body_orbit, nss_acceleration_astro, nss_non_linear_spectro (via dr3_neighbourhood)'
  - NASA Exoplanet Archive (pscomppars) and exoplanet.eu, 20″
  - 'SIMBAD (Harvard mirror): object types, all identifiers, full bibliography per star; SB9 via its SIMBAD reference'
  - WDS (wdsweb_summ2 and VizieR B/wds/wds), 30″
  - 'VizieR (idia.ac.za mirror): HGCA (Brandt 2021), Kervella+2019 and +2022 (table A3: N = 0 companions for all 10), Feng+2022, Unger+2023'
  - UltracoolSheet v2.0 (Best et al., Zenodo 15802304), 60″
  - 'arXiv full text (HTML or LaTeX source) of 348 astro-ph.SR/EP/GA/IM papers submitted 2026-11-25 to 2026-12-11, including all DPAC DR4 papers: IDs, names and coordinates'
  - 'Skydex (macrogrants/skydex) main and all 350 pull-request heads at commit bec3662 (2026-12-11 12:18 UTC): IDs, names and a coordinate scan; scripts/check_finding.py --offline: CLEAR (0 matches across 305 findings)'
  - 'NOT checked: NASA ADS (API needs a token); CDS main servers (simbad/vizier.cds.unistra.fr) were blocked from our environment, mirrors were used instead; vizier.cfa.harvard.edu had a database outage;
    SB9 server (sb9.astro.ulb.ac.be) timed out'
  result: 'No companion, orbit, acceleration or binarity claim found for any of the 10 stars. SIMBAD lists them only in survey catalogues (Gaia Catalogue of Nearby Stars, SDSS M-dwarf catalogues, LEHPM,
    SIPS, a Gaia XP accretion study). None is in any DPAC candidate list. Weak hints that are not companion claims: elevated Gaia DR3 RUWE (1.48–3.95) for 9 of the 10; SIMBAD type Em* (H-alpha from XP spectra)
    for 3.'
reported_to: not yet
---

## Evidence
These are candidates selected from public Gaia DR4 tables and checked against the Gaia DR4 epoch astrometry. None has been confirmed by radial velocities or by an independent team.

**Selection.**
- Start: Gaia DR4 `nss_masses` joined with `nss_two_body_orbit`, parallax > 10 mas (d < 100 pc).
- Mass cut: **m2_upper < 80 M_Jup**. In DR4 this is the companion mass at the highest flux ratio that is still consistent with the isochrones. It therefore already excludes a luminous companion (a photocentre "twin" binary) under the DR4 model.
- Orbit quality: significance > 10, GoF < 3, no S (signal-to-noise) or M (mass) warning flag, P < 2000 d (the DR4 baseline is 66 months), and no period near 63 d (scan precession), 122, 183, 365 or 731 d.
- Removed: everything in the DPAC exoplanet list (`gaia_exoplanet_candidates`) or among the Gaia-BDASOI, everything with a Gaia DR3 NSS orbit or a catalogued planet or brown dwarf, and every star with a companion paper in SIMBAD.
- Of the 68 remaining systems without any prior record, we graded 11 as "high"; the 10 strongest are listed here.

**Independent orbit check.**
- For each star we downloaded the DR4 epoch astrometry (per-CCD along-scan positions) through the archive DataLink service and averaged it per field-of-view transit.
- We then fitted a single-star model (position, proper motion, parallax, colour term) and the same model plus a Keplerian orbit, with Thiele–Innes elements linear and P, e, T_p nonlinear.
- For all 10 the fit reproduces the catalogue period, eccentricity and photocentre semi-major axis within the errors. The orbit is preferred over a single star by ΔBIC = 1,561–10,296, with reduced χ² = 0.80–1.46.
- The circular-orbit periodogram peaks at the catalogue period, with no competing alias at 63, 183 or 365 d.
- The same code reproduces five published DPAC Gaia-BDASOI. For example, Gaia-BDASOI-00747 gives P = 129.37 d against 129.35 d, and a0 = 0.475 mas against 0.472 mas.
- Each figure shows the folded data with the model, our orbit next to the DR4 catalogue orbit, and the periodogram.

**Why DPAC did not list them.**
- DPAC separates dark from luminous companions with a mixture model of the magnitude offset from the main sequence (`p_dark`, Gaia DR4 documentation; arXiv:2612.06171).
- For M5–M6 hosts this model is data-poor, and `p_dark` is capped at about 0.82. All 35 Gaia-BDASOI that pass our cuts have p_dark ≥ 0.91, and none of the 10 systems here does.
- The 10 systems also stay above 30 M_Jup, the mass limit of the DPAC exoplanet list.

## Measured
| Gaia DR4 source_id | Name | RA, Dec (deg, J2017.5) | d (pc) | G | M1 (M☉) | P (d) | e | a0 (mas) | M2 DR4 (M_Jup) | M2 own fit (M_Jup) | DR4 significance |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 527774003768989056 | – | 7.76838, +66.01626 | 72.8 | 17.4 | 0.116 | 1148 ± 6 | 0.43 | 3.62 ± 0.08 | 36.2 (+1.2/−1.2) | 36.2 (+1.3/−1.3) | 44 |
| 1578872450941304448 | 2MASS J12552126+5845535 | 193.83821, +58.76536 | 93.3 | 18.1 | 0.104 | 1065 ± 10 | 0.38 | 3.53 ± 0.11 | 47.3 (+2.4/−2.5) | 47.7 (+2.1/−2.1) | 31 |
| 6598279405541092480 | LEHPM 4522 | 334.44876, -36.46816 | 67.1 | 17.3 | 0.131 | 1025 ± 8 | 0.13 | 4.46 ± 0.08 | 49.8 (+1.5/−1.4) | 48.7 (+1.5/−1.5) | 55 |
| 4708396694680795008 | SIPS J0032-6430 | 8.02350, -64.51263 | 71.7 | 17.8 | 0.112 | 545 ± 2 | 0.31 | 3.25 ± 0.10 | 56.1 (+2.8/−2.6) | 57.9 (+2.4/−2.5) | 33 |
| 4663689211887905792 | – | 77.94451, -65.24555 | 78.8 | 17.3 | 0.137 | 682 ± 4 | 0.20 | 3.34 ± 0.07 | 60.9 (+1.9/−2.0) | 61.1 (+2.0/−2.0) | 46 |
| 6364396205526323200 | – | 290.10673, -78.20927 | 94.6 | 18.4 | 0.123 | 1453 ± 18 | 0.25 | 4.99 ± 0.11 | 63.4 (+2.4/−2.4) | 64.8 (+2.3/−2.3) | 44 |
| 5064272702665218688 | – | 39.51538, -30.43389 | 67.2 | 17.3 | 0.141 | 1014 ± 3 | 0.24 | 5.24 ± 0.07 | 64.0 (+2.4/−2.6) | 64.3 (+2.5/−2.5) | 75 |
| 841284969737323264 | 2MASS J11394260+5423290 | 174.92715, +54.39119 | 88.5 | 17.9 | 0.141 | 1257 ± 9 | 0.35 | 4.80 ± 0.10 | 67.7 (+3.2/−3.2) | 67.7 (+2.8/−2.8) | 48 |
| 5129707010456089728 | – | 36.50003, -21.28712 | 95.2 | 17.3 | 0.147 | 1190 ± 6 | 0.40 | 4.24 ± 0.08 | 67.9 (+2.1/−2.0) | 68.6 (+1.9/−1.9) | 52 |
| 6563752403967129216 | – | 324.08557, -46.85138 | 74.7 | 17.1 | 0.124 | 829 ± 3 | 0.50 | 4.58 ± 0.13 | 68.0 (+2.7/−2.8) | 67.9 (+2.2/−2.2) | 35 |

M2 from DR4 is `nss_masses` with its 16th/84th percentiles. M2 from our own fit uses our photocentre a0 from the epoch astrometry together with the DR4 parallax and M1, assuming a dark companion. Coordinates are at the DR4 reference epoch J2017.5.

## Inferred
- The **orbits are real** with high confidence. The signal is large compared with the errors, it is reproduced independently from the epoch data, and it covers at least 1.3 orbits within the baseline without a scan-period alias.
- The **brown-dwarf nature is our assessment, not a confirmation.** A 36–68 M_Jup old brown dwarf contributes well under 1 % of the G-band flux of an M5–M6 dwarf, so the photocentre traces the primary. The main alternatives are:
  1. A nearly equal-luminosity M-dwarf pair, which shrinks the photocentre orbit. The DR4 isochrone test rejects this, but it depends on the primary sitting on the main sequence, and young or metal-poor hosts would weaken it.
  2. A very-low-mass star just above the hydrogen-burning limit for the heavier systems (M2 ≈ 64–68 M_Jup).
  3. An error in the isochrone mass M1, which propagates directly into M2.
- Three hosts (Gaia DR4 4663689211887905792, 5064272702665218688 and 6563752403967129216) are classified Em* in SIMBAD (H-alpha emission from XP spectra). They may be young or active, which makes M1 and M2 less certain.

## Confidence
These are judgement calls, not computed probabilities.
- **Orbit: high** for all 10.
- **Substellar companion: medium-high** for the three systems below 50 M_Jup (Gaia DR4 527774003768989056, 2MASS J12552126+5845535, LEHPM 4522) and **medium** for the seven at 56–68 M_Jup.

## Left out
- Gaia DR4 2567243789819749888: also graded "high" in our pipeline, but the DPAC validation table shows that a scan-angle harmonic model fits as well as the Keplerian (ΔBIC_hp = −0.4, H3 amplitude at 2.9σ). Not claimed.
- 77 further systems without prior record but with lower confidence: mass upper limit near 80 M_Jup, fewer than 1.3 orbits, medium significance or low p_dark. We also found 83 systems where a companion was hinted before (DR3 acceleration solution, proper-motion anomaly, WDS); for those, the DR4 orbit is new but the companion is not. Neither group is claimed here.
- Nothing new below 30 M_Jup: every planetary-mass solution passing the same cuts is already in the DPAC exoplanet list.

## Open questions
- Near-infrared radial velocities (CARMENES, IRD, SPIRou). For a dark companion we expect K1 ≈ 2–10 km/s; a twin binary would show double lines or a much larger amplitude.
- High-resolution imaging to exclude a bright, resolved third star.
- Ages from activity, lithium or kinematics for the three Em* hosts.

## Reproduce
- `catalog.csv` lists every number in the table above, plus ΔBIC, χ²_red, p_dark and the DR3 RUWE.
- The scripts are in the authors' working repository under `roman-scan/time/results/gaia4_astrom/tools`. Selection: `q_select.py`, `s2_pair.py`. Known-object checks: `x_*.py`, `s3_known.py`, `n_arxiv_*.py`. Epoch astrometry: `dl_epoch.py`, `epochfit.py`, `s4_epoch.py`. They read the public Gaia archive through TAP and DataLink.

## Corrections
- 2026-12-11: first draft (not yet submitted).
