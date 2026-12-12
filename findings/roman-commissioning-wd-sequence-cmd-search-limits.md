---
id: roman-commissioning-wd-sequence-cmd-search-limits
name: 'Roman commissioning images: white-dwarf sequence candidates from colour-magnitude diagrams in programs 1062 and 1084, and its limits'
short_description: 'Frozen CMD box recovers Gaia white dwarfs but no tier is pure enough for new candidates; limits stated'
claim: 'A frozen colour-magnitude (CMD) box was applied to clean point-source samples from the uniform multi-filter master catalogues of Roman commissioning programs 1062 (EDFS/HLTDS demo field, F062-F158 colour) and 1084 (PFAC, F106-F158 colour), selecting by CMD locus position only (not by variability and not by proper-motion lists, which were used read-only as a comparison sample). The box was calibrated on the in-field bright stellar locus and on a strict Gaia DR3 white-dwarf subset (parallax >3 mas, parallax S/N >5, G<21, BP-RP<1.0, M_G>9.5, propagated to the Roman epoch and matched within 2 arcsec): matched strict Gaia white dwarfs have F062-F158 in [-1.16,-0.10] in 1062 and F106-F158 in [-0.61,+0.10] in 1084, roughly 0.5 to 2 mag blueward of the bright main-sequence locus. The frozen primary box (1062: F062-F158 in [-2.0,+0.30] with F106-F158 <=+0.10; 1084: F106-F158 in [-1.5,+0.10] with F087-F158 <=+0.30 where available) recovers the strict Gaia subset (1062: 4 of 4 in the clean sample; 1084: 8 of 12). It does not, however, isolate a new white-dwarf population in any magnitude tier. In tier A (F158 18 to 23) the real box counts (1062: 678 of 5,888 clean sources; 1084: 4,033 of 20,104) do not exceed the mean of the colour-shifted (+0.7/-0.7 mag) controls by the frozen rule (real/mean-control 1.13 in 1062 and 0.53 in 1084; required >=1.5 with >=3 sigma excess), and tier B (F158 23 to 25) likewise fails (ratios 1.16 and 0.69). Tier C (25 to 26.5) was counted only. Gaia-supported passers in tier A are exactly the known strict Gaia white dwarfs (4 unique sources in 1062, 8 in 1084; 10 of 12 with SIMBAD white-dwarf classifications), i.e. 0.6 and 0.2 per cent of tier-A box passers; the remaining tier-A passers are predominantly blue galaxies, emission-line galaxies already catalogued in these fields, and other blue point sources. Pixel checks confirm that the Gaia-supported sources and the brightest tier-A demo sources are isolated point sources (aperture growth ratio 1.13 to 1.15 in F158, as for stars in the same exposures; one Gaia-supported duplicate/blend entry at growth 1.54 fails), and latent-predecessor fractions are negligible (<=1.3e-4). No new white-dwarf sequence candidate is claimed: a CMD box alone, in these deep fields, is not pure enough at any searched magnitude, and the defensible magnitude limit is therefore tier A for Gaia-cross-checked recovery only, with no catalogue-only candidates.'
claim_type: null-result
status: candidate
kind: wd-sequence-cmd-search-limits
moving: false
discoverer: '@pmcao, Anna Cao, Alex Cao'
discovered_date: '2026-12-12'
viewer: data-plot
images:
  cutout: null
  cutout_label: null
  cutouts:
  - src: findings/assets/roman-commissioning-wd-sequence-cmd-search-limits/cmd_1062.png
    label: 'Program 1062 CMD (clean point-source subsample): density in F062-F158 versus F158. Red outline is the frozen box in tier A (F158 18 to 23); dashed outlines are the +0.7 and -0.7 mag colour-shifted controls. Red stars are the strict Gaia white-dwarf control subset matched to the parent. The box sits on the blue tail of a much larger blue/galaxy population that rises redward, which is why the red-shifted control exceeds the real count.'
  - src: findings/assets/roman-commissioning-wd-sequence-cmd-search-limits/cmd_1084.png
    label: 'Program 1084 CMD (clean point-source subsample): density in F106-F158 versus F158, frozen tier-A box (red) and shifted controls (dashed), strict Gaia white dwarfs as red stars. With no F062 in this program the colour baseline is shorter and the contrast is weaker still: the +0.7 control contains about four times the real tier-A count.'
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
- Roman WFI program 1062
- Roman WFI program 1084
summary_rows:
- label: Parent and clean samples searched
  value: '1062: 1,338,573 parent rows, 68,297 clean; 1084: 3,285,788 parent rows, 59,454 clean'
  dim: 'Uniform highz multi-filter masters (read-only), point-source cuts ext<0.20 and S/N>=10 in both CMD filters; no image-flag cut (measured flag fraction 0.0 in this parent)'
- label: Tier A (F158 18-23) real vs shifted controls
  value: '1062: 678 real, 1,151 at +0.7, 51 at -0.7; 1084: 4,033 real, 15,128 at +0.7, 46 at -0.7'
  dim: 'Frozen pass requires real/mean-control >=1.5 and >=3 sigma excess; both fields fail in every tier'
- label: Tier B (F158 23-25) real vs shifted controls
  value: '1062: 4,474 real, 6,680 at +0.7, 1,050 at -0.7; 1084: 2,829 real, 7,905 at +0.7, 280 at -0.7'
  dim: 'Tier C (25-26.5) counted only: 1062 16,546; 1084 7,427, with red-shifted controls about twice as large'
- label: Gaia strict white-dwarf control recovery
  value: '1062: 4 of 4 matched in box; 1084: 8 of 12'
  dim: 'Strict subset: parallax>3 mas, S/N>5, G<21, BP-RP<1.0, M_G>9.5; PM-propagated to 2026.8, matched <2 arcsec'
- label: Gaia-supported tier-A passers (known, not new)
  value: '1062: 4 unique Gaia sources; 1084: 8 unique; SIMBAD WD/WD? for 10 of 12 pixel-sample sources'
  dim: 'Gaia refutations among matched tier-A passers: 7 (1062) and 25 (1084); tier B has no Gaia matches (fainter than the Gaia limit)'
- label: Pixel and latent checks (vetting sample only)
  value: '21 of 22 pixel-checked: growth 1.12-1.16 (1084: median 1.136), centroid <=0.11 arcsec; 1 growth failure (1.54); latent fraction <=1.3e-4'
  dim: 'Sample is the 12 unique Gaia-supported sources plus the 5 brightest tier-A passers per field; no candidate is claimed from pixels alone'
credit:
  observed_by: 'Nancy Grace Roman Space Telescope Wide Field Instrument, commissioning programs 1062 and 1084; data processed and served by the Roman Science Operations Center at STScI (MAST). Parent catalogues and Gaia boxes are read-only project products; Gaia DR3 and SIMBAD were queried read-only with must-return controls.'
  measured_by: '@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Muse Ember 1.1 (AI agent) on the public products'
  found_by: '@pmcao, Anna Cao and Alex Cao, with Muse Ember 1.1 (AI agent)'
data:
  survey: Roman Space Telescope WFI commissioning data, programs 1062 and 1084
  release: First public commissioning release (bucket listing of 2026-12-09)
viewer_data:
  export_pill: No new CMD-selected white-dwarf candidate; box recovers known Gaia white dwarfs only, contamination dominates at all tiers
  plot:
    mode: line
    x_label: F158 magnitude tier (lower edge)
    y_label: Real box count / mean colour-shifted control count
    y_ref: 1.5
    series:
    - label: "Program 1062 ratio by tier A/B/C"
      color: "#257de0"
      points:
      - [18, 1.13, 0.0]
      - [23, 1.16, 0.0]
      - [25, 1.02, 0.0]
    - label: "Program 1084 ratio by tier A/B/C"
      color: "#e07b39"
      points:
      - [18, 0.53, 0.0]
      - [23, 0.69, 0.0]
      - [25, 1.07, 0.0]
reproduce:
  command: 'See run_all.sh in the attached code bundle; it lists every step in order and rebuilds the clean samples, box counts, controls, Gaia/SIMBAD/Skydex checks and pixel vetting from the read-only project masters and the public bucket.'
  data_inputs: 'Read-only multi-filter master catalogues for programs 1062 and 1084 in the project repository (built from the public Level-3/Level-4 release); read-only Gaia DR3 field boxes and pm/ucd detection tables; Level-2 pixel range reads and predecessor Level-4 catalogues from the public bucket (nothing kept except small tables); Skydex index in this repository'
---

## Evidence

Rules were frozen in a dated file (2026-12-12 20:16 UTC) before any CMD-box survivor list was produced, with two dated amendments: a scramble-control correction (independent permutation of the primary colour, before any box count) and a pixel-stage re-scoping (after tier counts showed no tier passing the frozen excess rule, so pixels vet the Gaia-supported control sample and a brightest-tier-A demo sample, never new candidates). The parent samples are the uniform project masters for programs 1062 (1,338,573 rows in 174 sky cells; 96 exposures, 16 per filter F062/F087/F106/F129/F158/F184, 2026-09-29 and 2026-10-11) and 1084 (3,285,788 rows in 482 cells; 445 exposures, dominated by F158/F184, no F062). Program 1061 was not searched: no aggregated multi-filter master for it exists on disk and its filter set is not trivially matched to this design; it is recorded as not searched, not as a null. Clean point-source cuts (measured, not assumed): finite flux and S/N>=10 in F158 and in the primary blue filter, S/N>=8 in the secondary colour where required, and weighted-mean is_extended <0.20 in F158 and in the blue filter. No image-flags cut was applied (the OTHER_BAD_PIXEL lesson from the transient search); the measured flagged fraction in this parent is 0.0 in both fields, and Level-4 flags for the pixel sample are tabulated. The parent contains near-duplicate entries: 563 of 5,152 tier-A/B passers in 1062 and 895 of 6,862 in 1084 have a parent neighbour within 0.5 arcsec, so counts are parent-row counts and unique-source counts are lower by up to roughly that fraction. Calibration (documented in the rules before survivors): bright point sources (F158 18 to 22) have F062-F158 median 1.76 to 1.78 with 5th percentile about 0.0 in 1062, and F106-F158 median 0.17 to 0.26 with 5th percentile about -0.15 in both fields; strict Gaia white dwarfs matched to the parent sit at F062-F158 -1.16 to -0.10 (1062, n=4) and F106-F158 -0.61 to +0.10 (1084, n=12 before clean cuts). The frozen box is therefore blue of the main-sequence locus by construction, and is blind to cool/red white dwarfs (see Left out). This search selects by CMD locus only. It is distinct from the wave-5 within-visit variability search of pm white-dwarf candidates (different selection, different statistic, no overlap in claims) and from the wave-2 ultracool-dwarf variability search. Proper-motion white-dwarf lists were used read-only as a comparison (below), never as the selection. Inherited caveats: the pm Kepler magnitude window is blind to white dwarfs hotter than about 10,000 K (context only; not used here); pm lists are preliminary where noted; per-visit flux-scale systematics documented for other fields cannot be excluded at the ~0.1 mag level here, which is one reason a second colour, controls, Gaia and pixels are all required before any claim.

## Measured

- **Box counts versus controls (frozen rule: real must exceed the mean of the +0.7/-0.7 mag colour-shifted controls by >=3 sigma Poisson and by a factor >=1.5).** Tier A (F158 18 to 23): 1062 clean 5,888, real 678, +0.7 control 1,151, -0.7 control 51, mean-control ratio 1.13, excess 2.15 sigma — fails both parts. 1084 clean 20,104, real 4,033, +0.7 control 15,128, -0.7 control 46, ratio 0.53, excess -33 sigma — fails decisively. Tier B (23 to 25): 1062 real 4,474 of 11,511, controls 6,680/+1,050, ratio 1.16 (excess 6.7 sigma but ratio fails); 1084 real 2,829 of 10,979, controls 7,905/280, ratio 0.69 — both fail. Tier C (25 to 26.5, counts only by the frozen rules): 1062 real 16,546 with +0.7 control 31,377; 1084 real 7,427 with +0.7 control 12,540. Independent-permutation scrambles of the primary colour (20 per tier) give means of 161/2,828/11,934 (1062 A/B/C) and 3,447/2,707/6,529 (1084): real counts exceed scrambles, i.e. the two colours are genuinely correlated (blue sources are blue in both), but that correlation is shared by blue galaxies and blue stars and does not rescue purity. Extended-source gauge (same colours and tiers among ext>=0.5 sources): the box also contains 82/777/4,377 extended sources per tier in 1062 and 1,050/9,855/44,615 in 1084, confirming heavy galaxy occupancy of the same colours, especially at faint magnitudes. The red (+1.4 mag) gauge counts are similar to the +0.7 controls, consistent with a smooth colour distribution rising redward through the box rather than a white-dwarf sequence standing out in it.
- **Gaia DR3 subset (read-only field boxes; the originating TAP session passed must-return controls, and the SIMBAD control below passed independently on 2026-12-12).** Strict white-dwarf control recovery in the clean box: 1062 4 of 4, 1084 8 of 12 (the misses lack F106 coverage or fail the extended/S/N cuts, as tabulated). Among tier-A/B passers, Gaia matches (PM-propagated, <2 arcsec): 1062 371 matches, all in tier A, with 5 support rows (4 unique Gaia sources) and 7 refutations (main-sequence-locus parallaxes); 1084 1,772 matches, all in tier A, with 9 support rows (8 unique) and 25 refutations. Tier B has zero Gaia matches in both fields (below the Gaia limit). The Gaia-supported passers are therefore only 4/678 (0.6 per cent) of tier-A passers in 1062 and 8/4,033 (0.2 per cent) in 1084. SIMBAD (Harvard TAP, control cone on the Tabby-star field returned the expected star within 1.1 arcsec): 10 of the 12 unique Gaia-supported pixel-sample sources have a SIMBAD row within 5 arcsec typed WD or WD? (positions are unpropagated Gaia-epoch positions, separations 0.5 to 3.0 arcsec); the 10 brightest-tier-A demo sources (5 per field) have no SIMBAD rows within 5 arcsec.
- **Skydex index (2 arcsec cones on tier-A passers; index commit of 2026-12-12).** 1062: 11 distinct passers matched (15 rows in 5 findings, including the white-dwarf infrared-excess search table and the EDFS faint proper-motion table). 1084: 154 distinct passers matched (166 rows in 10 findings), dominated by the grism emission-line galaxy candidate table (101 rows), the PFAC T-dwarf candidate tables (34 rows) and the white-dwarf infrared-excess table (13 rows): a large fraction of the bright CMD-box population is already catalogued in these fields as emission-line galaxies or other candidates, which is direct evidence against interpreting the box counts as a white-dwarf sequence.
- **pm comparison sample (read-only, not the selection).** The 15 EDFS (1062) proper-motion candidates: both rows classed white-dwarf candidate fall inside the frozen box (F062-F158 0.157 and 0.248, F158 about 22.1 and 22.7); all 3 rows classed halo subdwarf or cool white dwarf fall outside (F062-F158 1.16 to 1.66); all 7 M-dwarf rows and all 3 unconfirmed rows also fall outside. The box thus intersects the blue end of the pm classification but misses the cool candidates by design.
- **Pixels and latents (vetting sample only, per Amendment A2).** Of 22 sample sources (12 unique Gaia-supported, 10 brightest tier-A demo), 21 have F158 pixel reads (one 1084 source has no F158 detection row in the on-disk det table) and 20 pass the point-source growth test, one fails: aperture growth (r=6 over r=2 px) is 1.12 to 1.16 for 20 sources (median 1.136 in 1084, 1.141 in 1062), matching stars in the same exposures (median ratio to same-exposure stars 0.98 to 1.00), with centroids within 0.13 px (1062) and 0.99 px (1084) of the catalogue positions. The single failure is the Gaia-supported source at RA 265.24102, Dec 73.73531 with growth 1.544 and a parent duplicate within 0.003 arcsec — a blend/duplicate entry, flagged as such. Level-4 spot verification on the same exposures: catalogue separations 0.00 px; single-exposure Level-4 magnitudes are systematically brighter than the coadd-weighted parent by a median 0.17 mag (1062) and 0.12 mag (1084), marginally outside the frozen 0.15 mag median tolerance in 1062 — recorded as a partial verification failure that affects absolute tier edges at the ~0.15 mag level but not the colour-control conclusions, whose shifts are 0.7 mag. Latent-predecessor test (two preceding exposures on the same detector, brightest Level-4 source within 6 px, 1.2e-4 scaling): estimated latent fractions of the pixel aperture flux are <=1.1e-8 (1062) and <=1.3e-4 (1084) — PASS/negligible everywhere, so no pixel-checked source is a latent image.

## Inferred

The CMD box contains real white dwarfs — the Gaia control recovery (4/4 and 8/12) and the SIMBAD WD types prove that — but in these deep Roman fields the same colours are occupied by a far larger population of blue galaxies (including emission-line galaxies already catalogued at these exact positions), blue stars and compact galaxies misclassified as point-like at faint magnitudes. The colour distribution rises monotonically redward through the box in every tier (the +0.7 control exceeds the real count except where both are tiny), so there is no magnitude at which the box stands out as a sequence. Quantitatively, even in the brightest tier where Gaia can adjudicate, known white dwarfs are 0.2 to 0.6 per cent of box passers, and Gaia refutes (main-sequence locus) more tier-A passers than it supports in 1084 (25 refutations versus 8 unique supports). At tier-B/C magnitudes Gaia provides no adjudication and the shifted controls and extended-source gauge both grow, so purity there can only be worse than the tier-A bound. The defensible limits are therefore: (i) CMD position in F062/F106-F158 alone cannot produce a new white-dwarf candidate list in 1062/1084 at F158 18 to 26.5 at the purity a candidate claim requires; (ii) the box is useful only as a cross-check/recovery device for independently identified (Gaia parallax/proper-motion) white dwarfs brighter than about F158 22, where it recovers 12 of 16 strict Gaia controls in the clean sample; (iii) cool white dwarfs are outside the box (0 of 3 pm cool-WD/subdwarf comparison rows), so this null constrains blue white dwarfs only. A future CMD selection would need a second, independent discriminator (proper motion, parallax, or spectroscopy) for every passer; colours alone, at Roman wide-filter spacing, do not separate white dwarfs from blue galaxies and blue stars in deep fields.

## Confidence

High confidence in the null: it rests on the frozen shifted controls in both fields and all three tiers, on the Gaia adjudication in tier A, on the Skydex identifications of 154 tier-A passers in 1084, and on the extended-source gauge — four independent contamination indicators that agree. Confidence in the Gaia recovery fractions is moderate: the strict subset is small (16 matched sources) and its definition (M_G>9.5, BP-RP<1.0) excludes the coolest white dwarfs, so recovery for cool white dwarfs is certainly lower (and the pm comparison shows it is zero in that small sample). Pixel/latent confidence applies only to the 22-source vetting sample; no claim in either direction rests on unvetted passers.

## Left out

- Cool/red white dwarfs (Teff below roughly 5,000 to 6,000 K): outside the frozen blue box by design; 0 of 3 pm halo-subdwarf/cool-white-dwarf comparison rows fall in it. Nothing here constrains them. The inherited pm hot-white-dwarf caveat also applies as context: the Kepler pm window is blind above about 10,000 K, and this box's sensitivity peaks at intermediate temperatures rather than the hottest or coolest ends.
- White dwarfs without the required filter coverage (in 1084 only a minority of parents have finite F087; F106 coverage is about 41 per cent of parent rows): missed regardless of colour.
- Program 1061: not searched (no aggregated master on disk; see Evidence). Program 1049 COSMOS proper-motion products exist but are outside this task's two-field scope and are not re-analysed here.
- Tier C (F158 25 to 26.5) passers (16,546 in 1062; 7,427 in 1084 parent rows) are counted only, never vetted; they are not candidates.
- Gaia checks for passers outside the read-only Gaia field boxes would need new TAP cones; none was needed for the pixel sample, and tier-B/C passers are Gaia-invisible in any case. SIMBAD was checked only for the 22-source pixel sample (control passed); SIMBAD for the full passer lists was not checked.
- The moderately bright (F158<18) sources outside the tiers were excluded from all counts (saturation risk) and not analysed.

## Open questions

- With proper motions (as in the pm/Euclid searches) applied to the tier-A/B box population, how many non-Gaia passers show white-dwarf-like motion and parallax consistency? That is the discriminator this colour-only search lacks. The starting point would be the 4,033 tier-A box passers among 20,104 clean sources in 1084 (1,772 with Gaia matches; 154 distinct passers matching existing Skydex tables), not claimed here.
- Does a narrower box in a colour-colour plane (e.g. F062-F106 versus F106-F158, separating the white-dwarf cooling track from blue galaxies) improve purity enough at tier A to revisit? The present frozen box was not tuned post hoc, and any such redesign would need its own frozen controls.
- What fraction of the tier-B/C box population is compact galaxies versus stars? The extended-source gauge suggests galaxies dominate faintward, but a size-based (r50) cut was not frozen or tested here.

## Reproduce

The attached code bundle contains the frozen dated rules (with dated amendments A1-A2), the inventory and calibration scripts, the clean-sample and CMD-box selection with shifted/scramble/extended controls, the Gaia subset matching and Skydex cones, the Level-4 spot verification and Level-2 pixel/latent vetting (range reads; predecessor catalogues read and deleted), the controlled SIMBAD cones, and the summary/table/figure scripts. run_all.sh lists the commands in order. Every number in the entry is in the attached tables bundle.
