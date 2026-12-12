---
id: roman-nearby-galaxy-tidal-features-limits
name: 'Roman commissioning fields: tidal features around four nearby galaxies and their limits'
short_description: 'Tidal-feature search around four nearby galaxies in F158 coadds: no stream, shell, plume or tail recorded'
claim: 'A frozen visual search for coherent diffuse tidal structures (length at least 30 arcsec, width at least 3 arcsec, centre inside 50 kpc) in Roman L3 F158 sky-cell coadds, rendered as 1.1-arcsec-superpixel tangent discs at one fixed stretch per visit set, inspected four host discs (NGC 1433, NGC 3213, NGC 7145, PGC 028923) and ten same-field offset control discs of the same angular radius. No stream, shell, plume or tail meeting the frozen recording cuts was recorded on any host disc (0 features over 1355 arcmin2 of covered host-disc area) or any control disc (0 over 1655 arcmin2 covered). Recorded non-tidal structures were 18 bright-star spike/halo artefacts, 2 gap/cell-edge artefacts and 4 neighbouring galaxies. Superpixel-level stream injections into two control discs were recovered visually only at mu=25.5 mag/arcsec2 in the NGC 3213 control (marginal at 26.5, not recovered at 27.5 or 28.5; the PGC 028923 mu=25.5 injection fell in a coverage gap and the rest were not recovered), and tile-to-tile pedestal steps in these coadd mosaics are typically several times the frozen stretch scale, so the practical visual surface-brightness floor is brighter than the per-superpixel error-based floor (1-sigma mu 26.1-27.4 by visit set). No tidal feature is claimed.'
claim_type: null-result
status: candidate
kind: tidal-features-search-limits
moving: false
discoverer: '@pmcao, Anna Cao, Alex Cao'
discovered_date: '2026-12-12'
viewer: figure
images:
  figure: findings/assets/roman-nearby-galaxy-tidal-features-limits/host_discs_montage.png
  figure_caption: 'The four host discs in F158 at the frozen per-visit stretch (cyan circle = 50 kpc inspection radius, red cross = host centre, east left, north up): NGC 1433 (coverage 0.80), NGC 3213 (0.85), NGC 7145 (0.98) and PGC 028923 (1.00). All discs show tile-pedestal steps and bright-star spikes; no coherent stream, shell, plume or tail meeting the frozen cuts is visible inside the circles. Control discs are in the full-resolution renders produced by the attached code, not in this montage.'
coords:
  ra_deg: null
  dec_deg: null
  epoch_mjd: null
identifiers:
- Roman WFI program 1089
- Roman WFI program 1020
- Roman WFI program 1049
- NGC 1433
- NGC 3213
- NGC 7145
- PGC 028923
summary_rows:
- label: Discs inspected (hosts + controls)
  value: '14 discs: 4 hosts + 10 controls (NGC 1433 kept 1 control under the frozen algorithm; 3 each for the others)'
  dim: 'radius 50 kpc at the adopted distance per host (1141, 469, 437, 371 arcsec); controls same angular radius, same visit/filter/stretch'
- label: Recorded tidal-class features (stream/shell/plume/tail)
  value: 'hosts 0, controls 0'
  dim: 'over 1355 arcmin2 covered host area and 1655 arcmin2 covered control area; Poisson 95% upper limit for zero events is 3.0 features over each covered area, before the sensitivity caveats in the text'
- label: Recorded non-tidal structures
  value: '18 bright-star artefacts, 2 gap/cell-edge artefacts, 4 neighbouring galaxies (14 discs)'
  dim: 'recorded at the same frozen cuts and never counted as tidal; see the attached inspection log'
- label: Injection recovery (visual, superpixel level)
  value: 'NGC 3213 control: mu 25.5 recovered, 26.5 marginal, 27.5/28.5 not recovered; PGC 028923 control: 25.5 not testable (coverage gap), 26.5-28.5 not recovered'
  dim: 'curved streams about 250-315 arcsec long, 8 arcsec wide, injected into two control mosaics after the primary inspection'
credit:
  observed_by: 'Nancy Grace Roman Space Telescope Wide Field Instrument, commissioning programs 1089, 1020 and 1049; data processed and served by the Roman Science Operations Center at STScI (MAST). Galaxy distances: NED-D (NGC 1433, NGC 7145) and CF3-Z (NGC 3213, PGC 028923) from the host table of the earlier globular-cluster search; known-object positions: SIMBAD (Harvard mirror TAP).'
  measured_by: '@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Muse Ember 1.1 (AI agent) on the public products'
  found_by: '@pmcao, Anna Cao and Alex Cao, with Muse Ember 1.1 (AI agent)'
data:
  survey: Roman Space Telescope WFI commissioning data, programs 1089, 1020 and 1049
  release: First public commissioning release (bucket listing of 2026-12-09)
viewer_data:
  export_pill: No tidal stream, shell, plume or tail recorded in any host or control disc; scoped limits stated
  plot:
    mode: line
    x_label: Injected stream surface brightness mu (mag/arcsec2)
    y_label: Visual recovery in injected control crop (1=recovered, 0.5=marginal, 0=not recovered)
    y_ref: 0.5
    series:
    - label: "NGC3213_CTRL1"
      color: "#257de0"
      points:
      - [25.5, 1.0, 0.0]
      - [26.5, 0.5, 0.0]
      - [27.5, 0.0, 0.0]
      - [28.5, 0.0, 0.0]
    - label: "PGC028923_CTRL1"
      color: "#f47230"
      points:
      - [25.5, 0.0, 0.0]
      - [26.5, 0.0, 0.0]
      - [27.5, 0.0, 0.0]
      - [28.5, 0.0, 0.0]
reproduce:
  command: 'See the attached code bundle and its run_all.sh; they rebuild every table in the bundle from the public bucket L3 sky-cell coadds by HTTP range reads (superpixel caches are rebuilt by the fetch step), then render the 14 discs, apply the recorded inspection log, injections and quantitative summary.'
  data_inputs: 'Public Roman bucket L3 F158 sky-cell coadds read by HTTP range requests (anonymous, read-only; no full image files retained); SIMBAD Harvard TAP cone searches; Skydex index match.py on the existing index'
---

## What was searched

Faint tidal streams, shells, plumes and tails around the four nearby galaxies of the earlier globular-cluster search, in deep Roman L3 F158 sky-cell coadds (one visit set per host, so each host and its controls share identical depth): NGC 1433 (55.506354, -47.222014; 9.04 Mpc NED-D; program 1089 visit 05033001001001), NGC 3213 (155.322197, +19.651721; 21.984 Mpc CF3-Z; program 1020 visit 03002001005001), NGC 7145 (328.334196, -47.882563; 23.60 Mpc NED-D; program 1020 visit 05017001001001) and PGC 028923 (150.043203, +2.155949; 27.79 Mpc CF3-Z; program 1049 visit 01001001002002; the CF3-Z distance has no SIMBAD name confirmation). Each host was inspected inside a disc of radius 50 kpc at its adopted distance (1141, 469, 437 and 371 arcsec). Cells were range-read one at a time from the public bucket and binned to 20x20-native-pixel (1.10 arcsec) superpixels; no full image file was retained.

The dated rules file (attached) was frozen before any disc was rendered or inspected. Its recording cuts are: a coherent diffuse structure, not a single point source, star or galaxy core, at least 30 arcsec long, at least 3 arcsec wide, with visible continuity, whose centre lies inside the 50 kpc radius; classes are stream, shell, plume and tail for tidal candidates, and bright-star spike/halo, neighbouring-galaxy, coverage/cell/gap edge, and the known dwarf Roman J034248.2-473222 (published in PR 619, never re-claimed here) as non-tidal classes recorded separately. The display stretch was fixed per visit set (one background and one scale for a host and its controls alike), after a dated pre-inspection calibration amendment setting the scale to twice the median superpixel error of that visit set: 82, 97, 150 and 261 nJy/arcsec2 in the host order above (1-sigma surface-brightness errors 41, 49, 75 and 131 nJy/arcsec2, i.e. mu(1 sigma) 27.4, 27.2, 26.7 and 26.1 mag/arcsec2). Disc-count note: the frozen control algorithm (seed 20261212, dated amendment widening the search radius to 1.6-8.0 disc radii) kept 3 controls for NGC 3213, NGC 7145 and PGC 028923 but only 1 for NGC 1433 (whose 19-arcmin disc sits in an irregular footprint), giving 14 discs in total rather than the 16 that the 3-per-host design would have produced; no hand-picked replacements were made.

## Real against controls

Every host and control disc was inspected at the frozen stretch and recorded in the same table (attached). Recorded tidal-class features: hosts 0 of 4, controls 0 of 10. Covered areas inside the inspection radius are 1355 arcmin2 summed over host discs (NGC 1433 907 at coverage 0.80, NGC 3213 164 at 0.85, NGC 7145 163 at 0.98, PGC 028923 120 at 1.00) and 1655 arcmin2 over control discs. Three control discs have low coverage and are searched only over their covered area: NGC1433_CTRL1 (0.47), NGC7145_CTRL3 (0.49) and PGC028923_CTRL3 (0.18). For zero recorded events the Poisson 95% upper limit is 3.0 features over each covered area, i.e. below 0.22 recorded features per 100 arcmin2 on host discs and below 0.18 per 100 arcmin2 on control discs; these rate limits are only as strong as the visual sensitivity discussed below.

Non-tidal recordings at the same cuts were frequent in both samples and similar in character: 18 bright-star spike/halo artefacts, 2 linear gap/cell-edge artefacts and 4 neighbouring galaxies across the 14 discs (for example the elongated neighbour LEDA 493212 inside the NGC 7145 disc, recorded as neighbour-centred light). The known PR 619 dwarf near NGC 1433 lies at roughly +476 arcsec east and -1143 arcsec north of that host centre, a separation of about 1237 arcsec, outside the 1141-arcsec inspection radius and in or near a coverage gap, so it was not recorded on the disc and is not re-claimed.

Known-object checks: Harvard SIMBAD TAP cones at the host centres (must-return control cone on NGC 1433 returns rows) return the named galaxies for NGC 1433, NGC 3213 and NGC 7145 and field COSMOS galaxies for PGC 028923, with no catalogued stream or shell named. NED/VizieR cones were not run: the frozen plan called for them only if SIMBAD flagged a possible known stream or shell, which it did not. Skydex match.py cones (existing index, no rebuild, 600 arcsec at each host centre, 2026-12-12) return only unrelated kinds (a transient and white-dwarf/TDE tables at NGC 1433, a program-1020 KBO table at NGC 3213, one white-dwarf table row at NGC 7145, and COSMOS catalogue/control tables at PGC 028923); no tidal-feature entry covers any of these fields.

## Pixel verification and sensitivity

There is no candidate to verify: no recorded feature on any host disc passed the first candidate criterion (tidal class inside the inspection radius at the frozen cuts), so the F062 zoom and colour criteria were not applied to any feature and no F062 cells were fetched. The injections therefore carry the sensitivity statement. Curved synthetic streams (about 250-315 arcsec long, 8 arcsec wide) at mu = 25.5, 26.5, 27.5 and 28.5 mag/arcsec2 were added at the superpixel level to two control mosaics after the primary inspection and the resulting crops were inspected against the uninjected controls. In NGC3213_CTRL1 the mu=25.5 arc was recovered where covered, mu=26.5 was marginal (a faint streak, not confidently identifiable at full-disc scale), and mu=27.5 and 28.5 were not recovered. In PGC028923_CTRL1 the mu=25.5 injection midpoint fell in a coverage gap (not testable) and mu=26.5-28.5 were not recovered.

That visual floor is much brighter than the error-based floor, and the reason is visible in the renders: tile-to-tile pedestal steps between adjacent sky cells are typically hundreds to over a thousand nJy/arcsec2 in the NGC 3213 and PGC 028923 mosaics, several times the frozen stretch scale (see the per-disc pixel statistics in the attached tables: median excess over the per-visit background, outside the central 0.15 disc radii, reaches about +850 nJy/arcsec2 on NGC3213_CTRL1 and +1630 nJy/arcsec2 on PGC028923_CTRL1, against stretch scales of 97 and 261 nJy/arcsec2). A coherent feature at a surface-brightness excess of twice the stretch scale (4 sigma per superpixel on the error calibration) would be strongly detected against the error noise summed over its length, but in practice it must also stand out against these pedestal steps and bright-star spikes. The limits stated here are therefore limits on features that would have been recorded visually at the frozen stretch in these mosaics, demonstrated by injection to roughly mu=25.5 in the NGC 3213 field and not demonstrated at any injected level in the PGC 028923 control; they are not limits at the mu=26-27 error-based floor, and they do not exclude fainter or narrower debris, debris hidden under the host galaxy body, or debris in the uncovered fraction of any disc.

Latent-image (persistence) statement: the search rests on L3 coadds stacking multiple exposures per sky cell and on extended structures at least 30 arcsec long, not on single-exposure point sources, so the predecessor-exposure latent test is inapplicable to any claim here (no claim is made). No feature rests on a single date or visit set in the point-source sense.

## What was not checked

- F062 zooms and F062-F158 colours: no feature passed the tidal-class recording cuts on a host disc, so the second-filter candidate criteria were never triggered and no F062 cells were fetched.
- NED/VizieR cones (not triggered, see above), and a Transient Name Server check (not applicable: no transient or point-source candidate is claimed).
- Features below the frozen recording cuts (under 30 arcsec long or under 3 arcsec wide), features centred outside the 50 kpc radius, and anything in the uncovered part of a disc (notably the three low-coverage controls listed above and the 20% of the NGC 1433 disc that is uncovered).
- Tidal debris projected on the bright host bodies themselves, where galaxy light dominates the stretch.
- Any distinction between a very faint shell/stream at mu below about 25.5-26.5 and the tile-pedestal systematics: the injections show such features would not have been recorded visually in these renders, so their absence here is not evidence of absence at those levels.
- Distances are adopted, not re-derived; PGC 028923 in particular rests on a CF3-Z redshift-based distance, so its physical radius and kpc scales carry that uncertainty.

## Reproduce

The attached code bundle contains the setup and control-disc selection, the range-read tile fetcher and superpixel binning, the error calibration, the mosaic renderer at the frozen stretch, the SIMBAD/Skydex cone checks, the injection script, the quantitative per-disc summary, plus the dated rules file (with its amendments) and the concatenated output tables (disc definitions, coverage manifest, calibration, inspection log, injection truth and recovery, and per-disc quantitative statistics). The inspection log is the agent-recorded classification of the rendered discs; re-running the code rebuilds the mosaics and tables from the public bucket. Each step is single-threaded.
