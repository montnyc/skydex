# muse_tidalhosts RULES — frozen 2026-12-12 (before inspecting any host outskirts)

Faint tidal streams/shells/plumes around the four nearby galaxies of the
wave-2 globular-cluster search, in deep Roman L3 sky-cell coadds, against
offset control discs in the same fields at essentially the same galactic
latitude. Boundary with dwarfgal: the published dwarf Roman
J034248.2-473222 near NGC 1433 (PR 619) is KNOWN and is never re-claimed
here; if it appears in a disc it is recorded as the known dwarf, classed
separately from tidal features, and excluded from every tidal count.
Folders only: code/muse_tidalhosts/, work/muse_tidalhosts/,
skydex/muse_tidalhosts/. No git/PRs/submissions; read-only public queries.

Pre-checks done before freezing (2026-12-12, code/skydex/match.py, no
rebuild, radius 600 arcsec at each host centre): no Skydex tidal-feature
entry exists for these fields. Matches within 600 arcsec are unrelated
kinds: NGC 1433 field — a transient (roman-j034215-471306), white-dwarf
search tables, distant movers; NGC 3213 — 1020 KBO candidates;
NGC 7145 — one white-dwarf search-table row at 560 arcsec;
PGC 028923 (COSMOS) — many COSMOS catalogue-table rows (quasar-pair
control sample, proper-motion/UCD tables, lens tables), none a tidal
finding. Distances/positions are taken from the wave-2 GC search
(work/muse_gc/RULES.md, work/muse_gc/HANDOFF.md), itself from
work/dwarfgal/hosts/host_list.csv; they are not re-derived here.

## 1. Hosts, adopted distances, inspection radii

Primary inspection disc radius R_insp = 50 physical kpc at the adopted
distance for every host (same physical aperture as the GC search's outer
region, extended). Image half-extent shown = 1.15 x R_insp (context only;
features are recorded only inside R_insp). Scale: 1 kpc = 206265/D_pc arcsec.

| host | prog | ra, dec (J2000) | D Mpc (method) | arcsec/kpc | R_insp angular | R_insp arcmin |
|---|---|---|---|---|---|---|
| NGC 1433 | 1089 | 55.506354, -47.222014 | 9.04 (NED-D) | 22.82 | 1141 arcsec | 19.01 |
| NGC 3213 | 1020 | 155.322197, 19.651721 | 21.984 (CF3-Z) | 9.38 | 469 arcsec | 7.82 |
| NGC 7145 | 1020 | 328.334196, -47.882563 | 23.60 (NED-D) | 8.74 | 437 arcsec | 7.28 |
| PGC 028923 | 1049 | 150.043203, 2.155949 | 27.79 (CF3-Z) | 7.42 | 371 arcsec | 6.19 |

PGC 028923's distance is CF3-Z only (no SIMBAD name confirmation in the
GC search); its physical radii carry that uncertainty and are stated so.
Coverage fraction of each disc (finite superpixels inside R_insp) is
reported per disc; a disc with coverage <0.50 is reported as searched
only over its covered area, never as a full disc.

## 2. Data and download plan (tile by tile, delete after use)

Primary: L3 F158 sky-cell coadds of the GC-search visit sets (one visit
per host, so host and its controls share identical depth):
- NGC 1433: prog 1089, F158 visit 05033001001001.
- NGC 3213: prog 1020, F158 visit 03002001005001.
- NGC 7145: prog 1020, F158 visit 05017001001001.
- PGC 028923: prog 1049, F158 visit 01001001002002 (GC RULES table).
Secondary (candidates only): F062 coadds of the same visit sets
(NGC 1433 05033001005001; NGC 3213 03002001002001;
NGC 7145 05057001001001; PGC 028923 01001001001001), rendered as zooms
at candidate positions with the same stretch family (section 3).
Cell lists are taken read-only from the existing dwarfgal cell index
(work/dwarfgal/cells/cells_<prog>.csv: key, size, centre, visit, filter);
the script verifies every used key's visit/filter against this section
and stops on mismatch (any mismatch -> dated amendment before use).

Access: HTTP range reads of the `data` block only (code/muse_gc/l3io.py
copied into code/muse_tidalhosts/), one sky cell at a time. Each cell is
binned to 20x20-native-pixel superpixels (1.1 arcsec; see section 3),
its superpixel sky positions (ra/dec of superpixel centres, from the
cell WCS) and SB are cached as a small .npz in
work/muse_tidalhosts/cache/, and no full ASDF file is ever retained.
Cells are fetched only if their centre lies within the image extent of
a host or control disc plus one cell half-width (275 arcsec).
Retained footprint target <30 GB (expected: superpixel caches only,
tens of MB per cell; mosaic .npz per disc a few MB). Workers: max 2,
nice/ionice, single-threaded env vars before numpy, load<26 gate
checked before each launch, no process >~20 GB.

## 3. Rendering and the fixed surface-brightness stretch

Native L3 pixel 0.055 arcsec (data in MJy/sr). Superpixels: 20x20 native
pixels binned by mean over finite pixels -> 1.10 arcsec superpixels.
Surface brightness conversion: SB[nJy/arcsec^2] = data[MJy/sr] x
1e15/206265^2 = data x 23502.4. AB surface brightness
mu = 31.4 - 2.5 log10(SB[nJy/arcsec^2]).

Fixed stretch for EVERY disc (host and control, F158): display array
arcsinh((SB - bg)/S0) clipped to [-0.5, 3.2], grey-reversed, where
bg = median SB of all superpixels of that host's visit/filter cells
(one number per visit-set, computed from the caches, identical for the
host disc and its controls — never per-disc) and S0 = 20 nJy/arcsec^2
frozen here (mu=28.4 at SB=S0). No per-disc rescaling, no tweaked
stretches after seeing discs. F062 zooms use the same form with the
F062 visit bg and the same S0 = 20 nJy/arcsec^2.
Mosaics are built on a tangent grid at the superpixel scale (1.1 arcsec)
centred on the disc centre, north up, east left; red cross = centre,
cyan circle = R_insp, plus 0.5xR_insp ring. Non-finite = coverage gaps,
shown white.
A noise calibration (median `err`-block superpixel sigma per visit-set)
is measured from the caches/err blocks BEFORE any disc is viewed and
appended below as a dated calibration note; it sets the stated SB floor
interpretation but does not change S0.

## 4. Feature recording threshold (what counts as "recorded")

A feature is RECORDED on a disc if, at the frozen stretch, it is a
coherent diffuse structure (not a single point source/star/galaxy core)
with ALL of:
- angular length along its major axis >= 30 arcsec (about 27 superpixels);
- width >= 3 arcsec (resolved: at least ~3 superpixels across at its
  widest) — narrower linear things are recorded only as possible
  bright-star spikes (artefact class, section 5);
- visible continuity over that length (no requirement of uniform SB);
- centre (recorded host-relative midpoint) inside R_insp.
Every disc is inspected by the agent personally and every recorded
feature gets: host-centric radius (kpc at adopted D for host discs;
arcsec for controls), position angle of the feature midpoint from the
centre (deg, east of north), major-axis PA, orientation vs radial
(0 deg = purely radial, 90 deg = purely tangential), length, width,
and a class from:
- stream: elongated (length/width >= 3), straight or curved, detached
  or connected to the host/companion;
- shell: arc-like around the host, major axis closer to tangential,
  concave side toward the host, at a roughly constant radius;
- plume/fan: broad diffuse excess (length/width < 3 but length >= 30
  arcsec), connected or detached, no sharp edges;
- tail: narrow stream physically connected to the host disc or to a
  companion galaxy visible in the disc;
- artefact/known classes (recorded but never counted as tidal):
  bright-star spike/diffraction/reflection, neighbouring-galaxy halo
  or its own tidal debris centred on that neighbour, coverage edge,
  detector/cell gap edge, background cluster diffuse light, known
  dwarf Roman J034248.2-473222 (PR 619), unresolved point-source chains.
Borderline smudges below the length/width cuts are NOT recorded (they
may be noted in the inspection log as sub-threshold, not counted).

## 5. Controls (inspected identically — committed)

3 control discs per host (12 total), same angular radius R_insp as the
host disc, same visit/filter, same stretch, same recording threshold,
inspected by the agent in the same way and recorded in the same table.
Selection algorithm (frozen; seed 20261212): candidate centres drawn
uniformly (RNG) in azimuth and radius 1.6-4.0 x R_insp from the host,
kept in RNG order only if (a) disc coverage from covering-cell geometry
>= 0.65, (b) centre separation from the host > 1.5 x R_insp, (c) centre
separation from every already-kept control of that host > 0.9 x R_insp,
(d) the disc does not contain the host centre. Same field => same
galactic latitude to within the field extent (stated per control as
its host-relative offset). If fewer than 3 pass for a host, that is
reported (no hand-picked replacements after seeing discs). Control
centres are computed from cell geometry before any disc rendering.
Comparison: recorded tidal-class features per disc and per covered
100 arcmin^2, hosts vs controls, by class and orientation.

## 6. Candidate criteria (for a clear-feature draft entry)

A recorded stream/shell/plume/tail becomes a candidate for a Skydex
draft only if ALL hold:
(i) classed stream/shell/plume/tail (not artefact/known) on a HOST disc,
    inside R_insp, meeting section-4 cuts;
(ii) not centred on a neighbouring galaxy: no catalogued galaxy
    (SIMBAD cone at the feature and at any bright knot on it, and the
    L4/GC-search context) within one feature width of its major axis
    that could be its source, OR if a companion lies on the axis it is
    recorded as the probable progenitor and the feature is described as
    debris of that companion, still host-referenced;
(iii) F062 zoom at the same sky position shows diffuse light at the
    frozen stretch (not a spike/star chain), and the feature colour
    F062-F158 from superpixel SB medians (feature aperture vs local
    background annulus) is within 0.8 mag of the host inner-disc colour
    (5-10 kpc annulus median, same method) — background-galaxy/cluster
    light with a very different colour fails;
(iv) SIMBAD Harvard TAP cones (feature centre, host centre, radius =
    max(60 arcsec, feature half-length), with a must-return control
    cone on the host that returns the host) show no known stream/shell/
    galaxy explaining it; any literature stream/shell named in the
    cones is flagged KNOWN, not new;
(v) Skydex match.py cone (same radius, no rebuild) shows no existing
    tidal/dwarf entry covering it (PR 619 dwarfcone is expected near
    NGC 1433 and is flagged known if matched);
(vi) not a coverage/cell edge: the feature does not coincide with a
    finite-superpixel edge (checked on the mosaic finite mask).
If no feature passes (i)-(vi), the outcome is a scoped limits entry
(coordinator decides) stating discs inspected, coverage, feature
counts by class vs controls, and the SB floor actually probed.

## 7. Artefact rejection criteria (section 4/5 classes, applied first)

Bright stars: radial/cross spikes aligned with a bright star, width
~1-3 arcsec, or a halo centred on a star -> artefact. Neighbouring
galaxies: diffuse light centred on, or symmetric around, a
catalogued/visible neighbour -> neighbour class (its own debris is
recorded as neighbour-centred, not host tidal). Coverage edges:
linear features following a cell/coverage boundary within 2
superpixels -> edge artefact. Detector gaps: straight-edged voids
rimmed by noise -> gap artefact (the void itself is never a feature).
Known dwarf: Roman J034248.2-473222 position checked on the NGC 1433
disc; anything at that position is class KNOWN-DWARF-PR619.

## 8. Injections (SB floor) and latent statement plan

Injection (superpixel level, after primary inspection recording is
complete, to avoid contaminating the primary counts): synthetic curved
streams (length 120 arcsec, width 8 arcsec) at mu = 25.5, 26.5, 27.5,
28.5 mag/arcsec^2 injected into two chosen control-disc SB arrays
(quadrant positions recorded in a separate file, not drawn on the
images), rendered at the frozen stretch, and inspected by the agent;
recovery per SB level is reported. If this is not done, the report
states "no injection" plainly and quotes only the err-based sigma floor.
Latent images: L3 coadds here stack multiple exposures per cell
(cell `members` >= 2 in the index; mosaics of >=2 exposures), and the
features sought are extended >=30 arcsec, not single-exposure point
sources, so the predecessor-exposure latent test is inapplicable to a
coadd tidal claim (stated in any draft). If any candidate instead rests
on a single exposure/single visit point-like source, the
21_latent_check.py predecessor test is run before it is claimed.

## 9. Known-object checks plan (candidates and hosts)

SIMBAD Harvard TAP (control-verified, dated): host-centre cones
(returns the host), feature-centre cones for candidates, plus the
host-list companions within each disc from SIMBAD all-types cones.
Failures recorded as NOT CHECKED with reason. Skydex match.py cones
as in section 6(v). NED/VizieR cones only if SIMBAD flags a possible
known stream/shell needing disambiguation (recorded).

Amendments (dated, with what had been seen — none yet):

## Amendment A1 — 2026-12-12 (before any disc rendering/inspection)
Reason: the frozen control search (radius 1.6-4.0 x R_insp, 5000 tries)
kept only 1 of 3 controls for NGC 1433 (19-arcmin disc in an irregular
visit footprint); the other hosts kept 3 within 9 tries. No disc had
been rendered or inspected. Change (geometry only): search radius
1.6-8.0 x R_insp, up to 50000 tries, all other criteria unchanged
(coverage proxy >=0.65, >1.5 R_insp from host, >0.9 R_insp between
controls, no host centre in disc, seed 20261212). If NGC 1433 still
keeps <3, that shortfall is reported as-is.
Implementation note 2026-12-12 (A1 rerun, still pre-inspection): the
first A1 run was stopped by the agent after ~5 min (per-try dense
distance matrix too slow for NGC 1433). The coverage proxy is now
evaluated with a KD-tree in the host tangent plane; criteria, grid
(45 arcsec), 200-arcsec threshold, seed and RNG draw order unchanged.
## Amendment A2 — 2026-12-12 (bug fix, before any disc inspection)
00_setup.py deduplicated needed_cells.csv on (filt,visit,cell) across
discs, dropping per-disc rows for cells shared between a host and its
controls (rendered PGC028923_CTRL3 with 2 cells, coverage 0). Fix:
needed_cells.csv regenerated with per-disc rows (00b_needed.py;
00_setup.py patched); fetch already used the per-host union so no
tile was missed. No disc had been inspected when this was found
(only coverage numbers in the render log were seen).
## Amendment A3 — 2026-12-12 (calibration, before viewing any disc)
Err-block calibration (03_calib.py; complete F158 caches for NGC 7145
and PGC 028923, fetched subsets for the other two at amendment time):
median superpixel (1.1 arcsec) err sigma = 75 (NGC7145), 131 (PGC),
49 (NGC3213), ~34 (NGC1433) nJy/arcsec^2, i.e. mu(1 sigma) =
26.7/26.1/27.2/27.6. The frozen S0=20 nJy/arcsec^2 is therefore
0.15-0.6 sigma and would render noise speckle, not sky. Change:
S0 per host visit-set = 2 x (median superpixel err sigma of that set,
formula as in 03_calib.py), identical for the host disc and its
controls and recomputed in 02_render.py from the complete caches.
No disc image had been viewed at amendment time (only coverage
numbers from the render log). The SB floor interpretation: a
coherent feature at SB excess = 2 x S0 = 4 sigma per superpixel,
strongly detected when summed over >=30 arcsec of length.
## Amendment A4 — 2026-12-12 (display orientation, implementation fix)
02_render.py plotted tangent-east to the right; the axis label said
east-left. Display only: mosaic arrays unchanged (columns = east+),
images now flipped horizontally so east is left, north up. Discs
already inspected (NGC7145, PGC028923 + controls) are re-rendered
from the same mosaics; no new data were viewed.
