# muse_voids - frozen rules (written BEFORE any density map / void survivor computed)

Date frozen: 2026-12-12 (wave-6 continuation). Any later change = dated amendment
stating what had been seen.

## Central caveat (stated in every claim)
Most sources have NO redshift. "Void" here is defined purely algorithmically in
2D catalogue (projected sky) space. A 2D underdensity is NOT a 3D void: it is a
projected underdensity along the line of sight, possibly a depth/coverage step,
a real large-scale underdensity integrated over all redshifts, or a mixture.
No 3D void, no distance, and no new-object claim is made. Galaxies in these
apertures are known/catalogued galaxies in underdense sky; the deliverable is
at most a census/environment (density-ratio) measurement, not new objects.

## Novelty / overlap checked before freezing (2026-12-12, index not rebuilt)
- work/skydex_index listed (VERSION read at draft stage, not rebuilt,
  concurrent agents). README.md galaxy/cluster entries read: wave-1
  roman-commissioning-galaxy-cluster-search-limits (overdensities, opposite
  sign), wave-5 PFAC galaxy-pair census, mergers/dustlane/highz/lens/dwarf
  entries. None is a projected-underdensity (void-aperture) census. Boundary:
  clusters = overdensity; pairs = close pairs; mergers/dustlane = morphology
  of individual galaxies. This search does none of those.
- Latent-image test: N/A stated for catalogue/coadd-based work. No source is
  claimed from a single date/visit; highlighted galaxies rest on multi-visit
  L3 coadds (nvis recorded per stamp). Parent requires nvis>=2 in catalogue.

## Resource gate (this agent, from brief - newest task wins over wave text)
Cap 1 computing worker; nice -n 19 ionice -c3; OMP/OPENBLAS/MKL/NUMEXPR=1 in
shell AND os.environ at script tops before numpy import; <20 GB per process;
ps check after 1 min of any worker; 1-min load checked before EACH worker,
start only if <27, launch nothing at >=32 (background gated launcher if
closed; no foreground sleep loops; short steps exempt).

## Fields (frozen)
Programs 1049 (COSMOS), 1062 (EDFS/HLTDS demo) and 1084 (PFAC deep field):
L3 sky-cell L4 catalogues cached in work/highz/cat/<prog>/, as used by
muse_clusters / muse_mergers / muse_dustlane (all read-only here). Other
programs (1020, 1089 disjoint pointings) are NOT searched.

## Galaxy catalogue sample (frozen, read-only reuse)
Per field: work/muse_mergers/parent_<prog>.parquet (consolidated F158
detections on a 0.5 arcsec grid; parent cuts frozen there: 18.0<=m158<=24.0,
median aper08 S/N>=8, median is_extended>0.5, semimajor>=0.12 arcsec,
fluxfrac_radius_50>=0.12 arcsec, psf_flags==0, nrows>=3, nvis>=2).
These are the galaxies for the density census (extended/resolved catalogue
sources; no claim every row is a galaxy - stars/blends can enter at low rate,
bounded by pixel checks on the highlighted subset). This agent does not edit
that file; scripts read it read-only (like muse_dustlane/01_build.py).

## Void algorithm (frozen, 2D only)
- Tangent plane per field about the median (ra,dec) of the galaxy sample:
  x=(ra-ra0)*cos(dec0), y=dec-dec0, degrees.
- Grid centres every 1.0 arcmin over the sample bounding box.
- Aperture: circle radius R=4.0 arcmin (area 50.27 arcmin^2).
- Coverage proxy (independent of galaxy density): unique F158 sky cells in
  work/highz/cat/<prog>/meta_*.csv (cell centres ra_c,dec_c; cell size
  5000 px * 0.055 arcsec = 4.583 arcmin). A sample point is covered if
  within 2.5 arcmin of a cell centre. Aperture coverage fraction = covered
  fraction of points on a 0.5 arcmin sub-grid inside the aperture.
  ELIGIBLE centre: coverage fraction >= 0.90. (Centres failing this are
  excluded, never counted as voids - coverage holes are not voids.)
- Bright-source exclusion: centre excluded if within 2.0 arcmin of any
  parent-sample source with m158 < 18.5 (saturated-star halo / masked
  detection suppression could fake an underdensity). Recorded as excluded.
- Density estimator: top-hat count N(R) of galaxy-sample sources in the
  aperture; density = N / (pi R^2) (apertures >=90% covered; residual
  <=10% uncovered area is a stated bias, bounded by the coverage fraction
  column kept per centre).
- Field reference: median N_med over eligible centres (per field).
- VOID aperture (frozen): N <= 0.60 * N_med (>=40% underdense vs field median
  projected density). No tuning to survivors.
- Void regions: connected components (8-connectivity on the 1-arcmin grid)
  of void apertures; a region is reported only if it contains >=5 grid
  cells. Region stats: n_cells, min/mean N/N_med, centre (mean of cells,
  converted back to ra/dec), galaxy count in the union of its apertures.
- Void galaxies: galaxy-sample sources lying within R of ANY void-aperture
  centre (union). Counts are aperture-union counts, not region-polygon counts.

## Bright-limit sensitivity (frozen, same algorithm)
Repeat the identical procedure on the m158<=22.0 subset (same eligibility,
same R, threshold 0.60 x its own median). If underdensities exist only at the
faint limit they are depth/completeness suspects; both results are reported.

## Controls (frozen, identical cuts/thresholds, seed 20261212)
(a) Uniform-position shuffle: galaxy positions redrawn uniformly over the
covered footprint (sample covered 0.5-arcmin grid points + uniform jitter),
magnitudes kept as a set; recompute eligible-centre densities, median and
void-cell count/fraction. 20 realisations per field.
(b) Depth-stratified shuffle: as (a) but positions redrawn within strata of
local F158 depth proxy = number of distinct F158 visits of the nearest sky
cell (from meta). 20 realisations per field. This control preserves
coverage/depth steps, so (real - (b)) isolates clustering beyond steps.
(c) Random-field apertures: per field, 200 draws of n_void eligible centres
(with replacement across draws, without within a draw), count galaxies in
each aperture; report mean +/- sd of count per aperture vs void apertures.
(d) Magnitude shuffle: magnitudes permuted among positions (100x); void-galaxy
median m158 vs shuffled - tests whether void galaxies are merely the faint,
incompleteness-prone tail. (Positions/densities unchanged by construction.)

## Census outputs (frozen)
Per field: eligible centres, N_med, void apertures/cells, void regions,
union void-galaxy count, void/field density ratio with Poisson error on the
ratio (sqrt(N)/N for counts; median uncertainty by bootstrap over centres,
1000 resamples seed 20261212), magnitude distribution of void galaxies vs
field (medians, KS statistic), and the same for the m<=22 subset.
Errors are Poisson/bootstrap only - cosmic variance / depth systematics are
caveats, not folded in, and said so.

## Highlighted subset + pixel verification (frozen)
Highlighted galaxies = 5 brightest (smallest m158) void galaxies per field
(15 total). Each is pixel-verified on L3 F158 coadds (up to 3 visits,
copied muse_mergers photlib/stamp logic, files not retained):
PASS requires (all frozen): stamp finite fraction >=0.80; aperture flux in
r=0.50 arcsec >=5 sigma (sigma = robust scatter of same-size apertures on a
grid over the stamp away from centre); extended, not single-pixel:
flux(r<=0.11 arcsec)/flux(r<=0.50 arcsec) < 0.70. FAIL = artefact/not-a-galaxy
for census-highlight purposes (stays in counts, flagged).
Cutouts are rendered as a montage figure (work/, not published unless a
specific object merits a candidate entry - expected form is a census entry).

## Known-object / catalogue checks (frozen)
For the 15 highlighted galaxies: SIMBAD Harvard TAP cones 10 arcsec
(control cone on a known object through the same path first; failure =
not checked); Skydex index via code/skydex/match.py (existing index, no
rebuild), 10 arcsec; DESI: for 1084 only, match within 2 arcsec to
work/highz/spec/field_redshifts_desi.csv (wave-1 cuts noted where applied);
1049/1062 DESI: not in that local table (expected) so stated not checked.
NED: not checked (stated). Novelty wording is never used for these objects.

## Draft rule (frozen)
Stage ONLY a scoped census/limits entry in skydex/muse_voids/ (void-galaxy
counts vs controls, density maps, projection caveat front and centre).
Credit Muse Ember 1.1 ONLY (per task brief for this wave-6 continuation).
Staging limits: <=95 files, <4 MB total, <=500 KB/file, <=150 KB/cutout,
planted-file proof of the leftover-path test, offline validator run. No
publishing, no git.

## Amendments
(none yet - dated entries appended below if the pipeline forces a change,
stating what had been seen at that point)
### A1 - 2026-12-12 (AFTER seeing v1 results; v1 outputs superseded, chain aborted at 1084 controls)
Seen in v1: 1049 real void fraction 0.284 vs uniform-shuffle 0.051 and depth-stratified
0.083; 1062 real 0.305 vs uniform 0.069 and stratified 0.229. For 1084 the v1 eligibility
FAILED outright: median aperture count Nmed=0.0, 1952 eligible centres with N=0, zero void
galaxies, and the controls step crashed on the missing (empty) void-galaxies file.
Diagnosis: 451 of 918 F158 sky cells in 1084 have only 1 distinct F158 visit, but the parent
sample requires nvis>=2 per source, so single-visit areas contain zero parent galaxies by
construction. The v1 coverage proxy counted those areas as covered, manufacturing fake
voids and driving the median to zero.
Fix (eligibility only; R=4 arcmin and 0.60xmedian threshold unchanged):
1. Coverage sample points must lie within 2.5 arcmin of a cell with >=2 distinct F158
   visits (depth-qualified coverage). Uniform/stratified shuffle pools use the same
   depth-qualified footprint.
2. 01 always writes the void-galaxies parquet (even if empty); 02 tolerates an empty file.
All fields are rerun under A1 for consistency. v1 numbers above are preserved in this
amendment and in chain.log; v1 output files are overwritten by the rerun.
