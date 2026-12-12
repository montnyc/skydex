# muse_triplets frozen rules — written 2026-12-12 20:14 UTC, BEFORE any triplet counting

## Novelty check (done before these rules were frozen; no triplet was counted before this file)
- Skydex index at work/skydex_index (VERSION: skydex commit 1c822697b48f
  2026-12-12T19:47:59Z; findings.csv 639 entries). Grep of findings.csv for
  triplet / compact-group / galaxy-pair / photoz / compact: the only PFAC
  (program 1084) entries are
  `roman-commissioning-pfac-photoz-validation-limits` (PR 756, wave-3 photo-z)
  and `roman-commissioning-pfac-galaxy-pair-search-limits` (PR 819, wave-5
  pairs). No entry covers compact galaxy triplets or a compact group in PFAC.
  A "calcium triplet" hit (CD-32 1567, hot subdwarf) and Gaia compact-object
  triple/binaries are unrelated. README.md Skydex table and progress-muse.md
  (wave-5 galaxypairs entry PR 819; wave-3 photoz entry PR 756) likewise show
  pairs and photo-z only; progress-muse.md wave-7 launch note defines this
  triplet search as the 3-galaxy extension of PR 819.
- Conclusion: distinct scope is COMPACT TRIPLETS (3 galaxies) in PFAC 1084,
  extending PR 819 pairs (395 pairs vs randomised-z 396.4 +/- 1.4, no excess).
  Not a duplicate. Wave-1 clusters (PR 700, overdensity/red-sequence, no
  photo-z triplet definition) and wave-2 mergers (PR 741, morphology ranked,
  no photo-z cut) are neighbouring but distinct; overlaps with their draft
  tables are flagged, not re-claimed (see catalogue checks).

## Boundary
- This is a statistical census of projected compact triplets whose wave-3
  photo-z values agree, PFAC program 1084 only, validated z<0.5 range only.
- No spectroscopic confirmation is claimed for any triplet. Wording is always
  "photo-z-consistent compact triplet candidate" / "projected triplet".
- Chance triplets built from clustered pairs are the expected background.
  The randomised-z control (C1) MUST preserve positions/clustering exactly
  (same spatial triangle list, permuted z) — a displaced/random-position
  control alone would destroy clustering and manufacture a fake excess.
  C1 is therefore the primary null; displaced controls (C2a) are reported
  only to show the clustering contribution, as in PR 819.

## What had been seen before this file was frozen
- AGENTS_COMMON.md entirely (newest sections win: 1 computing worker for this
  brief, load gate start <27, nothing at >=32; Muse Ember 1.1-only credit per
  task brief), progress-muse.md entirely (esp. wave-5 galaxypairs PR 819:
  P21 395 vs 396.4 +/- 1.4, displaced 198.6; wave-3 photoz PR 756), README.md
  Skydex table.
- work/muse_galaxypairs/RULES.md, HANDOFF.md, summary.txt, pair_summary.json
  and code/muse_galaxypairs/*.py; work/muse_photoz/HANDOFF.md, fit_summary.json,
  cutflow_*.csv, metrics.csv (read-only). No triplet, triangle or
  3-member system was counted, listed or ranked before this file was written.
  PR 819 system_verdicts.csv was read only to know that multi-member pair
  systems exist (e.g. a 3-member system at sysidx 7); no triple was extracted
  from it for candidate selection here — triplets are enumerated de novo
  from the photo-z table by script 02 under the rules below.

## Input photo-z table (reuse read-only, verify first)
- Wave-3 products work/muse_photoz/sample.parquet and sample_photoz.parquet
  (54,088 rows), built by code/muse_photoz/01_build.py + 02_fit.py from
  work/highz/master/1084_{0..3}.parquet and DESI field redshifts. Held-out
  test (61 DESI, 0.05<z<0.5): bias +0.033, NMAD 0.086, slope 0.24, corr 0.50,
  catastrophic 1/61; permuted-z NMAD 0.094. z_phot spans only 0.067-0.463
  (kNN mean over training neighbours z 0.061-0.495) — in-range z_phot does
  NOT prove true z in range for faint sources. Code is copied/adapted from
  muse_galaxypairs into code/muse_triplets/; other agents' files are never
  edited and wave-3 scripts are not rerun.

## Sample tiers — frozen (identical to PR 819)
Reuse wave-3 sample S definition exactly (54,088). For triplet counting:
- Primary P21: z_phot in [0.06,0.49] AND m_f158 <= 21.0 AND ncol >= 3 AND
  NOT is_outlier (PR 819 P21 N=2,431 raw rows).
- Secondary P22: same but m_f158 <= 22.0 (PR 819 raw N=7,722), labelled
  magnitude-extrapolated, never sufficient alone for a candidate claim.
- Full S is NOT triplet-counted (unvalidated for pair/triplet-z matching;
  PR 819 S pair counts stand as completeness only).

## Duplicate detections — frozen handling (before any triplet counting)
PR 819 found duplicate detections of the same sky source in overlapping cell
families (168 P21 pairs <0.5 arcsec). Raw pair counts share the same list
between real and controls, so PR 819's excess test is unaffected, but a raw
triplet census would manufacture fake triplets from (duplicate, duplicate,
neighbour). Therefore, for THIS search only:
- Within each tier, connected components of the graph with edges
  theta < 0.5 arcsec are collapsed to ONE representative (smallest sid;
  its catalogue row is used). Deduplicated tier sizes D21/D22 are reported.
- All triplet counting, controls and pixel ranking use the deduplicated
  catalogue. This change shrinks absolute counts relative to PR 819 raw
  pairs and is stated in every table/draft. Pair-count comparison to PR 819
  is qualitative (same tiers/definitions on the deduped list).

## Triplet definition — frozen
Cosmology flat LambdaCDM H0=70, Om0=0.3 (astropy, as PR 819; DA(z) by
interpolation on a 0-0.6 grid in controls, validated against astropy).
Angular separation exact: 3600*hypot(dRA*cos(dec_j), dDec).

Spatial triangle universe: unordered triples {a<b<c} of deduplicated members
with ALL THREE pairwise theta < 40 arcsec (a 3-clique of the <40 arcsec
spatial graph). Triangles with min pairwise theta < 1.5 arcsec are excluded
from primary/grid (segmentation/blend risk) but counted in a diagnostic
[0.5,1.5) min-theta bin.

Primary compact triplet (headline definition): a spatial triangle in which
EVERY one of the 3 pairwise edges independently satisfies the PR 819
primary pair definition:
  1.5 <= theta_pair <= 20 arcsec, r_proj(pair, z_mean_pair) <= 100 kpc,
  |z_i - z_j| <= 2*U_pair, U_pair = 0.086*(1+z_mean_pair).
Equivalently max pairwise theta <=20", max pairwise r_proj (at pair means)
<=100 kpc, and max-min z <= ~2U at the triplet mean. The dz tolerance is
PR 819's: held-out NMAD 0.086, difference of two estimates scatter
sqrt(2)*0.086, so 2U ~ 1.8 sigma of a pair difference. For a triplet the
range of 3 estimates is wider under chance — that is exactly what the
randomised-z control measures, so no tighter ad-hoc cut is invented here.

Complete frozen census grid (all cells reported; P21 headline, P22 secondary):
- max_theta bins (arcsec): [1.5,5), [5,10), [10,20), [20,40)
- dz_range/U_t bins, U_t=0.086*(1+z_tmean), dz_range=max(z)-min(z): [0,1),[1,2),[2,4)
- z_tmean bins: [0.06,0.20), [0.20,0.35), [0.35,0.49]
  (36 cells; min_theta>=1.5 triangles only)
- Isolation sub-flag (reported, NOT a primary gate): isolated = no other
  deduplicated tier member within 40 arcsec of the triplet centroid
  (tangent plane). Isolated primary counts are reported real vs C1.
A "triplet system" for reporting is a distinct unordered primary triple;
larger cliques contribute multiple triples (counted as triples; the number
of connected primary-graph components of size>=3 containing >=1 triangle
is also reported).

## Controls — frozen (built before any excess is looked at; reported per cut)
C1 Randomised-z (PRIMARY null): permute z_phot among deduplicated tier
  members (positions fixed), 200 permutations (RandomState(20261212) base,
  same seed family as PR 819), recompute primary + grid counts from the
  SAME spatial triangle list and SAME pairwise thetas each time. Preserves
  clustering and the z_phot marginal exactly; destroys position-z correlation.
  This is the only control that can distinguish physical triplets from
  chance triplets assembled from clustered pairs with concentrated z_phot.
C2a Displaced positions: each position displaced by exactly 300 arcsec in a
  uniformly random direction (RandomState(20261214), 20 realisations, as
  PR 819 A1), z unchanged, spatial triangles + primary recounted de novo.
  Destroys <300 arcsec clustering too, so real >> C2a is expected from
  ordinary clustering alone and is NOT evidence of physical triplets.
C3 Photo-z scatter propagation: perturb each z_phot by Gaussian(0,0.086)
  (and a 0.093 run, the m<=21 bin NMAD), clip [0.0,0.6], 200 realisations
  (RandomState(20261213)), recount primary from the same spatial triangles.
  Propagates the stated photo-z errors into the chance-triplet rate; if the
  C3 spread is comparable to any real-C1 difference, no excess is robust.

## Frozen excess criterion and trial honesty
- Primary (P21 deduped primary triples): "significant excess" only if
  real > C1_mean + 3*C1_sd (200 perms) AND real > max(C2a counts).
  Excess and approx. 95% upper bound reported as in PR 819:
  max(0,excess) + 1.645*sqrt(max(real,1)+C1_sd^2).
- Any single grid cell (36 cells in P21) claimed only at >=3.5 sigma vs C1
  (approx. Bonferroni); 3-3.5 sigma reported as hints only.
- If no significant primary excess: scoped limits outcome. Pixel-passed
  triples may be listed as projected photo-z-consistent triples at the
  chance rate, never as claimed physical triplets (PR 819 precedent).

## Pixel verification — frozen (L3 cutouts, range-read, deleted after stamps)
Ranked subset frozen now: distinct P21 primary triples sorted by
(max_theta asc, dz_range/U_t asc, sids); pixel-check ALL if <=40, else the
top 40 and state the truncation (counting grid unaffected). Secondary P22
triples are not pixel-checked for claims (labelled extrapolated).
Per member: own-cell F158 stamp quant (peak offset in 7x7 px, r=5px aperture
S/N vs annulus, finite fraction) as PR 819; panel per triple on the first
member's cell (F158 + F106) covering same-cell members (cross-cell members
quant-checked in their own cell, noted in the panel).
Verdicts (visual class recorded after viewing stamps, stated as such):
- PASS-TRIPLE: 3 distinct galaxy centres, each within 3 px of catalogue
  position, each aperture S/N>=5, visually 3 separate extended sources.
- FAIL-SPLIT: any member is a knot/split of another / one envelope.
- FAIL-ARTEFACT: saturated star/spike, cell edge, streak, or no centred source.
- AMBIGUOUS: anything else (never claimed).
- Colour flag: max pairwise |Delta(m129-m158)| or |Delta(m106-m129)| > 0.5 mag
  flags COLOUR-DISSIMILAR (still pixel-passable; argues against common z).
Latent test: catalogue search, latent-image test N/A as a claim basis —
members are multi-visit linked catalogue sources; per member ncov_f158 /
single_visit recorded, NOT_APPLICABLE (ncov>=2) / NOT_CHECKED (single-visit)
stated per row as PR 819. No claim rests on a single exposure. (No
single-date/single-visit discovery claim is made in this search.)

## Catalogue checks — frozen (pixel-checked triples' unique members)
- SIMBAD cone 10 arcsec per member via Harvard TAP (control NGC 6543 must
  return rows first; generic UA; <=4 concurrent; date recorded). Failure =
  "not checked" with reason. Known-group hits: SIMBAD otype ClG/CGG/group
  or a named compact-group catalogue id within 10" of >=1 member flags the
  triple KNOWN-GROUP-SUSPECT; such triples are not claimed as new.
- Skydex index: existing work/skydex_index (no rebuild needed; version
  recorded above) via code/skydex/match.py cones (10") on member positions.
- muse_mergers dedupe: match members/centroids vs
  work/muse_mergers/classifications.csv (prog==1084) and clear.csv, 10 arcsec.
- PR 819 overlap flag: members appearing in work/muse_galaxypairs/
  system_verdicts.csv (40 pixel-checked pair systems) flagged OVERLAP-PR819
  (informational; a triplet containing a PR 819 system is expected — all
  primary triples contain primary pairs by construction).
- NED/VizieR: not checked unless SIMBAD path fails and is recorded as such.

## Draft decision — frozen
- Candidates entry ONLY if: primary excess significant (above) AND >=1 P21
  primary triple passes pixel PASS-TRIPLE, is not KNOWN-GROUP-SUSPECT, not
  OVERLAP-MERGERS, and has no SIMBAD known-group identification. Frame as
  "photo-z-consistent compact triplet candidates (no spectroscopic
  confirmation)".
- Otherwise: scoped limits entry (search/limits title), real vs C1/C2a/C3
  counts at every cut, grid, pixel verdict summary.
- Staging: fail if >95 files or >=4 MB, any file >500 KB, any image >150 KB,
  short_description >120 chars, or leftover local path/account string;
  leftover test `if grep ...; then exit 1; fi` proven with a planted bad
  file in a scratch dry-run; offline validator in the scratch copy.
- Credit: Muse Ember 1.1 ONLY (task brief; no other AI attribution anywhere).
- No git/PRs/submissions/publishing by this agent.

## Amendments (dated; none before first triplet count)
- (none at freeze time)
- 2026-12-12 A1 (after counting, before final verdicts; no cut changed):
  several ranked triples have a member outside the 150-px-capped panel
  (panel half-width cap, cross-cell members, or near a cell edge), so the
  member's cross falls in the white margin or is omitted from the panel.
  Own-cell 71-px zoom stamps (03b_zoom.py) are rendered for every such
  member and viewed before verdicts; the frozen quant criteria
  (offset<=3 px, SNR>=5) and verdict definitions are unchanged. Triples
  whose member fails offset<=3 px in their own stamp remain AMBIGUOUS
  regardless of the zoom.
