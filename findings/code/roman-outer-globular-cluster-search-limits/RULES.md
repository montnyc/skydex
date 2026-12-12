# muse_gc_outer RULES - frozen 2026-12-12 (before any outer-region GC counts in this search)

Outer globular-cluster (GC) excess at 35-250 kpc around the four wave-2
muse_gc targets, beyond the parent aperture. Parent (read-only audit,
work/muse_gc/RULES.md + HANDOFF.md + results/summary_all.csv + limits.csv,
2026-12-12): primary aperture 2-35 kpc, bins 2-5/5-10/10-20/20-35 kpc,
0-2 kpc reported separately and never used for a pass; Background A was the
50-90 kpc annulus (now inside the outer signal region, so it cannot serve
as background here); Background B offset centres for the 2-35 kpc aperture;
Controls C (colour permutation diagnostic) and D (magnitude sidebands).
Parent sample build radius: max(90-kpc angle, 55 arcmin), capped at
75 arcmin. For NGC 1433 that is 55 arcmin = 144 kpc, i.e. the parent
matched sample does NOT reach 250 kpc; the other three targets reach
250 kpc inside 55 arcmin. This search therefore rebuilds/extended matched
samples with the identical builder logic and cuts (code copied from
code/muse_gc/01_build_sample.py, build radius changed only, see section 4).
No outer-region (r >= 35 kpc) GC-box count for this search had been
computed or inspected when this file was frozen; the parent 50-90 kpc
annulus aggregate counts were already published in the parent summary and
are cited only as the parent boundary, not as outer results.

Skydex index check (match.py as-is, no rebuild; index at
work/skydex_index/, checked 2026-12-12 before counting): no outer-GC
entry for these targets; the parent entry
roman-globular-cluster-search-limits (PR 739) is the inner-aperture search
this extends. Folders only: code/muse_gc_outer/, work/muse_gc_outer/,
skydex/muse_gc_outer/. No git/PRs/submissions; read-only public queries.

## 1. Targets, distances, magnitude windows (identical to parent)

| target | prog | ra, dec (J2000) | dist Mpc (method, parent host table) | M_B | DM | GCLF peak F158 | primary window |
|---|---|---|---|---|---|---|---|
| NGC 1433 | 1089 | 55.506354, -47.222014 | 9.04 (NED-D) | -19.06 | 29.78 | 21.28 | 19.78-22.78 |
| NGC 3213 | 1020 | 155.322197, 19.651721 | 21.984 (CF3-Z) | -17.73 | 31.71 | 23.21 | 21.71-24.71 |
| NGC 7145 | 1020 | 328.334196, -47.882563 | 23.60 (NED-D) | -20.04 | 31.86 | 23.36 | 21.86-24.86 |
| PGC 028923 | 1049 | 150.043203, 2.155949 | 27.79 (CF3-Z) | -17.59 | 32.22 | 23.72 | 22.22-25.22 |

Peak = DM + M_F158,peak(-8.5); primary window peak +-1.5 mag (GCLF fraction
0.789 for sigma=1.2 mag), exactly as parent. Distances/identity caveats
inherited unchanged: PGC 028923 is CF3-Z only with no SIMBAD name
confirmation in the parent check; +-10% distance error shifts the window
by +-0.21 mag (parent section 1). NOTE: NGC 1433 here is the 1089 galaxy
at 9.04 Mpc, NOT Abell 3128 (z~0.06, compactgal notes); no cluster
distance is used anywhere in this search.
Visit/filter sets identical to parent section 1 (one set per target:
NGC1433 1089 epoch 05033; NGC3213 1020 visit 03002; NGC7145 1020 visits
05017/05018/05037/05038/05057/05058/05077; PGC028923 1049 epoch 01001
F062+F158 only).

## 2. Matched point-source sample and GC box (identical to parent)

Family-L cells, 100 px unique-area inset, F158 seeds matched within
0.35 arcsec, aper02 fluxes (AB = 31.4 - 2.5 log10(nJy)). Point-like cuts
UNCHANGED from parent section 2: S/N(aper02) >= 8 F158 and >= 5 F062;
fluxfrac_radius_50 <= 0.22 arcsec F158 and <= 0.20 F062; |sharpness| <= 2.0
F158; ellipticity <= 0.5 F158; is_extended == False F158;
nn_distance >= 0.8 arcsec F158. Image/psf flags recorded, NOT used as cuts.
GC box (primary): 0.7 <= F062-F158 <= 2.8 AND F158 mag in the section-1
primary window. No other cut is added, removed, or re-tuned in this
search; if the extended build calibration contradicts the parent
bright-star loci, a dated amendment is written before outer counts.

## 3. Radial design: signal, background, controls (frozen before counts)

Physical radii at the section-1 distances; arcsec/kpc = 206265/(dist_kpc):
NGC1433 22.82, NGC3213 9.38, NGC7145 8.74, PGC028923 7.42.
- Signal (primary outer aperture): 35-250 kpc, coverage-corrected.
  Sub-bins reported: 35-70, 70-120, 120-180, 180-250 kpc; also the
  combined 35-120 kpc (best-covered core of the outer region).
- Buffer: 250-300 kpc is reported for profile context only; it is in
  neither signal nor background.
- Background A-prime (primary control): 300-450 kpc annulus around the
  same centre, scaled by covered area ratio (section 4). Same-area,
  same-field annulus, as in the parent design but relocated outside the
  signal region.
- Background B-prime (offset centres, secondary): annulus 35-120 kpc
  around offset centres: RNG seed 20261212, displacement 370-600 kpc at
  uniform azimuth from the target, kept only if (a) covered fraction of
  the 35-120 kpc annulus >= 0.8 (section 4 grid) and (b) centre distance
  from target > 370 kpc (so the offset annulus does not overlap the
  target 35-250 kpc signal annulus by construction: 370-120=250);
  max 300 tries, first 12 kept in RNG order. Counts coverage-corrected
  to the full annulus area. If fewer than 8 usable centres, B-prime is
  reported as FAILED for that target (not a pass), exactly as the parent
  reported the NGC 1433 offset failure.
- Control C (diagnostic only, as in parent): 50 colour permutations
  (seed 20261212) of F062-F158 among point sources at r < 450 kpc;
  GC-box count in 35-250 kpc recomputed. Diagnostic only, never a pass.
- Control D (magnitude sidebands): adjacent 1.5-mag windows
  (peak-3.0 to peak-1.5 and peak+1.5 to peak+3.0), same colour/cuts,
  excess in 35-250 kpc vs Background A-prime. Reported per target.
Per-bin and per-aperture errors: Poisson,
sigma^2 = N_in + N_ctrl*(A_in/A_ctrl)^2 (covered areas), as in parent.

## 4. Coverage areas and searched radius (frozen method)

Coverage proxy identical in spirit to parent section 4: a grid point is
covered if >= 2 F158 catalogue sources (all radii in the build) lie
within 20 arcsec. Grid step = max(8 arcsec, 1 kpc angle) so the relative
resolution matches the parent (~1-2 kpc); one grid to the largest needed
radius per target, binned simultaneously. Covered fractions are reported
for every signal bin, the 35-250 and 35-120 apertures, and the
300-450 kpc control annulus. The searched radius per target is stated
honestly as the largest bin with covered fraction >= 0.5; bins below
that coverage are still tabulated but flagged low-coverage and excluded
from any pass claim. Extended build radius = 450-kpc angle + 6 arcmin
(no 75-arcmin cap), family-L cells with cached catalogues only;
if the programme footprint/cache does not extend there, the covered
fraction says so.

## 5. Pass/fail (frozen)

A credible OUTER GC system around a target requires ALL of:
(i) 35-250 kpc excess over A-prime >= 5 sigma (Poisson, section 3);
(ii) peak+-1.0 mag excess in 35-250 kpc >= 3 sigma over A-prime;
(iii) B-prime: real coverage-corrected 35-120 kpc count exceeds
      mean + 3 sd of the offset distribution (requires >= 8 offsets;
      otherwise this criterion FAILS as not established).
If any criterion fails, the outcome is a stated limit, not a candidate
list. No individual GC candidate is claimed from counts alone in any
case; individual box members are tabulated for provenance only. If (i)-
(iii) all passed, the top box members by closeness to the GCLF peak
would be pixel-checked in L3 F158/F062 and latent-tested before any
claim (parent section 5 procedure); that branch is not expected and
no pixel claim is made without it.

## 6. Sensitivity and S_N-style limits (frozen formula, parent section 6)

Catalogue-level injection recovery in the +-1.5 mag window is inherited
from the parent (20000 injected/target): NGC1433 0.999, NGC3213 0.993,
NGC7145 0.944, PGC028923 0.702. It measures field completeness of a
catalogued point source; the outer annuli lie on field sky, not on the
bright galaxy body, so the parent inner-galaxy point-cut caveat (losses
inside 2-10 kpc, parent diagnostic: e.g. NGC7145 r50 pass 2.8% inner vs
56.1% annulus) does NOT apply at 35-250 kpc - stated explicitly:
outer limits apply to GCs at 35-250 kpc passing the point cuts as
catalogued in the field, with the inherited point-source completeness
caveats (S/N, r50, sharpness, ellipticity, nn_distance cuts and the
+-0.7 mag GCLF-peak uncertainty, factor ~2 for the far targets).
95% limit per target: N_GC(35-250) < (max(excess,0) + 1.645*sigma_cons)
 / (recovery_window x coverage_35_250 x 0.789), sigma_cons = larger of
Poisson sigma and (if >= 8 offsets) the offset sd scaled to the
35-250 aperture by area ratio sqrt(A_signal/A_B-aperture)... reported
both ways; S_N(35-250) = N x 10^{0.4(M_B+15)} with parent M_B values as
M_V proxy (parent convention, stated). Also reported: the limit inside
the actually covered area only (no coverage extrapolation), and the
35-120 kpc limit. A limit is quoted only with its covered fraction;
if coverage_35_250 < 0.3 the extrapolated limit is flagged as
coverage-dominated and the covered-area limit is the headline.

## 7. Sequence

01_build_outer.py (extended build + calibration prints, no outer counts)
-> 02_analyse_outer.py (all section-3 counts/controls) -> 03_limits_fig.py
(limits table + radial-profile figure) -> draft staging + offline
validator. Amendments appended below with date and reason BEFORE any
count they affect.

Amendments: none at freeze time.
Clarification 2026-12-12 (before any outer count; replaces the sigma_cons
wording in section 6): sigma_cons for the 35-250 kpc limit =
max(Poisson sigma, offset_sd_Bprime * sqrt(A_35_250/A_35_120) in covered
areas) if >= 8 B-prime offsets exist, else the Poisson sigma with the
offset failure stated; for the 35-120 kpc limit sigma_cons =
max(Poisson sigma, offset_sd_Bprime) when available.

## Amendment A1 - 2026-12-12 (coverage-driven, before any valid outer excess)

Trigger (coverage metadata only): the first analyse pass found the
300-450 kpc control annulus essentially uncovered for NGC 1433
(covered fraction 0.000, control count 0) and NGC 3213 (0.003);
the chain was stopped at that point, before any valid A-prime excess
existed (all NGC 1433 A-prime excesses were NaN). Reason: the 1020
targets sit in single/few WFI pointings (field radius about 90 kpc at
their distances), so a 300-450 kpc annulus around the same centre is
largely outside the footprint. This is a geometry fact from the
coverage grid; no excess value informed the choice below.

Fallback control A2 (applied mechanically per target: used as the
primary control iff A-prime covered fraction < 0.10 or control count
< 20; otherwise A-prime remains primary and A2 is reported alongside):
signal = 35-70 kpc bin; control = adjacent 70-120 kpc annulus around
the same centre, scaled by covered area (parent-style adjacent annulus;
contamination caveat: if a real GC halo extends past 70 kpc the A2
control contains some signal, biasing the excess low - stated in the
draft). B-prime fallback for A2 targets: offset centres displaced
140-220 kpc, annulus 35-70 kpc, coverage >= 0.5, seed 20261212, max
150 tries, first 12 kept, >= 8 required for criterion (iii); if fewer,
criterion (iii) fails as not established. Pass thresholds unchanged
(5 sigma primary, 3 sigma peak+-1 mag on the same signal/control pair,
offset mean+3 sd). Limits: fallback headline is the covered-area
35-70 kpc limit (no extrapolation); extrapolated value also tabulated.
Searched radius definition unchanged. The 35-250 kpc / A-prime results
are still reported per target where coverage allows, as a secondary
extent test, with covered fractions stated.
