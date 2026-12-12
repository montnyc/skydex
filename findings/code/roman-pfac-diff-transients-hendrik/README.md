# roman-pfac-diff-transients-hendrik — reproduction notes

Search: generalised difference imaging of public NASA Roman WFI Level-2 `*_cal.asdf` exposures of programme 1084 (PFAC deep field),
filters F087/F106/F129/F184 in full plus 11 F158 slots around known transients (recovery test), 2026-10-01 to 2026-12-07.

Pipeline order (`pipeline/`):
1. `build_slots.py` – groups overlapping exposures of one filter into "slots" (anchor exposure + all overlapping exposures of other epochs).
2. `diffpipe2.py` (uses `diffpipe.py`) – per slot: background, WCS refinement on stars, flux scaling, reference = median of exposures more than 3 d away,
   difference, matched filter, |S/N| >= 5 detections. Fake point sources (20.5–26.5 mag) are injected into the raw target exposures *before* alignment.
   A control run differences same-filter epochs close in time.
3. `mf_group.py` (+ `pixid.py`) – shape cuts calibrated on the injected sources, clustering per (date, sign), >= 2 independent exposures
   (different detector or boresight > 3"), consistency (no covering exposure of the same date/filter may miss a strong source), completeness.
4. `mf_select.py` (+ `starcut.py`) – n_missing = 0, >= 2 pixel positions, |S/N| >= 8, Gaia bright-star exclusion, "new or vanished" selection.
5. `mf_lc.py`, `mf_vet.py` – forced photometry (r = 3 px aperture, local annulus background, µJy) in every covering exposure; consistency verdicts.
6. `stamp_metrics.py` – concentration and background-gradient metrics against diffraction spikes, halos and ghosts; then visual inspection.
7. `skydex_check.py` – Skydex coordinate/ID cross-match (main + PR heads).

Files: `lightcurves.csv` (per object, date and filter: mean of good exposures, error, AB or 3σ limit), `catalog.csv`, `plot_points.json`
(rebuilt offline by `build_tables.py`), `stats/stats_1084.json` (completeness from injection, cluster counts),
`stats/vet_1084_fullfilter.txt`, `known_checks/` (TNS log with canary SN 2011fe, Skydex cross-match, known PFAC transients used for recovery).

Units: 1 MJy/sr × (0.11″)² ≈ 0.2844 µJy; AB = 23.9 − 2.5 log10(µJy). No aperture correction (r = 0.33″ captures roughly 65–75 % of a point source; magnitudes are
systematically ~0.3–0.5 mag too faint, cf. AT 2026amvp: our F106 24.54 vs TNS 23.98). Fluxes include any light of an underlying source.
Data are downloaded by HTTPS range request from `https://stpubdata.s3.amazonaws.com/`; no raw data are included here.
