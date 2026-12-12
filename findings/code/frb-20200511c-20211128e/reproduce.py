#!/usr/bin/env python3
"""Standalone, live-reproducible audit for candidate repeating FRB pair
FRB20200511C + FRB20211128E in CHIME/FRB Catalog 2 (release 20251231).

Fetches live from official public archives:
  1. CHIME/FRB Catalog 2 CSV (assets.chime-frb.ca, SHA-256 verified).
  2. Official CHIME HEALPix localization maps (CANFAR DOI 25.0066:
     FRB20200511C_localization.h5 & FRB20211128E_localization.h5) for exact
     68%/90% areas, 90% overlap, main-lobe vs. grating-lobe probability,
     lobe RA spans, and probability-weighted overlap integral.
  3. Official CHIME dynamic-spectrum HDF5 files (CANFAR DOI 25.0066) for
     beam_number verification (132 vs. 1132).
  4. Live literature & archive checks: arXiv:2601.09399 (Catalog 2),
     arXiv:2605.08410 (Cook et al. 2026), arXiv:2301.08762 (RepCat3),
     export.arxiv.org API, chime-frb.ca/catalogs/repeaters, and HEASARC TAP.

Computes pre-set fixed-DM-window all-DM permutation nulls (50,000 trials,
exact Clopper-Pearson 95% CIs, Gaussian sigma equivalents), local coincidence
rate statistics, Cook-style HEALPix-weighted P_CC sensitivity, blind-scan
chance-pair expectations, known-repeater |dDM| & morphology benchmarks,
monthly rate-outlier & excluded-interval timing checks, and Macquart
mean-relation redshift estimate.

Usage:
  uv run --no-project --with requests --with pandas --with numpy --with scipy \\
      --with astropy --with astropy-healpix --with h5py python -I \\
      findings/code/frb-20200511c-20211128e/reproduce.py
"""
from __future__ import annotations

import hashlib
import io
import itertools
import json
import math
import pathlib
import re
import time
import warnings
import xml.etree.ElementTree as ET
from typing import Any

import astropy.units as u
import h5py
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astropy.io.votable import parse_single_table
from astropy.time import Time
from astropy_healpix import HEALPix
from scipy.stats import beta as beta_dist
from scipy.stats import gaussian_kde, norm

warnings.filterwarnings("ignore")

CATALOG_URL = "https://assets.chime-frb.ca/catalogs/catalog2/releases/20251231/data/chimefrbcat2.csv"
EXPECTED_SHA256 = "5108ada779d279a2547d9f9e73ae25bfdd40d8496d6ba7255ec29c6629057a48"
CANFAR_BASE = "https://www.canfar.net/storage/file/AstroDataCitationDOI/CISTI.CANFAR/25.0066/data"

TARGET_B1 = "FRB20200511C"
TARGET_B2 = "FRB20211128E"
UA = {"User-Agent": "skydex-repro-frb20200511c/2.0"}

SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
OUT_JSON = SCRIPT_DIR / "results.json"


def http_get(url: str, params: dict[str, Any] | None = None, timeout: float = 60.0, retries: int = 3) -> requests.Response:
    last_err: Exception | None = None
    for att in range(retries):
        try:
            r = requests.get(url, params=params, headers=UA, timeout=timeout)
            if r.status_code == 200:
                return r
            if r.status_code in (429, 500, 502, 503, 504) and att + 1 < retries:
                time.sleep(2.0 * (att + 1))
                continue
            r.raise_for_status()
        except Exception as exc:
            last_err = exc
            if att + 1 < retries:
                time.sleep(2.0 * (att + 1))
    raise RuntimeError(f"GET {url} failed after {retries} attempts: {last_err}")


def clopper_pearson_ci95(k: int, n: int) -> tuple[float, float]:
    lo = 0.0 if k == 0 else float(beta_dist.ppf(0.025, k, n - k + 1))
    hi = 1.0 if k == n else float(beta_dist.ppf(0.975, k + 1, n - k))
    return lo, hi


def p_to_sigma(p: float) -> float:
    return float(norm.isf(min(max(p, 1e-15), 0.5)))


def main() -> None:
    print("1/6 Downloading CHIME/FRB Catalog 2 CSV live (SHA-256 verified)...", flush=True)
    raw_csv = http_get(CATALOG_URL, timeout=60.0).content
    csv_sha = hashlib.sha256(raw_csv).hexdigest()
    if csv_sha != EXPECTED_SHA256:
        raise RuntimeError(f"Catalog SHA-256 mismatch: {csv_sha}")
    df = pd.read_csv(io.BytesIO(raw_csv))

    # Deduplicate to 1 row per unique burst (first sub-burst)
    rep = df[df["repeater_name"].notna() & (df["repeater_name"].astype(str).str.strip() != "")]
    rep_b = rep.sort_values(["tns_name", "sub_num"]).groupby("tns_name", as_index=False).first()
    # Highest-DM tagged repeater computed strictly over UNIQUE bursts (tns_name)
    top_rep_dm = rep_b.groupby("repeater_name")["dm_fitb"].agg(["count", "mean"]).sort_values("mean", ascending=False)

    one = df[df["repeater_name"].isna() | (df["repeater_name"].astype(str).str.strip() == "")]
    b_raw = one.sort_values(["tns_name", "sub_num"]).groupby("tns_name", as_index=False).first()
    b_raw = b_raw[b_raw["ra"].notna() & b_raw["dec"].notna() & b_raw["dm_fitb"].notna()].reset_index(drop=True)

    mask_220912 = (
        (b_raw["ra"].sub(347.3).abs() < 1.0)
        & (b_raw["dec"].sub(48.8).abs() < 0.5)
        & (b_raw["dm_fitb"].sub(222.0).abs() < 10.0)
    )
    untagged_220912 = sorted(b_raw.loc[mask_220912, "tns_name"].tolist())
    b = b_raw[~mask_220912].reset_index(drop=True)
    b["bw"] = b["high_freq"] - b["low_freq"]
    b["w_ms"] = b["width_fitb"] * 1e3
    rep_b["bw"] = rep_b["high_freq"] - rep_b["low_freq"]
    rep_b["w_ms"] = rep_b["width_fitb"] * 1e3

    r1 = b[b["tns_name"] == TARGET_B1].iloc[0]
    r2 = b[b["tns_name"] == TARGET_B2].iloc[0]
    c1 = SkyCoord(ra=float(r1["ra"]) * u.deg, dec=float(r1["dec"]) * u.deg)
    c2 = SkyCoord(ra=float(r2["ra"]) * u.deg, dec=float(r2["dec"]) * u.deg)
    sep_deg = float(c1.separation(c2).deg)
    ddm_obs = float(abs(r1["dm_fitb"] - r2["dm_fitb"]))
    ddm_err = float(np.hypot(r1["dm_fitb_err"], r2["dm_fitb_err"]))
    dw_obs = float(abs(r1["w_ms"] - r2["w_ms"]))
    dw_err = float(np.hypot(r1["width_fitb_err"] * 1e3, r2["width_fitb_err"] * 1e3))
    dsp_idx_sig = float(abs(r1["sp_idx"] - r2["sp_idx"]) / np.hypot(r1["sp_idx_err"], r2["sp_idx_err"]))
    dsp_run_sig = float(abs(r1["sp_run"] - r2["sp_run"]) / np.hypot(r1["sp_run_err"], r2["sp_run_err"]))

    # Macquart+2020 mean relation: DM_cosmic ≈ 935 * z (with ~100 pc cm^-3 nominal host/halo budget -> plausible 1.4-2.3)
    mean_dm_exc = 0.5 * (float(r1["dm_exc_ne2001"]) + float(r2["dm_exc_ne2001"]))
    z_macquart_mean = round(mean_dm_exc / 935.0, 2)

    print("2/6 Fetching official CANFAR DOI 25.0066 HEALPix localization & dynamic-spectrum HDF5 files...", flush=True)
    hp = HEALPix(nside=4096, order="nested")
    pixarea = float(hp.pixel_area.to_value(u.deg ** 2))
    loc_maps: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    loc_stats: dict[str, Any] = {}
    beam_numbers: dict[str, int] = {}

    for tname in (TARGET_B1, TARGET_B2):
        # Official HEALPix localization map (~1.6 MB); deduplicate repeated ipix rows in CHIME's sparse HDF5
        raw_loc = http_get(f"{CANFAR_BASE}/localizations/data/{tname}_localization.h5", timeout=90.0).content
        with h5py.File(io.BytesIO(raw_loc), "r") as hf:
            ip_raw = hf["healpix/ipix"][()]
            cl_raw = hf["healpix/CL"][()]
            u_ip, u_idx = np.unique(ip_raw, return_index=True)
            u_cl = cl_raw[u_idx].astype(np.float64)
            lon, _lat = hp.healpix_to_lonlat(u_ip)
            ra_px = lon.to_value(u.deg)
            loc_maps[tname] = (u_ip, u_cl, ra_px)

            area68 = float(np.sum(u_cl < 0.68) * pixarea)
            area90 = float(np.sum(u_cl < 0.90) * pixarea)
            ra_min_90, ra_max_90 = 360.0, 0.0
            for isl in hf["contours/90"]:
                c_xy = hf[f"contours/90/{isl}"][()]
                ra_min_90 = min(ra_min_90, float(c_xy[0].min()))
                ra_max_90 = max(ra_max_90, float(c_xy[0].max()))
            main_ra_lo, main_ra_hi = 19.2, 21.2
            for isl in hf["contours/95"]:
                c_xy = hf[f"contours/95/{isl}"][()]
                if c_xy[0].min() < 20.2 < c_xy[0].max() and (c_xy[0].max() - c_xy[0].min()) < 2.0:
                    main_ra_lo, main_ra_hi = float(c_xy[0].min()), float(c_xy[0].max())

            order = np.argsort(u_cl)
            p_px = np.zeros_like(u_cl, dtype=np.float64)
            p_px[order] = np.clip(np.diff(np.concatenate([[0.0], u_cl[order]])), 0.0, None)
            p_main = float(p_px[(ra_px >= main_ra_lo) & (ra_px <= main_ra_hi)].sum())
            p_tot = float(p_px.sum())

            loc_stats[tname] = {
                "area_68_deg2": round(area68, 2),
                "area_90_deg2": round(area90, 2),
                "ra_90_min_deg": round(ra_min_90, 2),
                "ra_90_max_deg": round(ra_max_90, 2),
                "ra_90_span_ew_deg": round((ra_max_90 - ra_min_90) * math.cos(math.radians(51.15)), 2),
                "main_lobe_prob_pct": round(100.0 * p_main / max(p_tot, 1e-9), 1),
                "grating_lobe_prob_pct": round(100.0 * (1.0 - p_main / max(p_tot, 1e-9)), 1),
            }

        # Official dynamic-spectrum HDF5 (~13 MB) -> read beam_number
        raw_ds = http_get(f"{CANFAR_BASE}/dynamic_spectra/data/{tname}_stokesi_dynamic_spectrum.h5", timeout=120.0).content
        with h5py.File(io.BytesIO(raw_ds), "r") as hds:
            beam_numbers[tname] = int(hds.attrs["beam_number"])

    # Compute exact HEALPix 90% overlap & probability-weighted overlap integral
    def cl_to_prob_dict(ip: np.ndarray, cl: np.ndarray) -> dict[int, float]:
        o = np.argsort(cl)
        p = np.clip(np.diff(np.concatenate([[0.0], cl[o]])), 0.0, None)
        return dict(zip(ip[o].tolist(), p.tolist()))

    ip1, cl1, _ = loc_maps[TARGET_B1]
    ip2, cl2, _ = loc_maps[TARGET_B2]
    sa90, sb90 = set(ip1[cl1 < 0.90].tolist()), set(ip2[cl2 < 0.90].tolist())
    overlap_90_deg2 = float(len(sa90 & sb90) * pixarea)
    pa, pb = cl_to_prob_dict(ip1, cl1), cl_to_prob_dict(ip2, cl2)
    common_px = set(pa) & set(pb)
    overlap_integral_per_deg2 = float(sum(pa[k] * pb[k] for k in common_px) / pixarea)
    effective_area_deg2 = float(1.0 / overlap_integral_per_deg2)

    print("3/6 Running 50,000-trial pre-set fixed-DM-window & blind-scan permutations...", flush=True)
    coords = SkyCoord(ra=b["ra"].to_numpy() * u.deg, dec=b["dec"].to_numpy() * u.deg)
    i1, i2, sep2d, _ = coords.search_around_sky(coords, 0.50 * u.deg)
    keep = i1 < i2
    i1, i2, seps = i1[keep], i2[keep], sep2d[keep].deg
    dms = b["dm_fitb"].to_numpy()
    decs = b["dec"].to_numpy()
    ddms = np.abs(dms[i1] - dms[i2])

    close_pairs = []
    m_close = (seps < 0.35) & (ddms < 1.0)
    for a, c, sp, dd in sorted(zip(i1[m_close], i2[m_close], seps[m_close], ddms[m_close]), key=lambda x: x[3]):
        ra_row, rb_row = b.iloc[a], b.iloc[c]
        close_pairs.append({
            "b1": str(ra_row["tns_name"]), "b2": str(rb_row["tns_name"]),
            "sep_deg": round(float(sp), 4),
            "dm1": round(float(ra_row["dm_fitb"]), 3), "dm2": round(float(rb_row["dm_fitb"]), 3),
            "d_dm": round(float(dd), 3),
            "delay_days": round(float(abs(rb_row["mjd_inf"] - ra_row["mjd_inf"])), 2),
        })

    gl_hits = sorted(df[(df["dec"].sub(51.15).abs() < 2.5) & (df["dm_fitb"].sub(1835.0).abs() < 15.0)]["tns_name"].unique().tolist())

    dm_kde = gaussian_kde(dms, bw_method=0.15)
    f_dm_all = dm_kde(dms)
    rho_all = np.zeros(len(b), dtype=float)
    for k, d0 in enumerate(decs):
        lo, hi = max(-15.0, d0 - 5.0), min(90.0, d0 + 5.0)
        n_s = int(np.sum((decs >= lo) & (decs <= hi)))
        om = 360.0 * (np.sin(np.deg2rad(hi)) - np.sin(np.deg2rad(lo))) * (180.0 / np.pi)
        rho_all[k] = n_s / max(om, 1.0)

    idx_1 = int(b.index[b["tns_name"] == TARGET_B1][0])
    obs_dm_mean = 0.5 * (float(r1["dm_fitb"]) + float(r2["dm_fitb"]))
    obs_f_dm = float(dm_kde(obs_dm_mean)[0])
    peak_f_dm = float(dm_kde(450.0)[0])
    obs_fr = float(obs_f_dm * rho_all[idx_1])
    obs_local_rate = float(obs_fr * ddm_obs)

    m25 = seps <= 0.25
    i1_25, i2_25 = i1[m25], i2[m25]

    N_MC = 50000
    rng = np.random.default_rng(12345)
    fixed_windows = [0.5, 1.0, 2.0, 5.0, 13.0]
    fw_hits = {(W, r): 0 for W in fixed_windows for r in (0.25, 0.50)}
    cnt_any_r25 = 0
    cnt_any_r50 = 0
    cnt_lcr_r25 = 0
    cnt_lcr_r50 = 0
    blind_counts = np.zeros(N_MC, dtype=np.int32)
    m_blind_sep = seps < 0.35

    for t_i in range(N_MC):
        perm = rng.permutation(len(b))
        dp = dms[perm]
        fp = f_dm_all[perm]
        dd50 = np.abs(dp[i1] - dp[i2])
        fr50 = 0.5 * (fp[i1] + fp[i2]) * rho_all[i1]
        blind_counts[t_i] = int(np.sum(m_blind_sep & (dd50 < 1.0)))

        dd25 = dd50[m25]
        fr25 = fr50[m25]
        if np.any(dd25 <= ddm_obs):
            cnt_any_r25 += 1
        if np.any(dd50 <= ddm_obs):
            cnt_any_r50 += 1
        if np.any(fr25 * dd25 <= obs_local_rate):
            cnt_lcr_r25 += 1
        if np.any(fr50 * dd50 <= obs_local_rate):
            cnt_lcr_r50 += 1
        for W in fixed_windows:
            if np.any((dd25 <= W) & (fr25 <= obs_fr)):
                fw_hits[(W, 0.25)] += 1
            if np.any((dd50 <= W) & (fr50 <= obs_fr)):
                fw_hits[(W, 0.50)] += 1

    def mc_rec(k: int) -> dict[str, Any]:
        p_val = (k + 1) / (N_MC + 1)
        lo, hi = clopper_pearson_ci95(k, N_MC)
        return {
            "hits": k, "n_trials": N_MC,
            "p_global": round(p_val, 6),
            "ci95": [round(lo, 6), round(hi, 6)],
            "sigma_equiv": round(p_to_sigma(p_val), 2),
        }

    fixed_window_table = [
        {"dm_window": W, "r_deg": r, **mc_rec(fw_hits[(W, r)])}
        for W in fixed_windows for r in (0.25, 0.50)
    ]

    # Cook-style HEALPix-weighted local P_CC grid across ALL unique Catalog 2 sources (one-offs + 1 per repeater)
    src_rep = rep_b.groupby("repeater_name").agg(dec=("dec", "median"), dm=("dm_fitb", "median")).reset_index()
    all_dec = np.concatenate([decs, src_rep["dec"].to_numpy()])
    all_dm = np.concatenate([dms, src_rep["dm"].to_numpy()])
    om_10 = float(360.0 * (np.sin(np.deg2rad(56.15)) - np.sin(np.deg2rad(46.15))) * (180.0 / np.pi))
    rho51 = float(np.sum((all_dec >= 46.15) & (all_dec <= 56.15)) / om_10)
    fdm_1835 = float(np.sum(np.abs(all_dm - 1834.95) <= 200.0) / len(all_dm) / 400.0)

    cook_healpix_grid = []
    for label, dm_half in [
        ("pm_0.177_observed", ddm_obs),
        ("pm_0.50", 0.50),
        ("pm_2.32_90pct_hiDM_reps", 2.32),
        ("pm_4.45_90pct_all_reps", 4.45),
        ("pm_13.0_cook_dbscan", 13.0),
    ]:
        # Using exact HEALPix effective overlap area A_eff = 1 / overlap_integral_per_deg2
        lam = float(rho51 * effective_area_deg2 * fdm_1835 * (2.0 * dm_half))
        p_cc = float(1.0 - math.exp(-lam))
        cook_healpix_grid.append({
            "window": label, "dm_half_width": round(dm_half, 3),
            "p_cc_single": round(p_cc, 8),
            "p_cc_x3641": round(p_cc * 3641.0, 3),
            "p_fwer_3641": round(float(1.0 - (1.0 - p_cc) ** 3641), 4),
        })

    print("4/6 Computing known-repeater |dDM|/morphology benchmarks & Catalog 2 temporal/threshold audits...", flush=True)
    # Known-repeater pairwise |dDM| and |dDM|/sigma
    rep_ddm, rep_ddm_sig, rep_morph_pairs = [], [], []
    per_rep_morph = []
    for _, grp in rep_b.groupby("repeater_name"):
        if len(grp) < 2:
            continue
        loc_m = []
        for (_, gx), (_, gy) in itertools.combinations(grp.iterrows(), 2):
            dd_r = abs(float(gx["dm_fitb"] - gy["dm_fitb"]))
            se_r = math.hypot(float(gx["dm_fitb_err"]), float(gy["dm_fitb_err"]))
            rep_ddm.append(dd_r)
            if se_r > 0:
                rep_ddm_sig.append(dd_r / se_r)
            ok_m = abs(float(gx["peak_freq"] - gy["peak_freq"])) <= 20.0 and abs(float(gx["w_ms"] - gy["w_ms"])) <= 0.30
            rep_morph_pairs.append(ok_m)
            loc_m.append(ok_m)
        per_rep_morph.append(float(np.mean(loc_m)))

    # scat_time == 0 default rate at SNR 12-15
    snr_12_15 = b[(b["snr_fitb"] >= 12.0) & (b["snr_fitb"] <= 15.0)]
    scat0_frac_snr12_15 = float((snr_12_15["scat_time"] == 0.0).mean())

    # High-DM (DM >= 1650) chance morphology pair rate (without scat_time == 0)
    hi = b[b["dm_fitb"] >= 1650.0].copy()
    ia, ib = np.triu_indices(len(hi), k=1)
    p_hi, w_hi = hi["peak_freq"].to_numpy(), hi["w_ms"].to_numpy()
    chance_pfw = float(np.mean((np.abs(p_hi[ia] - p_hi[ib]) <= 20.0) & (np.abs(w_hi[ia] - w_hi[ib]) <= 0.30)))

    # Monthly burst-rate audit on clean one-offs (specifically 2021-11 around FRB20211128E) + excluded-interval proximity
    b_ym = [str(Time(float(m), format="mjd", scale="utc").iso)[:7] for m in b["mjd_400"].fillna(b["mjd_inf"])]
    ym_counts = pd.Series(b_ym).value_counts()
    nov2021_n = int(ym_counts.get("2021-11", 0))
    med_month_n = float(ym_counts.median())
    u_all = df[df["sub_num"] == 0].copy()
    excl_mjds = np.sort(u_all[u_all["excluded_flag"] == 1]["mjd_400"].dropna().to_numpy())
    after_b2 = excl_mjds[excl_mjds >= float(r2["mjd_400"])]
    days_to_excl_after_b2 = round(float(after_b2[0] - float(r2["mjd_400"])), 2) if len(after_b2) else None

    print("5/6 Checking how many Cook+2026 Gold repeaters are untagged in chimefrbcat2.csv...", flush=True)
    ext: dict[str, Any] = {}
    cook_untagged_n = None
    for key, url in [
        ("chime_cat2_2601_09399", "https://arxiv.org/html/2601.09399"),
        ("cook2026_2605_08410", "https://arxiv.org/html/2605.08410"),
        ("repcat3_2301_08762", "https://arxiv.org/html/2301.08762"),
    ]:
        rt = http_get(url, timeout=40.0).text
        ext[key] = {
            "target_b1_hits": len(re.findall(r"20200511C", rt, re.I)),
            "target_b2_hits": len(re.findall(r"20211128E", rt, re.I)),
            "control_20200220E_hits": len(re.findall(r"20200220E", rt, re.I)),
        }
        if key == "cook2026_2605_08410":
            # Extract Table 1 gold repeater names and check how many lack repeater_name in chimefrbcat2.csv
            txt_c = " ".join(re.sub(r"<[^>]+>", " ", rt).split())
            t1_i = txt_c.find("Table 1: Properties of New Repeating Sources")
            t2_i = txt_c.find("Table 2:", t1_i) if t1_i > 0 else -1
            if t1_i > 0 and t2_i > t1_i:
                gold_names = sorted(set(re.findall(r"FRB\s*20\d{6}[A-Z]+", txt_c[t1_i:t2_i])))
                gold_norm = [g.replace(" ", "") for g in gold_names]
                tagged_set = set(rep["repeater_name"].astype(str).str.strip().tolist())
                in_cat2 = [g for g in gold_norm if g in set(df["tns_name"].astype(str).tolist())]
                untagged_gold = [g for g in in_cat2 if g not in tagged_set]
                cook_untagged_n = len(untagged_gold)
                ext["cook2026_gold_untagged_in_cat2"] = {"count": cook_untagged_n, "names": untagged_gold}

    for term, k in [("20200511C", "arxiv_api_20200511C"), ("20211128E", "arxiv_api_20211128E")]:
        ra_x = http_get("https://export.arxiv.org/api/query", params={"search_query": f'all:"{term}"', "max_results": 5}, timeout=25.0)
        ext[k] = len(ET.fromstring(ra_x.text).findall("{http://www.w3.org/2005/Atom}entry"))

    rc = http_get("https://www.chime-frb.ca/catalogs/repeaters", timeout=20.0).text
    ext["chime_repeaters_page"] = {"20200511C": ("20200511C" in rc), "20211128E": ("20211128E" in rc)}

    print("6/6 Running HEASARC TAP checks (ATNF, Planck PSZ2, MCXC, Abell)...", flush=True)
    heasarc_out = {}
    for tbl, rad in [("atnfpulsar", 2.5), ("plancksz2", 2.5), ("mcxc", 2.5), ("abell", 2.5)]:
        rh = http_get(
            "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync",
            params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "votable",
                    "QUERY": f"SELECT TOP 10 * FROM {tbl} WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', 20.185, 51.149, {rad}))"},
            timeout=30.0,
        )
        heasarc_out[tbl] = int(len(parse_single_table(io.BytesIO(rh.content)).to_table()))
    ext["heasarc_2p5deg"] = heasarc_out

    # Viewer scatter points (DM >= 1400; x_max will cover max DM cleanly!)
    one_hi14 = b[b["dm_fitb"] >= 1400.0]
    one_hi14_other = one_hi14[~one_hi14["tns_name"].isin([TARGET_B1, TARGET_B2])]
    rep_hi14 = rep_b[rep_b["dm_fitb"] >= 1400.0]
    max_plotted_dm = float(max(one_hi14["dm_fitb"].max(), rep_hi14["dm_fitb"].max()))

    mid_ra = round(0.5 * (float(r1["ra"]) + float(r2["ra"])), 4)
    mid_dec = round(0.5 * (float(r1["dec"]) + float(r2["dec"])), 4)

    results = {
        "catalog": {
            "url": CATALOG_URL,
            "sha256": csv_sha,
            "n_subburst_rows": int(len(df)),
            "n_unique_bursts": int(df["tns_name"].nunique()),
            "n_tagged_repeater_sources": int(rep_b["repeater_name"].nunique()),
            "n_tagged_repeater_bursts": int(len(rep_b)),
            "n_clean_oneoffs": int(len(b)),
            "untagged_FRB20220912A_excluded": untagged_220912,
            "highest_dm_tagged_repeater": {
                "name": str(top_rep_dm.index[0]),
                "mean_dm_unique_bursts": round(float(top_rep_dm["mean"].iloc[0]), 2),
                "n_unique_bursts": int(top_rep_dm["count"].iloc[0]),
            },
        },
        "pair": {
            "coords_main_lobe_midpoint": {"ra_deg": mid_ra, "dec_deg": mid_dec},
            "b1": {
                "tns_name": TARGET_B1, "event_id": int(r1["event_id"]), "beam_number": beam_numbers[TARGET_B1],
                "mjd_inf": round(float(r1["mjd_inf"]), 6), "utc_date": str(Time(float(r1["mjd_inf"]), format="mjd", scale="utc").iso)[:10],
                "ra": round(float(r1["ra"]), 4), "ra_err": round(float(r1["ra_err"]), 3),
                "dec": round(float(r1["dec"]), 4), "dec_err": round(float(r1["dec_err"]), 3),
                "gl": round(float(r1["gl"]), 2), "gb": round(float(r1["gb"]), 1),
                "dm_fitb": round(float(r1["dm_fitb"]), 3), "dm_fitb_err": round(float(r1["dm_fitb_err"]), 3),
                "dm_exc_ne2001": round(float(r1["dm_exc_ne2001"]), 2), "dm_exc_ymw16": round(float(r1["dm_exc_ymw16"]), 2),
                "width_ms": round(float(r1["w_ms"]), 4), "width_err_ms": round(float(r1["width_fitb_err"] * 1e3), 4),
                "scat_ms": round(float(r1["scat_time"] * 1e3), 3),
                "low_freq": round(float(r1["low_freq"]), 1), "high_freq": round(float(r1["high_freq"]), 1),
                "peak_freq": round(float(r1["peak_freq"]), 1), "bw_mhz": round(float(r1["bw"]), 1),
                "sp_idx": round(float(r1["sp_idx"]), 1), "sp_idx_err": round(float(r1["sp_idx_err"]), 1),
                "sp_run": round(float(r1["sp_run"]), 1), "sp_run_err": round(float(r1["sp_run_err"]), 1),
                "bonsai_snr": round(float(r1["bonsai_snr"]), 2), "snr_fitb": round(float(r1["snr_fitb"]), 2),
                "fluence_jy_ms": round(float(r1["fluence"]), 2), "fluence_err": round(float(r1["fluence_err"]), 2),
                "fluence_snr": round(float(r1["fluence"] / r1["fluence_err"]), 1),
                "flags_all_zero": bool(r1["intrachan_flag"] == 0 and r1["excluded_flag"] == 0 and r1["sidelobe_flag"] == 0),
            },
            "b2": {
                "tns_name": TARGET_B2, "event_id": int(r2["event_id"]), "beam_number": beam_numbers[TARGET_B2],
                "mjd_inf": round(float(r2["mjd_inf"]), 6), "utc_date": str(Time(float(r2["mjd_inf"]), format="mjd", scale="utc").iso)[:10],
                "ra": round(float(r2["ra"]), 4), "ra_err": round(float(r2["ra_err"]), 3),
                "dec": round(float(r2["dec"]), 4), "dec_err": round(float(r2["dec_err"]), 3),
                "gl": round(float(r2["gl"]), 2), "gb": round(float(r2["gb"]), 1),
                "dm_fitb": round(float(r2["dm_fitb"]), 3), "dm_fitb_err": round(float(r2["dm_fitb_err"]), 3),
                "dm_exc_ne2001": round(float(r2["dm_exc_ne2001"]), 2), "dm_exc_ymw16": round(float(r2["dm_exc_ymw16"]), 2),
                "width_ms": round(float(r2["w_ms"]), 4), "width_err_ms": round(float(r2["width_fitb_err"] * 1e3), 4),
                "scat_ms": round(float(r2["scat_time"] * 1e3), 3),
                "low_freq": round(float(r2["low_freq"]), 1), "high_freq": round(float(r2["high_freq"]), 1),
                "peak_freq": round(float(r2["peak_freq"]), 1), "bw_mhz": round(float(r2["bw"]), 1),
                "sp_idx": round(float(r2["sp_idx"]), 1), "sp_idx_err": round(float(r2["sp_idx_err"]), 1),
                "sp_run": round(float(r2["sp_run"]), 1), "sp_run_err": round(float(r2["sp_run_err"]), 1),
                "bonsai_snr": round(float(r2["bonsai_snr"]), 2), "snr_fitb": round(float(r2["snr_fitb"]), 2),
                "fluence_jy_ms": round(float(r2["fluence"]), 2), "fluence_err": round(float(r2["fluence_err"]), 2),
                "fluence_snr": round(float(r2["fluence"] / r2["fluence_err"]), 1),
                "flags_all_zero": bool(r2["intrachan_flag"] == 0 and r2["excluded_flag"] == 0 and r2["sidelobe_flag"] == 0),
            },
            "delta_t_days": round(float(abs(r2["mjd_inf"] - r1["mjd_inf"])), 2),
            "sep_deg": round(sep_deg, 4),
            "d_dm": round(ddm_obs, 3), "d_dm_err": round(ddm_err, 3), "d_dm_sigma": round(ddm_obs / ddm_err, 2),
            "d_width_ms": round(dw_obs, 3), "d_width_sigma": round(dw_obs / dw_err, 2),
            "d_sp_idx_sigma": round(dsp_idx_sig, 2), "d_sp_run_sigma": round(dsp_run_sig, 2),
            "z_macquart_mean": z_macquart_mean,
            "grating_lobe_strip_hits": gl_hits,
        },
        "healpix_localization": {
            "b1": loc_stats[TARGET_B1],
            "b2": loc_stats[TARGET_B2],
            "overlap_90_deg2": round(overlap_90_deg2, 2),
            "overlap_integral_per_deg2": round(overlap_integral_per_deg2, 3),
            "effective_overlap_area_deg2": round(effective_area_deg2, 2),
        },
        "blind_scan_lt0p35deg_ddm1": {
            "observed_pairs": close_pairs,
            "n_observed": len(close_pairs),
            "expected_chance_mean": round(float(blind_counts.mean()), 2),
            "expected_chance_sd": round(float(blind_counts.std()), 2),
        },
        "position_dm_statistics": {
            "n_mc_trials": N_MC,
            "dm_tail_sparsity_ratio": round(peak_f_dm / obs_f_dm, 1),
            "fixed_dm_window_permutations": fixed_window_table,
            "local_coincidence_rate_r0p25": mc_rec(cnt_lcr_r25),
            "local_coincidence_rate_r0p50": mc_rec(cnt_lcr_r50),
            "unconditioned_any_dm_r0p25": mc_rec(cnt_any_r25),
            "unconditioned_any_dm_r0p50": mc_rec(cnt_any_r50),
            "cook_style_healpix_grid": cook_healpix_grid,
        },
        "known_repeater_and_data_audits": {
            "repeater_pairs_median_ddm_over_sig": round(float(np.median(rep_ddm_sig)), 2),
            "repeater_pairs_frac_ddm_le_0p177_pct": round(100.0 * float(np.mean(np.array(rep_ddm) <= ddm_obs)), 1),
            "repeater_pairs_pf20_w0p30_pairweighted_pct": round(100.0 * float(np.mean(rep_morph_pairs)), 2),
            "repeater_pairs_pf20_w0p30_per_source_pct": round(100.0 * float(np.mean(per_rep_morph)), 2),
            "high_dm_chance_pf20_w0p30_pct": round(100.0 * chance_pfw, 2),
            "scat0_default_frac_snr12_15_pct": round(100.0 * scat0_frac_snr12_15, 1),
            "nov2021_clean_oneoff_n": nov2021_n,
            "cat2_median_month_n": round(med_month_n, 1),
            "days_to_next_excluded_interval_after_b2": days_to_excl_after_b2,
        },
        "external_checks": ext,
        "viewer_scatter": {
            "max_plotted_dm": round(max_plotted_dm, 1),
            "oneoffs_dm_ge_1400": [[round(float(r["dm_fitb"]), 1), round(float(r["bw"]), 1)] for _, r in one_hi14_other.iterrows()],
            "repeaters_dm_ge_1400": [[round(float(r["dm_fitb"]), 1), round(float(r["bw"]), 1)] for _, r in rep_hi14.iterrows()],
            "candidate_pair": [
                [round(float(r1["dm_fitb"]), 1), round(float(r1["bw"]), 1)],
                [round(float(r2["dm_fitb"]), 1), round(float(r2["bw"]), 1)],
            ],
        },
    }

    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n")
    print(f"DONE! Wrote {OUT_JSON} ({OUT_JSON.stat().st_size:,} bytes)", flush=True)


if __name__ == "__main__":
    main()
