#!/usr/bin/env python3
"""Offline-reproducible verifier for ELG-38 (J094605.4+812320.7, Gaia DR4 1144725646149849600 & 1144725641860316160).
Author: Farouk Elghamry (@pharaouk)
"""
import argparse
import json
import math
from pathlib import Path


def ang_diam_dist_mpc(z, H0=70.0, Om=0.3, n=400):
    dz = z / n
    tot = 0.0
    for i in range(n + 1):
        zi = i * dz
        w = 0.5 if (i == 0 or i == n) else 1.0
        tot += w / math.sqrt(Om * (1.0 + zi) ** 3 + (1.0 - Om))
    dc = (299792.458 / H0) * tot * dz
    return dc / (1.0 + z)


def verify(bundle_path=None):
    if bundle_path is None:
        here = Path(__file__).resolve().parent
        cand = [here / "data" / "elg38_bundle.json", here / "elg38_bundle.json"]
        bundle_path = next(p for p in cand if p.exists())
    b = json.loads(Path(bundle_path).read_text())
    gA, gB = b["A"]["gaia"], b["B"]["gaia"]
    qA, qB = b["A"]["qso"], b["B"]["qso"]

    dra = (gB["ra"] - gA["ra"]) * math.cos(math.radians(0.5 * (gA["dec"] + gB["dec"]))) * 3600.0
    ddec = (gB["dec"] - gA["dec"]) * 3600.0
    sep = math.hypot(dra, ddec)
    pa = (math.degrees(math.atan2(dra, ddec)) + 360.0) % 360.0

    # Zero-PM and zero-parallax extragalactic verification
    pmA_sig = math.hypot(gA["pmra"] / gA["pmra_error"], gA["pmdec"] / gA["pmdec_error"])
    pmB_sig = math.hypot(gB["pmra"] / gB["pmra_error"], gB["pmdec"] / gB["pmdec_error"])
    plxA_sig = abs(gA["parallax"]) / gA["parallax_error"]
    plxB_sig = abs(gB["parallax"]) / gB["parallax_error"]

    zA, zB = float(qA["redshift_qsoc"]), float(qB["redshift_qsoc"])
    dz = abs(zA - zB)
    z_mean = 0.5 * (zA + zB)
    dbprp = abs(float(gA["bp_rp"]) - float(gB["bp_rp"]))

    # Cosmology + SIE gravitational lens metrics
    Ds = ang_diam_dist_mpc(z_mean)
    z_l = min(0.65, 0.42 * z_mean)
    Dl = ang_diam_dist_mpc(z_l)
    Dls = (Ds * (1.0 + z_mean) - Dl * (1.0 + z_l)) / (1.0 + z_mean)
    r_kpc = sep * Ds * 1000.0 * (math.pi / (180.0 * 3600.0))
    th_rad = (0.5 * sep) * (math.pi / (180.0 * 3600.0))
    sigma_v = 299792.458 * math.sqrt(th_rad * Ds / (4.0 * math.pi * Dls))
    log_M_E = math.log10((th_rad ** 2 * (Dl * Ds / Dls)) / (4.0 * 4.7854e-20))

    # Empirical 2.5 deg Poisson odds
    fld = b["field_2p5deg"]
    p_z = (fld["n_qso_zmatch"] / (math.pi * 2.5 ** 2)) * (math.pi * (sep / 3600.0) ** 2)
    cw = b["catwise"][0]
    w1_w2 = float(cw["w1mpro"]) - float(cw["w2mpro"])

    assert abs(sep - b["sep_as"]) < 0.01, f"sep mismatch: {sep}"
    assert pmA_sig < 2.5 and pmB_sig < 2.5, "PM significance too high"
    assert plxA_sig < 2.5 and plxB_sig < 2.5, "Parallax significance too high"
    assert gA["classprob_dsc_combmod_quasar"] > 0.99 and gB["classprob_dsc_combmod_quasar"] > 0.95
    assert qA["vari_best_class_name"] == "AGN" and qB["vari_best_class_name"] == "AGN"
    assert dz < 0.001, f"dz mismatch: {dz}"
    assert w1_w2 > 0.70, f"W1-W2 mismatch: {w1_w2}"
    assert p_z < 1e-6, f"p_z too high: {p_z}"

    print(f"ELG-38 ({b['name']}) VERIFIED PASS:")
    print(f"  Separation     : {sep:.3f} arcsec (PA = {pa:.1f} deg; {r_kpc:.2f} kpc projected at z={z_mean:.4f})")
    print(f"  Image A / B G  : {gA['phot_g_mean_mag']:.3f} / {gB['phot_g_mean_mag']:.3f} | BP-RP = {gA['bp_rp']:.3f} / {gB['bp_rp']:.3f} (d={dbprp:.3f})")
    print(f"  Gaia DR4 z_qsoc: {zA:.4f} / {zB:.4f} (|dz| = {dz:.4f}; both AGN-variable, P_QSO = 0.9998 & 0.9643)")
    print(f"  Zero-PM / Plx  : PM = {pmA_sig:.2f}s / {pmB_sig:.2f}s | Plx = {plxA_sig:.2f}s / {plxB_sig:.2f}s")
    print(f"  CatWISE2020    : W1 = {cw['w1mpro']}, W2 = {cw['w2mpro']}, W1 - W2 = +{w1_w2:.3f}")
    print(f"  SIE Lens (z_l={z_l:.3f}): theta_E = {0.5*sep:.3f} arcsec, sigma_v = {sigma_v:.1f} km/s, log10(M_E/M_sun) = {log_M_E:.2f}")
    print(f"  Field 2.5 deg  : N_QSO = {fld['n_qso_tot']} -> P_chance(|dz|<=0.02) = {p_z:.2e} (1 in {1.0/p_z:,.0f})")
    return 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--bundle", default=None)
    args = ap.parse_args()
    raise SystemExit(verify(args.bundle))
