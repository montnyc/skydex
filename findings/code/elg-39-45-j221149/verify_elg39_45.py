#!/usr/bin/env python3
"""Offline-reproducible verifier for ELG-39 through ELG-45 (7 uncataloged Gaia DR4 matched-z quasar pairs).
Author: Farouk Elghamry (@pharaouk)
"""
import argparse
import json
import math
from pathlib import Path


def verify(bundle_path=None):
    if bundle_path is None:
        here = Path(__file__).resolve().parent
        cand = [here / "data" / "elg39_45_bundle.json", here / "elg39_45_bundle.json"]
        bundle_path = next(p for p in cand if p.exists())
    b = json.loads(Path(bundle_path).read_text())
    objs = b["objects"]
    assert len(objs) == 7, f"Expected 7 objects, got {len(objs)}"
    for r in objs:
        gA, gB = r["A"]["gaia"], r["B"]["gaia"]
        qA, qB = r["A"]["qso"], r["B"]["qso"]
        dra = (gB["ra"] - gA["ra"]) * math.cos(math.radians(0.5 * (gA["dec"] + gB["dec"]))) * 3600.0
        ddec = (gB["dec"] - gA["dec"]) * 3600.0
        sep = math.hypot(dra, ddec)
        pmA = math.hypot(gA["pmra"] / gA["pmra_error"], gA["pmdec"] / gA["pmdec_error"])
        pmB = math.hypot(gB["pmra"] / gB["pmra_error"], gB["pmdec"] / gB["pmdec_error"])
        zA, zB = float(qA["redshift_qsoc"]), float(qB["redshift_qsoc"])
        dz = abs(zA - zB)
        p_z = (r["field_2p5deg"]["n_qso_zmatch"] / (math.pi * 2.5 ** 2)) * (math.pi * (sep / 3600.0) ** 2)
        assert abs(sep - r["sep_as"]) < 0.02
        assert pmA < 3.5 and pmB < 3.5
        assert gA["classprob_dsc_combmod_quasar"] > 0.94 and gB["classprob_dsc_combmod_quasar"] > 0.94
        assert qA["vari_best_class_name"] == "AGN" and qB["vari_best_class_name"] == "AGN"
        assert dz <= 0.025 and p_z < 1e-5
        cw_s = "N/A"
        if r["catwise"]:
            w12 = max(float(x["w1mpro"]) - float(x["w2mpro"]) for x in r["catwise"] if x.get("w1mpro") and x.get("w2mpro"))
            cw_s = f"+{w12:.2f}"
        print(f"  PASS {r['elg']} ({r['name']}) | sep={sep:.3f} arcsec | z={zA:.4f}/{zB:.4f} (dz={dz:.4f}) | PM={pmA:.1f}s/{pmB:.1f}s | W1-W2={cw_s} | P_z={p_z:.2e}")
    print("ALL 7/7 OBJECTS (ELG-39..ELG-45) VERIFIED PASS!")
    return 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--bundle", default=None)
    args = ap.parse_args()
    raise SystemExit(verify(args.bundle))
