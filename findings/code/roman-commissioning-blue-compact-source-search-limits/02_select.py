"""Frozen selection (work/muse_bluecompact/RULES.md, frozen 2026-12-12 17:26 UTC)
on built samples. EE-corrected aper02 colours; stellar r50/fwhm calibration per
(prog,filter) from bright is_extended<0.5 stacked sources. Primary tier =
compact-extended (B2); point-like blue tier (B2b) counted separately.
Controls: C1 colour-block shuffle x20 (per cell), C2 red mirror, C3 blackbody locus.
Outputs: work/muse_bluecompact/funnel.csv, candidates.csv, point_tier.csv,
calib.json, locus.csv, nearmiss.csv
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import json, sys, numpy as np, pandas as pd

EE = dict(f062=0.80, f087=0.79, f106=0.78, f129=0.71, f158=0.62, f184=0.52, f213=0.52)
PROGS = sys.argv[1:] or ["1062", "1084", "1049"]
FILT = ["f062", "f087", "f106", "f129", "f158", "f184"]
rng = np.random.default_rng(20261212)

# frozen blue thresholds: list of (blue_filter, threshold) for colour m_blue-m158,
# plus (f158,f184) threshold for 1062/1084 handled explicitly
def blue_spec(prog):
    if prog == "1062":
        return [("f062", -0.30), ("f106", -0.20)], -0.08
    if prog == "1084":
        return [("f087", -0.30), ("f106", -0.20)], -0.08
    return [("f062", -0.50)], None  # 1049 single colour

def magerr(f, e, filt):
    f = f.astype("f8"); e = e.astype("f8") / EE[filt]
    fc = f / EE[filt]
    m = 31.4 - 2.5 * np.log10(np.where(fc > 0, fc, np.nan))
    me = np.where((fc > 0) & (e > 0), 2.5 / np.log(10) * e / np.where(fc > 0, fc, np.nan), np.nan)
    return m, me

def colours(D, swap=None):
    out = {}
    for filt in FILT:
        if f"f_{filt}" not in D:
            continue
        f = D[f"f_{filt}"].to_numpy("f8"); e = D[f"e_{filt}"].to_numpy("f8")
        if swap is not None and filt in swap:
            f, e = swap[filt]
        m, me = magerr(f, e, filt)
        out[f"m_{filt}"] = m; out[f"me_{filt}"] = me
        out[f"sn_{filt}"] = np.where(e > 0, f / np.where(e > 0, e, 1), np.nan)
    return out

def shape_masks(D, cal):
    """Return (extended_mask, point_mask) in F158."""
    n = len(D)
    r50med = cal.get("f158", {}).get("r50", np.nan)
    fwhmmed = cal.get("f158", {}).get("fwhm", np.nan)
    ext = D["ext_f158"].to_numpy("f8") if "ext_f158" in D else np.full(n, np.nan)
    r50 = D["r50_f158"].to_numpy("f8") if "r50_f158" in D else np.full(n, np.nan)
    fwhm = D["fwhm_f158"].to_numpy("f8") if "fwhm_f158" in D else np.full(n, np.nan)
    extended = (ext >= 0.5) & (r50 >= 1.3 * r50med) & (r50 <= 0.80) & (fwhm >= 1.1 * fwhmmed) & (fwhm <= 1.0)
    point = (ext < 0.5) & (r50 >= 0.5 * r50med) & (r50 <= 1.6 * r50med)
    return extended, point

def blue_mask(D, C, prog, mirror=False, relaxed=0.0):
    n = len(D)
    spec, c184thr = blue_spec(prog)
    if relaxed:
        spec = [(f, t + relaxed) for f, t in spec]  # relaxed toward 0 (less blue)
        if c184thr is not None:
            c184thr = c184thr + relaxed
    ok = np.ones(n, bool)
    for bf, thr in spec:
        if f"m_{bf}" not in C or "m_f158" not in C:
            return np.zeros(n, bool)
        c = C[f"m_{bf}"] - C["m_f158"]
        ce = np.sqrt(C[f"me_{bf}"] ** 2 + C["me_f158"] ** 2)
        if mirror:
            ok &= (c >= -thr) & (c >= 3 * ce)
        else:
            ok &= (c <= thr) & (c <= -3 * ce) & np.isfinite(c)
    if c184thr is not None:
        if "m_f184" not in C:
            return np.zeros(n, bool)
        c = C["m_f158"] - C["m_f184"]
        ce = np.sqrt(C[f"me_f158"] ** 2 + C[f"me_f184"] ** 2)
        if mirror:
            ok &= (c >= -c184thr) & (c >= 3 * ce)
        else:
            ok &= (c <= c184thr) & (c <= -3 * ce) & np.isfinite(c)
    return ok

def artefact_repeat(D, prog):
    n = len(D)
    rep = D["ndet_f158"].to_numpy("f8") >= 2 if "ndet_f158" in D else np.ones(n, bool)
    if "ndet_f184" in D and prog != "1049":
        rep = rep | (D["ndet_f184"].to_numpy("f8") >= 2)
    nnok = D["nn_arcsec"].to_numpy("f8") >= 1.2 if "nn_arcsec" in D else np.ones(n, bool)
    bdok = D["brightdist_arcsec"].to_numpy("f8") > 5.0 if "brightdist_arcsec" in D else np.ones(n, bool)
    return rep, nnok, bdok

def passes(D, C, cal, prog, mirror=False, tier="extended", relaxed=0.0):
    n = len(D)
    present = [f for f in FILT if f"f_{f}" in D]
    steps = {}
    keep = np.ones(n, bool)
    def step(name, mask):
        nonlocal keep
        keep = keep & np.asarray(mask, bool)
        steps[name] = int(keep.sum())
    # B0 detected at all colours
    m0 = np.ones(n, bool)
    for f in present:
        m0 &= np.isfinite(C.get(f"sn_{f}", np.full(n, np.nan))) & (C[f"sn_{f}"] >= 5)
    m0 &= np.isfinite(C.get("sn_f158", np.full(n, np.nan))) & (C["sn_f158"] >= 8)
    if prog != "1049" and "sn_f184" in C:
        m0 &= C["sn_f184"] >= 8
    step("B0_detect_all", m0)
    # B1 mag
    step("B1_mag19_26", (C["m_f158"] >= 19.0) & (C["m_f158"] <= 26.0))
    # B2 shape tier
    extm, ptm = shape_masks(D, cal)
    step("B2_shape_tier", extm if tier == "extended" else ptm)
    # B3 repeat
    rep, nnok, bdok = artefact_repeat(D, prog)
    step("B3_repeat2visits", rep)
    step("B4_neighbour>=1.2as", nnok)
    step("B4_brightstar>5as", bdok)
    # B5 blue
    step("B5_blue", blue_mask(D, C, prog, mirror=mirror, relaxed=relaxed))
    return keep, steps

def calib_for(D):
    cal = {}
    for filt in FILT:
        if f"f_{filt}" not in D or f"sharp_{filt}" not in D:
            continue
        f = D[f"f_{filt}"].to_numpy("f8"); e = D[f"e_{filt}"].to_numpy("f8")
        sn = np.where(e > 0, f / np.where(e > 0, e, 1), np.nan)
        ext = D[f"ext_{filt}"].to_numpy("f8")
        sel = (sn >= 30) & (ext < 0.5)
        cal[filt] = dict(r50=float(np.nanmedian(D[f"r50_{filt}"].to_numpy("f8")[sel])) if sel.sum() else np.nan,
                         fwhm=float(np.nanmedian(D[f"fwhm_{filt}"].to_numpy("f8")[sel])) if sel.sum() else np.nan,
                         n=int(sel.sum()))
    return cal

def add_colours(sub, C, keep, prog):
    for kk in C:
        sub[kk] = C[kk][keep]
    def cc(a, b):
        return C[f"m_{a}"][keep] - C[f"m_{b}"][keep]
    spec, _ = blue_spec(prog)
    for bf, _t in spec:
        sub[f"c{bf[1:]}_158"] = cc(bf, "f158")
    if f"m_f184" in C:
        sub["c158_184"] = cc("f158", "f184")
    if "m_f129" in C:
        sub["c129_158"] = cc("f129", "f158")
    return sub

allcand, allpoint, funnel, calib_all, nearmiss_rows = [], [], [], {}, []
for prog in PROGS:
    fn = f"work/muse_bluecompact/sample_{prog}.parquet"
    if not os.path.exists(fn):
        print("missing sample", prog); continue
    D = pd.read_parquet(fn)
    cal = calib_for(D); calib_all[prog] = cal
    print(prog, "sample", len(D), "calib", cal, flush=True)
    C = colours(D)
    n0 = len(D)
    keep, steps = passes(D, C, cal, prog)
    print(prog, "real funnel", steps, flush=True)
    for k, v in steps.items():
        funnel.append(dict(prog=prog, control="real", step=k, n=v, n0=n0))
    # point tier final (B5 with point shape instead of extended)
    keep_pt, steps_pt = passes(D, C, cal, prog, tier="point")
    funnel.append(dict(prog=prog, control="real_point_tier", step="point_tier_final", n=int(keep_pt.sum()), n0=n0))
    # unclassified shape: B5 pass but neither tier (with B0,B1,B3,B4 applied)
    extm, ptm = shape_masks(D, cal)
    rep, nnok, bdok = artefact_repeat(D, prog)
    base = np.ones(n0, bool)
    for f in [x for x in FILT if f"f_{x}" in D]:
        base &= np.isfinite(C.get(f"sn_{f}", np.full(n0, np.nan))) & (C[f"sn_{f}"] >= 5)
    base &= (C["sn_f158"] >= 8) & (C["m_f158"] >= 19.0) & (C["m_f158"] <= 26.0) & rep & nnok & bdok
    if prog != "1049":
        base &= C["sn_f184"] >= 8
    bluefin = base & blue_mask(D, C, prog)
    funnel.append(dict(prog=prog, control="real_unclassified_shape", step="unclassified_final",
                       n=int((bluefin & ~extm & ~ptm).sum()), n0=n0))
    funnel.append(dict(prog=prog, control="real_all_shapes", step="blue_final_all_shapes",
                       n=int(bluefin.sum()), n0=n0))
    # near miss (relaxed 0.15 mag, primary shape)
    keep_nm, _ = passes(D, C, cal, prog, relaxed=0.15)
    funnel.append(dict(prog=prog, control="real_nearmiss_relaxed0.15", step="nearmiss_final",
                       n=int(keep_nm.sum()), n0=n0))
    nearmiss_rows.append(dict(prog=prog, n_nearmiss=int(keep_nm.sum()), n_final=int(keep.sum())))
    # C2 red mirror (primary tier)
    km, stepsm = passes(D, C, cal, prog, mirror=True)
    for k, v in stepsm.items():
        funnel.append(dict(prog=prog, control="red_mirror", step=k, n=v, n0=n0))
    # C1 shuffle x20 per cell, block of non-F158 fluxes
    non158 = [f for f in FILT if f != "f158" and f"f_{f}" in D]
    pool = np.isfinite(C["sn_f158"]) & (C["sn_f158"] >= 8)
    for f in non158:
        pool &= np.isfinite(D[f"f_{f}"].to_numpy("f8"))
    shuf_counts = {k: [] for k in steps}
    cells = D.cell.to_numpy()
    pool_groups = {}
    for idx in np.where(pool)[0]:
        pool_groups.setdefault(cells[idx], []).append(idx)
    pool_groups = {k: np.array(v) for k, v in pool_groups.items()}
    src_f = {f: D[f"f_{f}"].to_numpy("f8").copy() for f in non158}
    src_e = {f: D[f"e_{f}"].to_numpy("f8").copy() for f in non158}
    for it in range(20):
        new_f = {f: src_f[f].copy() for f in non158}; new_e = {f: src_e[f].copy() for f in non158}
        for cell, idx in pool_groups.items():
            if len(idx) < 2:
                continue
            perm = rng.permutation(idx)
            for f in non158:
                new_f[f][idx] = src_f[f][perm]; new_e[f][idx] = src_e[f][perm]
        swap = {f: (new_f[f], new_e[f]) for f in non158}
        Cs = colours(D, swap=swap)
        ks, stepss = passes(D, Cs, cal, prog)
        for k in shuf_counts:
            shuf_counts[k].append(stepss.get(k, 0))
    for k, arr in shuf_counts.items():
        funnel.append(dict(prog=prog, control="colour_shuffle_x20", step=k,
                           n=float(np.mean(arr)), n0=n0, sd=float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0))
    last = list(shuf_counts)[-1]
    print(prog, "shuffle final mean", float(np.mean(shuf_counts[last])), "mirror final", list(stepsm.values())[-1],
          "point tier", int(keep_pt.sum()), "nearmiss", int(keep_nm.sum()), flush=True)
    if keep.sum():
        sub = add_colours(D[keep].copy(), C, keep, prog); allcand.append(sub)
    if keep_pt.sum():
        subp = add_colours(D[keep_pt].copy(), C, keep_pt, prog); allpoint.append(subp)

F = pd.DataFrame(funnel)
F.to_csv("work/muse_bluecompact/funnel.csv", index=False)
print(F.to_string())
json.dump(calib_all, open("work/muse_bluecompact/calib.json", "w"), indent=1)
pd.DataFrame(nearmiss_rows).to_csv("work/muse_bluecompact/nearmiss.csv", index=False)

cand = pd.concat(allcand, ignore_index=True) if allcand else pd.DataFrame()
cand.to_csv("work/muse_bluecompact/candidates.csv", index=False)
print("primary candidates", len(cand))
if len(cand):
    cols = [c for c in ["prog","cell","ra","dec","m_f158","sn_f158","m_f184","c062_158","c087_158","c106_158","c129_158","c158_184","ext_f158","r50_f158","fwhm_f158","nn_arcsec","brightdist_arcsec","ndet_f158","ndates_f158"] if c in cand]
    print(cand[cols].to_string())
pt = pd.concat(allpoint, ignore_index=True) if allpoint else pd.DataFrame()
pt.to_csv("work/muse_bluecompact/point_tier.csv", index=False)
print("point tier", len(pt))

# C3 locus: blackbodies incl hot stars + reddening
piv = dict(f062=0.62, f087=0.87, f106=1.06, f129=1.29, f158=1.58, f184=1.84, f213=2.13)
rows = []
for T in [3000, 4000, 6000, 8000, 10000, 15000, 30000, 50000]:
    lam = np.array([piv[k] for k in piv])
    x = 1.439e4 / (T * lam)
    Bnu = lam**-3 / np.expm1(np.clip(x, 1e-6, 700))
    mag = -2.5 * np.log10(Bnu)
    for Av in [0, 1, 3]:
        A = Av * (lam / 0.55) ** -1.7 * 0.83
        mm = mag + A
        d = dict(T=T, Av=Av)
        ks = list(piv)
        for a in ks:
            for b in ks:
                if a < b:
                    d[f"{a}-{b}"] = mm[ks.index(a)] - mm[ks.index(b)]
        rows.append(d)
for beta in [-1, -2, -2.5, -3]:
    lam = np.array([piv[k] for k in piv])
    mm = -2.5 * np.log10(lam ** (beta + 2))
    d = dict(T=f"powerlaw_beta{beta}", Av=0)
    ks = list(piv)
    for a in ks:
        for b in ks:
            if a < b:
                d[f"{a}-{b}"] = mm[ks.index(a)] - mm[ks.index(b)]
    rows.append(d)
pd.DataFrame(rows).to_csv("work/muse_bluecompact/locus.csv", index=False)
print(pd.DataFrame(rows)[["T","Av","f062-f158","f087-f158","f106-f158","f158-f184"]].to_string())
