"""Microlens matched-filter screen on deepvar PFAC curves (RULES frozen
2026-12-12T18:13Z in work/muse_microlens/RULES.md).
Usage: 01_microlens.py <real|scramble|inverted|inject> [test_n]
1 worker per launch. Thread vars BEFORE numpy. Read-only deepvar inputs.
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import sys, time
import numpy as np, pandas as pd

ROOT = "."
SRC = f"{ROOT}/work/muse_deepvar/results"
OUT = f"{ROOT}/work/muse_microlens/results"
os.makedirs(OUT, exist_ok=True)
mode = sys.argv[1]
test_n = int(sys.argv[2]) if len(sys.argv) > 2 else 0

# --- load + verify counts (RULES sec.1) ---
lc = pd.read_parquet(f"{SRC}/lightcurves.parquet")
samp = pd.read_csv(f"{SRC}/sample.csv")
cov = pd.read_csv(f"{SRC}/lc_coverage.csv")
assert len(lc) == 328365, f"point count {len(lc)} != 328365"
assert lc.rid.nunique() == 2656, f"rid count {lc.rid.nunique()} != 2656"
assert len(samp) == 2656
searchable = cov.loc[cov.searchable == True, "rid"].tolist()  # noqa: E712
assert len(searchable) == 2649, len(searchable)
print(f"verified: {len(lc)} points, {lc.rid.nunique()} rids, {len(searchable)} searchable", flush=True)

# --- corrections exactly as deepvar 02_search.py ---
off = pd.read_csv(f"{SRC}/ensemble_offsets.csv")
corr = {(r.date, r.filt): (r.offset if abs(r.offset) >= 0.02 else 0.0) for r in off.itertuples()}
lc["c"] = [corr.get((d, f), 0.0) for d, f in zip(lc.date.values, lc.filt.values)]
lc["fluxc"] = lc.flux.values / (1 + lc.c.values); lc["errc"] = lc.err.values / (1 + lc.c.values)
med = lc.groupby(["rid", "filt"], observed=True)["fluxc"].transform("median")
lc["medf"] = med.values
lc["y"] = lc.fluxc.values / med.values - 1.0; lc["dy"] = lc.errc.values / med.values
jit = pd.read_csv(f"{SRC}/jitter.csv").set_index("filt")["jitter"].to_dict()
lc["dyt"] = np.sqrt(lc.dy.values**2 + np.array([jit[x] for x in lc.filt.values])**2)
print(f"jitter {jit}; corrected cells={sum(1 for v in corr.values() if v!=0)}", flush=True)

TMIN = float(lc.mjd.min()); TMAX = float(lc.mjd.max())
print(f"span {TMIN:.2f}..{TMAX:.2f} T={TMAX-TMIN:.2f}", flush=True)
samp_idx = samp.set_index("rid")
groups = dict(tuple(lc.groupby("rid", observed=True)))

# --- frozen template grid (RULES sec.2) ---
TES = [0.7, 1.5, 3.0, 6.0, 12.0, 24.0]
U0S = [0.2, 0.5, 0.9]
def A_of_u(u):
    return (u*u + 2.0) / (u * np.sqrt(u*u + 4.0))
T0GRIDS = {}
for tE in TES:
    step = min(1.0, max(0.1, tE/4.0))
    T0GRIDS[tE] = np.arange(TMIN, TMAX + 0.5*step, step)
print("t0 grid sizes:", {k: len(v) for k, v in T0GRIDS.items()}, flush=True)

def template_h(t, t0, tE, u0):
    tau = (t - t0)/tE
    u = np.sqrt(u0*u0 + tau*tau)
    return (A_of_u(u) - 1.0) / (A_of_u(u0) - 1.0)

def best_template(t, y, dy):
    """Return (best_overall, best_a>=0.15) as dicts or None."""
    w = 1.0/np.maximum(dy, 1e-12)**2
    wy = w*y
    S0 = float(w.sum()); Sy = float(wy.sum())
    best_all = None; best_a = None
    for tE in TES:
        t0g = T0GRIDS[tE]
        tau = (t[None, :] - t0g[:, None])/tE          # (Nt0, N)
        for u0 in U0S:
            u = np.sqrt(u0*u0 + tau*tau)
            h = (A_of_u(u) - 1.0) / (A_of_u(u0) - 1.0)
            S1 = h @ w; S2 = (h*h) @ w; Shy = h @ wy
            det = S0*S2 - S1*S1
            ok = det > 0
            if not ok.any():
                continue
            a = np.where(ok, (S0*Shy - S1*Sy)/np.where(ok, det, 1.0), -np.inf)
            var = np.where(ok, S0/np.where(ok, det, 1.0), np.inf)
            snr = a/np.sqrt(var)
            k = int(np.argmax(snr))
            cand = dict(tE=float(tE), u0=float(u0), t0=float(t0g[k]), a=float(a[k]),
                        sigma_a=float(np.sqrt(var[k])), snr=float(snr[k]),
                        c=float((Sy - a[k]*S1[k])/S0))
            if best_all is None or cand["snr"] > best_all["snr"]:
                best_all = cand
            m = ok & (a >= 0.15)
            if m.any():
                snr_m = np.where(m, snr, -np.inf)
                k2 = int(np.argmax(snr_m))
                cand2 = dict(tE=float(tE), u0=float(u0), t0=float(t0g[k2]), a=float(a[k2]),
                             sigma_a=float(np.sqrt(var[k2])), snr=float(snr_m[k2]),
                             c=float((Sy - a[k2]*S1[k2])/S0))
                if best_a is None or cand2["snr"] > best_a["snr"]:
                    best_a = cand2
    return best_all, best_a

def fit_at(t, y, dy, h, drop=None):
    w = 1.0/np.maximum(dy, 1e-12)**2
    if drop is not None:
        m = np.ones(len(t), bool); m[drop] = False
        t, y, w, h = t[m], y[m], w[m], h[m]
    S0 = w.sum(); S1 = float(w @ h); S2 = float(w @ (h*h)); Sy = float(w @ y); Shy = float(w @ (h*y))
    det = S0*S2 - S1*S1
    if det <= 0 or S0 <= 0:
        return np.nan, np.nan, np.nan, np.nan
    a = (S0*Shy - S1*Sy)/det; c = (Sy - a*S1)/S0
    return float(a), float(np.sqrt(S0/det)), float(a/np.sqrt(S0/det)), float(c)

def diagnostics(t, y, dy, dates, filts, bt):
    """Frozen fields at a template (RULES sec.3/4). bt from best_template."""
    h = template_h(t, bt["t0"], bt["tE"], bt["u0"])
    a, c = bt["a"], bt["c"]
    w = 1.0/np.maximum(dy, 1e-12)**2
    m50 = h >= 0.5; m30 = h >= 0.3
    n50 = int(m50.sum())
    dates50 = sorted(set(dates[m50].tolist())) if n50 else []
    filts50 = sorted(set(filts[m50].tolist())) if n50 else []
    cells50 = len(set(zip(dates[m50].tolist(), filts[m50].tolist()))) if n50 else 0
    if n50:
        d50, cnts = np.unique(dates[m50], return_counts=True)
        top_frac = float(cnts.max()/n50)
    else:
        top_frac = 0.0
    n50_pos = int(np.sum(y[m50] >= 0.3*a)) if (n50 and a > 0) else 0
    # symmetry (sec.4 rule 2)
    left = int(np.sum(m30 & (t < bt["t0"] - 0.05*bt["tE"])))
    right = int(np.sum(m30 & (t > bt["t0"] + 0.05*bt["tE"])))
    symmetry = int(left >= 1 and right >= 1)
    # achromaticity (sec.4 rule 3)
    af_list = []; n_filt_testable = 0; neg_bad = 0
    for f in np.unique(filts):
        mf = (filts == f) & m30
        if mf.sum() >= 2:
            denom = float(np.sum(w[mf]*h[mf]*h[mf]))
            af = float(np.sum(w[mf]*h[mf]*(y[mf]-c))/denom) if denom > 0 else np.nan
            af_list.append((str(f), af, int(mf.sum())))
            n_filt_testable += 1
            if mf.sum() >= 3 and af < 0:
                neg_bad += 1
    n_good_filt = sum(1 for _, af, _ in af_list if np.isfinite(af) and 0.4*a <= af <= 2.5*a)
    achrom = int(n_good_filt >= 2 and neg_bad == 0)
    # leave-max-out (sec.4 rule 4)
    loo_snr = np.nan
    if n50:
        contrib = w*h*(y-c)
        loo_snr = fit_at(t, y, dy, h, drop=int(np.argmax(contrib)))[2]
    # classes (sec.3 S4)
    basic = int(bt["snr"] >= 8 and a >= 0.15 and n50 >= 3 and n50_pos >= 2)
    clsA = int(basic and len(dates50) >= 2 and top_frac <= 0.70)
    clsB = int(basic and len(dates50) == 1 and len(filts50) >= 2)
    return dict(n50=n50, n50_pos=n50_pos, n_dates50=len(dates50), dates50=";".join(dates50),
                n_filts50=len(filts50), filts50=";".join(filts50), n_cells50=cells50,
                top_date_frac50=top_frac, n30=int(m30.sum()), n_left30=left, n_right30=right,
                symmetry=symmetry, n_filt_testable=n_filt_testable, n_filt_good=n_good_filt,
                af_detail=";".join(f"{f}:{af:.3f}(n{n})" for f, af, n in af_list),
                achrom=achrom, loo_snr=float(loo_snr) if loo_snr == loo_snr else np.nan,
                classA=clsA, classB=clsB,
                screen_pass=int(clsA or clsB),
                vet234=int((clsA or clsB) and symmetry and achrom and (loo_snr == loo_snr and loo_snr >= 5)))

def run_star(rid, mutate=None, rng=None, y_inj=None):
    g = groups[rid]
    t = g.mjd.values; y = g.y.values.copy(); dy = g.dyt.values
    dates = g.date.values; filts = g.filt.values
    if mutate == "inverted":
        y = -y
    elif mutate == "scramble":
        for fl in np.unique(filts):
            m = filts == fl; y[m] = rng.permutation(y[m])
    if y_inj is not None:
        y = y_inj
    best_all, best_a = best_template(t, y, dy)
    bt = best_a if best_a is not None else best_all
    r = dict(rid=int(rid), ra=float(samp_idx.loc[rid, "ra"]), dec=float(samp_idx.loc[rid, "dec"]),
             n=int(len(g)), ndate_total=int(g.date.nunique()),
             snr_all=float(best_all["snr"]) if best_all else np.nan,
             a_all=float(best_all["a"]) if best_all else np.nan)
    if bt is None:
        r.update(dict(tE=np.nan, u0=np.nan, t0=np.nan, a=np.nan, sigma_a=np.nan, snr_best=np.nan, c=np.nan,
                      screen_pass=0, classA=0, classB=0))
        return r
    r.update(dict(tE=bt["tE"], u0=bt["u0"], t0=bt["t0"], a=bt["a"], sigma_a=bt["sigma_a"],
                  snr_best=bt["snr"], c=bt["c"]))
    r.update(diagnostics(t, y, dy, dates, filts, bt))
    return r

t_start = time.time()
if mode in ("real", "scramble", "inverted"):
    rids_all = sorted(searchable)
    if test_n:
        rids_all = rids_all[:test_n]
    rng = np.random.default_rng(20261212)
    rows = []
    for i, rid in enumerate(rids_all):
        mut = None if mode == "real" else mode
        rows.append(run_star(int(rid), mutate=mut, rng=rng))
        if (i+1) % 200 == 0:
            print(f"{mode} {i+1}/{len(rids_all)} elapsed {time.time()-t_start:.0f}s "
                  f"pass={sum(r['screen_pass'] for r in rows)} A={sum(r.get('classA',0) for r in rows)} "
                  f"B={sum(r.get('classB',0) for r in rows)}", flush=True)
    out = pd.DataFrame(rows)
    fn = f"{OUT}/screen_{mode}{'_test' if test_n else ''}.csv"; out.to_csv(fn, index=False)
    print(f"DONE {mode} n={len(out)} pass={int(out.screen_pass.sum())} A={int(out.get('classA',pd.Series([0])).sum())} "
          f"B={int(out.get('classB',pd.Series([0])).sum())} vet234={int(out.get('vet234',pd.Series([0])).sum())} "
          f"maxsnr_all={out.snr_all.max():.2f} elapsed={time.time()-t_start:.0f}s -> {fn}", flush=True)
    print(out.sort_values("snr_best", ascending=False).head(15).to_string(index=False), flush=True)

elif mode == "inject":
    def chi2dof(g): return float(np.sum((g.y.values/g.dyt.values)**2)/max(len(g)-1, 1))
    chi = {r: chi2dof(groups[r]) for r in searchable}
    const_pool = [r for r in searchable if chi[r] < 2.0]
    print(f"constant pool chi2dof(jitter)<2: {len(const_pool)} of {len(searchable)}", flush=True)
    rng = np.random.default_rng(20261212)
    sel400 = rng.choice(np.array(sorted(const_pool)), size=min(400, len(const_pool)), replace=False)
    sel150 = rng.choice(sel400, size=min(150, len(sel400)), replace=False)
    try:
        dv = pd.read_csv(f"{SRC}/injections_eclipse.csv")
        dv_rids = sorted(dv.rid.unique().tolist())
        match = (dv_rids == sorted(int(x) for x in sel150))
        print(f"sel150 matches deepvar injections_eclipse rids: {match} (dv n={len(dv_rids)})", flush=True)
        if not match:
            print("  using deepvar rid set as subset (provenance differs)", flush=True)
            sel150 = np.array(dv_rids)
    except Exception as e:
        print(f"deepvar rid check failed: {e!r}", flush=True)
    # also record pfaceclipse subset check if present
    try:
        pf = pd.read_csv(f"{ROOT}/work/muse_pfaceclipse/results/injections_bls.csv")
        pf_rids = sorted(pf.rid.unique().tolist())
        print(f"sel150 matches pfaceclipse injection rids: {pf_rids == sorted(int(x) for x in sel150)} (n={len(pf_rids)})", flush=True)
    except Exception as e:
        print(f"pfaceclipse rid check skipped: {e!r}", flush=True)
    cfgs = [(tE, u0, a) for tE in (1.0, 2.0, 4.0, 9.0) for u0 in (0.3, 0.7) for a in (0.20, 0.50)]
    print(f"injection configs={len(cfgs)} stars={len(sel150)} total={len(cfgs)*len(sel150)}", flush=True)
    rows = []
    rngI = np.random.default_rng(20261212)
    for (tEi, u0i, ai) in cfgs:
        for rid in sel150:
            rid = int(rid); g = groups[rid]
            t = g.mjd.values; y0 = g.y.values.copy()
            t0i = float(rngI.uniform(TMIN+3, TMAX-3))
            hi = template_h(t, t0i, tEi, u0i)
            yi = y0 + ai*hi
            r = run_star(rid, y_inj=yi)
            prec = int((abs(r.get("t0", np.nan)-t0i) <= 0.5*tEi) and (r.get("tE", np.nan) == r.get("tE", np.nan)
                     and 1/1.6 <= (r.get("tE", np.nan)/tEi) <= 1.6))
            r.update(tE_inj=tEi, u0_inj=u0i, a_inj=ai, t0_inj=t0i, precise=prec)
            rows.append(r)
        sub = [r for r in rows if r["tE_inj"] == tEi and r["u0_inj"] == u0i and r["a_inj"] == ai]
        print(f"inject tE={tEi} u0={u0i} a={ai}: pass {sum(r['screen_pass'] for r in sub)}/{len(sub)} "
              f"A={sum(r.get('classA',0) for r in sub)} B={sum(r.get('classB',0) for r in sub)} "
              f"vet234={sum(r.get('vet234',0) for r in sub)} precise+vet234={sum(r.get('vet234',0) and r.get('precise',0) for r in sub)} "
              f"elapsed {time.time()-t_start:.0f}s", flush=True)
    out = pd.DataFrame(rows); fn = f"{OUT}/injections_microlens.csv"; out.to_csv(fn, index=False)
    print(f"DONE inject n={len(out)} elapsed={time.time()-t_start:.0f}s -> {fn}", flush=True)
else:
    raise SystemExit(f"unknown mode {mode}")
