"""BLS eclipse search on deepvar PFAC curves (RULES frozen 2026-12-12 in
work/muse_pfaceclipse/RULES.md). Usage: 01_bls.py <real|scramble|inverted|inject> [test_n]
1 worker. Thread vars BEFORE numpy.
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import sys, time
import numpy as np, pandas as pd
from astropy.timeseries import BoxLeastSquares

ROOT = "."
SRC = f"{ROOT}/work/muse_deepvar/results"
OUT = f"{ROOT}/work/muse_pfaceclipse/results"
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
lc["y"] = lc.fluxc.values / med.values - 1.0; lc["dy"] = lc.errc.values / med.values
jit = pd.read_csv(f"{SRC}/jitter.csv").set_index("filt")["jitter"].to_dict()
lc["dyt"] = np.sqrt(lc.dy.values**2 + np.array([jit[x] for x in lc.filt.values])**2)
print(f"jitter {jit}; corrected cells={sum(1 for v in corr.values() if v!=0)}", flush=True)

T = float(lc.mjd.max() - lc.mjd.min())
# frozen bands (RULES sec.2)
BANDS = [(0.30, 0.80, [0.01, 0.02, 0.04, 0.08]),
         (0.80, 2.00, [0.02, 0.04, 0.08, 0.16, 0.32]),
         (2.00, 6.00, [0.04, 0.08, 0.16, 0.32, 0.64]),
         (6.00, 30.0, [0.08, 0.16, 0.32, 0.64, 1.28])]
GRIDS = []
for lo, hi, durs in BANDS:
    freq = np.arange(1.0/hi, 1.0/lo, 1.0/(10*T))
    GRIDS.append((1.0/freq, np.array(durs, dtype=float)))
samp_idx = samp.set_index("rid")
groups = dict(tuple(lc.groupby("rid", observed=True)))

def bls_best(t, y, dy, dates):
    """Return dict with best BLS + frozen screen fields."""
    best = None
    for periods, durs in GRIDS:
        bls = BoxLeastSquares(t, y, dy)
        res = bls.power(periods, durs, objective="snr")
        k = int(np.argmax(res.power))
        cand = (float(res.power[k]), float(res.period[k]), float(res.duration[k]), float(res.transit_time[k]))
        if best is None or cand[0] > best[0]:
            best = cand
    snr_pow, P, dur, t0 = best
    bls = BoxLeastSquares(t, y, dy)
    stats_failed = 0
    try:
        st = bls.compute_stats(P, dur, t0)
        depth = float(np.asarray(st["depth"])[0]); derr = float(np.asarray(st["depth"])[1])
        d_odd = float(np.asarray(st["depth_odd"])[0]); d_even = float(np.asarray(st["depth_even"])[0])
        d_half = float(np.asarray(st["depth_half"])[0]) if "depth_half" in st else np.nan
    except Exception:
        # astropy compute_stats can fail on an empty transit set (seen 2026-12-12
        # on the real sample); fall back to weighted in/out means at the same ephemeris.
        stats_failed = 1
        cen0 = ((t - t0 + 0.5*P) % P) - 0.5*P; im0 = np.abs(cen0) <= 0.5*dur
        w = 1.0/np.maximum(dy, 1e-12)**2
        if im0.sum() and (~im0).sum():
            depth = float(np.sum(w[~im0]*y[~im0])/np.sum(w[~im0]) - np.sum(w[im0]*y[im0])/np.sum(w[im0]))
            derr = float(np.sqrt(1.0/np.sum(w[im0]) + 1.0/np.sum(w[~im0])))
        else:
            depth = 0.0; derr = np.nan
        d_odd = d_even = d_half = np.nan
    # in-eclipse mask: centred phase distance <= dur/2
    cen = ((t - t0 + 0.5*P) % P) - 0.5*P
    inmask = np.abs(cen) <= 0.5*dur
    n_in = int(inmask.sum())
    if n_in:
        cycles = np.rint((t[inmask] - t0)/P).astype(int)
        din = dates[inmask]; yin = y[inmask]
        n_dates = int(len(np.unique(din))); n_cyc = int(len(np.unique(cycles)))
        # dates with a deep point
        deep_dates = set(din[yin <= -0.5*depth].tolist()) if depth > 0 else set()
        # top date fraction
        _, cnts = np.unique(din, return_counts=True); top_frac = float(cnts.max()/n_in)
        n_odd = int(np.sum(cycles % 2 == 1)); n_even = int(np.sum(cycles % 2 == 0))
    else:
        n_dates = n_cyc = n_odd = n_even = 0; deep_dates = set(); top_frac = 0.0
    # odd-even cut (RULES sec.3.9)
    if n_odd >= 2 and n_even >= 2:
        mx = max(d_odd, d_even); mn = min(d_odd, d_even)
        oe_ratio = mn/mx if mx > 0 else np.nan
        oe_ok = int((oe_ratio >= 0.30) and (mn >= 0.08))
    else:
        oe_ratio = np.nan; oe_ok = -1  # untested by parity
    screen = int((snr_pow >= 10) and (depth >= 0.20) and (derr > 0 and depth/derr >= 10)
                 and (n_in >= 6) and (n_dates >= 2) and (n_cyc >= 2)
                 and (len(deep_dates) >= 2) and (top_frac <= 0.70) and (oe_ok != 0))
    single_diag = int((snr_pow >= 10) and (depth >= 0.20) and not screen)
    return dict(P_best=P, snr_pow=snr_pow, duration=dur, transit_time=t0,
                depth=depth, depth_err=derr, depth_snr=(depth/derr if derr > 0 else np.nan),
                depth_odd=d_odd, depth_even=d_even, depth_half=d_half,
                oe_ratio=oe_ratio, oe_ok=oe_ok, n_in=n_in, n_dates_in=n_dates,
                n_cycles_in=n_cyc, n_dates_deep=len(deep_dates), dates_deep=";".join(sorted(deep_dates)),
                top_date_frac=top_frac, n_odd_in=n_odd, n_even_in=n_even,
                stats_failed=stats_failed,
                screen_pass=screen, single_event_diag=single_diag)

def run_star(rid, mutate=None, seed_rng=None):
    g = groups[rid]
    t = g.mjd.values; y = g.y.values.copy(); dy = g.dyt.values
    dates = g.date.values; filts = g.filt.values
    if mutate == "inverted":
        y = -y
    elif mutate == "scramble":
        for fl in np.unique(filts):
            m = filts == fl; y[m] = seed_rng.permutation(y[m])
    r = bls_best(t, y, dy, dates)
    r.update(rid=int(rid), ra=float(samp_idx.loc[rid, "ra"]), dec=float(samp_idx.loc[rid, "dec"]),
             n=int(len(g)), ndate_total=int(g.date.nunique()))
    return r

t_start = time.time()
rids_all = sorted(searchable)
if mode in ("real", "scramble", "inverted"):
    if test_n: rids_all = rids_all[:test_n]
    rng = np.random.default_rng(20261212)
    rows = []
    for i, rid in enumerate(rids_all):
        mut = None if mode == "real" else mode
        rows.append(run_star(rid, mutate=mut, seed_rng=rng))
        if (i+1) % 200 == 0:
            print(f"{mode} {i+1}/{len(rids_all)} elapsed {time.time()-t_start:.0f}s passes={sum(r['screen_pass'] for r in rows)} single_diag={sum(r['single_event_diag'] for r in rows)}", flush=True)
    out = pd.DataFrame(rows)
    fn = f"{OUT}/bls_{mode}{'_test' if test_n else ''}.csv"; out.to_csv(fn, index=False)
    print(f"DONE {mode} n={len(out)} passes={int(out.screen_pass.sum())} single_diag={int(out.single_event_diag.sum())} "
          f"maxsnr={out.snr_pow.max():.2f} elapsed={time.time()-t_start:.0f}s -> {fn}", flush=True)
    print(out.sort_values("snr_pow", ascending=False).head(10).to_string(index=False), flush=True)

elif mode == "inject":
    # replicate deepvar constant subset (03_controls.py, seed 20261212)
    def chi2dof(g): return float(np.sum((g.y.values/g.dyt.values)**2)/max(len(g)-1, 1))
    chi = {r: chi2dof(groups[r]) for r in searchable}
    const_pool = [r for r in searchable if chi[r] < 2.0]
    print(f"constant pool chi2dof<2: {len(const_pool)} of {len(searchable)}", flush=True)
    rng = np.random.default_rng(20261212)
    sel400 = rng.choice(np.array(sorted(const_pool)), size=min(400, len(const_pool)), replace=False)
    sel150 = rng.choice(sel400, size=min(150, len(sel400)), replace=False)
    # verify vs deepvar injection rid set
    try:
        dv = pd.read_csv(f"{SRC}/injections_eclipse.csv")
        dv_rids = sorted(dv.rid.unique().tolist())
        match = (dv_rids == sorted(int(x) for x in sel150))
        print(f"sel150 matches deepvar injections_eclipse rids: {match} (dv n={len(dv_rids)})", flush=True)
        if not match:
            print(f"  using deepvar rid set as subset (provenance differs)", flush=True)
            sel150 = np.array(dv_rids)
    except Exception as e:
        print(f"deepvar rid check failed: {e!r}", flush=True)
    # frozen grids (RULES sec.5): direct + extended, deduplicated
    cfgs = set()
    for P in (1.7, 3.5, 9.0):
        for D in (0.30, 0.50): cfgs.add((P, 0.05, D))
    for P in (0.8, 3.5, 12.0):
        for duty in (0.02, 0.05, 0.12):
            for D in (0.15, 0.30, 0.50): cfgs.add((P, duty, D))
    cfgs = sorted(cfgs)
    print(f"injection configs={len(cfgs)} stars={len(sel150)} total={len(cfgs)*len(sel150)}", flush=True)
    rows = []
    rngI = np.random.default_rng(20261212)
    for (P, duty, D) in cfgs:
        for rid in sel150:
            rid = int(rid); g = groups[rid]
            t = g.mjd.values; y = g.y.values.copy(); dy = g.dyt.values; dates = g.date.values
            ph = rngI.random(); phv = (t/P + ph) % 1.0
            fac = np.where(phv < duty, 1.0-D, 1.0); yi = (1+y)*fac - 1.0
            r = bls_best(t, yi, dy, dates)
            prec = int(abs(r["P_best"]-P)/P < 0.03)
            harm = int((abs(r["P_best"]-P/2)/(P/2) < 0.03 or abs(r["P_best"]-2*P)/(2*P) < 0.03) and not prec)
            r.update(rid=rid, P_inj=P, duty_inj=duty, depth_inj=D, period_precise=prec, harmonic=harm)
            rows.append(r)
        sub = [r for r in rows if r["P_inj"] == P and r["duty_inj"] == duty and r["depth_inj"] == D]
        print(f"inject P={P} duty={duty} D={D}: pass {sum(r['screen_pass'] for r in sub)}/{len(sub)} precise {sum(r['period_precise'] for r in sub)} harm {sum(r['harmonic'] for r in sub)} elapsed {time.time()-t_start:.0f}s", flush=True)
    out = pd.DataFrame(rows); fn = f"{OUT}/injections_bls.csv"; out.to_csv(fn, index=False)
    print(f"DONE inject n={len(out)} elapsed={time.time()-t_start:.0f}s -> {fn}", flush=True)
else:
    raise SystemExit(f"unknown mode {mode}")
