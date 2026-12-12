"""Catalogue vetting of passers (scrambles, split-half, flag/uncorrected sensitivity)
+ sinusoid/box injections into ensemble curves. Rules frozen 2026-12-12 17:35 UTC.
Outputs: results/{vetting.csv,scrambles.csv,injections.csv,vet_log.txt}
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import numpy as np
import pandas as pd
from scipy import stats

ROOT = "."; OUT = f"{ROOT}/work/muse_wdvar/results"
log = []
def say(s):
    print(s, flush=True); log.append(str(s))
rng = np.random.default_rng(20261212)

lc = pd.read_parquet(f"{OUT}/lightcurves_corr.parquet")
jit = pd.read_csv(f"{OUT}/jitter.csv")
jitter = {(r.source, r.filt): r.jitter for r in jit.itertuples()}
gs = pd.read_csv(f"{OUT}/group_stats.csv")

def make_y(g, fluxcol="flux_c", errcol="err_c"):
    med_vf = g.groupby("filt")[fluxcol].transform("median")
    y = (g[fluxcol].values/med_vf.values) - 1.0
    j = np.array([jitter.get((g.source.iloc[0], f), 0.0) for f in g.filt.values])
    dy = np.sqrt((g[errcol].values/med_vf.values)**2 + j**2)
    return y, dy, g.mjd.values

def chi2_screen(t, y, dy):
    n = len(y)
    if n < 2:
        return dict(n=n, p=np.nan, frac=np.nan, primary=False, secondary=False, maxdev=np.nan)
    w = 1.0/dy**2; ybar = np.sum(w*y)/np.sum(w)
    chi2 = float(np.sum(w*(y-ybar)**2)); p = float(stats.chi2.sf(chi2, n-1))
    frac = float((y.max()-y.min())/2)
    dev = (y-ybar)/dy; imax = int(np.argmax(np.abs(dev))); sgn = np.sign(dev[imax])
    ndev = int(np.sum((dev*sgn) > 3.5)); maxdev = float(np.abs(dev[imax]))
    primary = (n >= 6 and p < 1e-4 and frac >= 0.15 and ndev >= 2)
    secondary = (n >= 2 and p < 1e-5 and frac >= 0.15 and maxdev > 4.0)
    return dict(n=n, p=p, frac=frac, primary=bool(primary), secondary=bool(secondary), maxdev=maxdev)

def ls_maxpower(t, y, dy):
    from astropy.timeseries import LombScargle
    span = t.max()-t.min()
    if len(t) < 6 or span <= 0:
        return np.nan
    cad = np.median(np.diff(np.sort(t)))
    pmin = max(2*cad, span/50.0); pmax = 2*span
    df = 1.0/(10*span)
    freqs = np.arange(1.0/pmax, 1.0/pmin+df, df)
    if len(freqs) > 4000:
        freqs = np.linspace(1.0/pmax, 1.0/pmin, 4000)
    ls = LombScargle(t, y, dy, fit_mean=True)
    return float(ls.power(freqs, normalization="standard").max())

# ============ catalogue vetting of passers ============
prim = gs[gs.primary_pass]
sec_tgt_groups = gs[gs.secondary_pass & gs.tier.isin(["C1", "C2", "K1"])]
ctl_sec = gs[gs.secondary_pass & (~gs.tier.isin(["C1", "C2", "K1"]))].groupby(["target_id", "visit"]).first().reset_index()
say(f"vetting: primary groups={len(prim)} secondary target groups={len(sec_tgt_groups)} secondary control target-visits={len(ctl_sec)}")

vet_rows = []
def vet_one(tid, visit, label):
    g = lc[(lc.target_id == tid) & (lc.visit == visit) & (~lc.excluded_exp)].sort_values("mjd")
    if len(g) == 0:
        return
    y, dy, t = make_y(g)
    base = chi2_screen(t, y, dy)
    # split half odd/even by time order
    halves = []
    for h in (0, 1):
        sel = (np.arange(len(y)) % 2 == h)
        halves.append(chi2_screen(t[sel], y[sel], dy[sel]) if sel.sum() >= 2 else dict(p=np.nan, primary=False, secondary=False))
    # flag sensitivity: exclude bit30/bit0
    keep = ((g.image_flags.values & (1 << 30)) == 0) & ((g.image_flags.values & 1) == 0)
    flag_s = chi2_screen(t[keep], y[keep], dy[keep]) if keep.sum() >= 2 else dict(p=np.nan, primary=False, secondary=False)
    # uncorrected sensitivity
    yu, dyu, _ = make_y(g, "flux", "err")
    unc = chi2_screen(t, yu, dyu)
    # per-filter consistency (COSMOS)
    filt_res = {}
    for f, gf in g.groupby("filt"):
        yf, dyf, tf = make_y(gf)
        filt_res[f] = chi2_screen(tf, yf, dyf)
    # LS scramble (pooled, n>=6)
    p_scr = np.nan; real_pow = np.nan
    if len(y) >= 6:
        real_pow = ls_maxpower(t, y, dy)
        cnt = 0
        for _ in range(500):
            pw = ls_maxpower(t, rng.permutation(y), dy)
            if pw >= real_pow:
                cnt += 1
        p_scr = (1+cnt)/501.0
    vet_rows.append(dict(target_id=tid, visit=int(visit), label=label, n=len(y),
                         base_p=base["p"], base_primary=base["primary"], base_secondary=base["secondary"],
                         half0_p=halves[0]["p"], half1_p=halves[1]["p"],
                         half0_pass=bool(halves[0]["primary"] or halves[0]["secondary"]),
                         half1_pass=bool(halves[1]["primary"] or halves[1]["secondary"]),
                         flag_excl_n=int(keep.sum()), flag_p=flag_s["p"],
                         flag_pass=bool(flag_s["primary"] or flag_s["secondary"]),
                         uncorr_p=unc["p"], uncorr_pass=bool(unc["primary"] or unc["secondary"]),
                         ls_power=real_pow, ls_scramble_p=p_scr,
                         filt_detail=";".join(f"{f}:n={v['n']},p={v['p']:.2g},sec={v['secondary']}" for f, v in filt_res.items())))
    say(f"VET {tid} visit={visit} {label}: n={len(y)} base_p={base['p']:.3g} prim={base['primary']} sec={base['secondary']} "
        f"halves_pass={vet_rows[-1]['half0_pass']}/{vet_rows[-1]['half1_pass']} flag_pass={vet_rows[-1]['flag_pass']} "
        f"uncorr_pass={vet_rows[-1]['uncorr_pass']} ls_pow={real_pow} scramble_p={p_scr}")

seen = set()
for r in prim.itertuples():
    k = (r.target_id, int(r.visit))
    if k not in seen:
        seen.add(k); vet_one(k[0], k[1], "primary")
for (tid, vis), _g in sec_tgt_groups.groupby(["target_id", "visit"]):
    vet_one(tid, int(vis), "secondary_target")
vet = pd.DataFrame(vet_rows)
vet.to_csv(f"{OUT}/vetting.csv", index=False)

# ============ scramble distribution: ensemble pooled groups ============
ens_pooled = gs[(gs.group == "pooled") & (gs.n >= 6) & (gs.tier == "ENS_COS")]
rng2 = np.random.default_rng(777)
sample_idx = rng2.choice(len(ens_pooled), size=min(200, len(ens_pooled)), replace=False)
scr_rows = []
for i in sample_idx:
    r = ens_pooled.iloc[int(i)]
    g = lc[(lc.target_id == r.target_id) & (lc.visit == int(r.visit)) & (~lc.excluded_exp)].sort_values("mjd")
    y, dy, t = make_y(g)
    real = ls_maxpower(t, y, dy)
    mx = []
    for _ in range(5):
        mx.append(ls_maxpower(t, rng2.permutation(y), dy))
    scr_rows.append(dict(target_id=r.target_id, visit=int(r.visit), real_power=real,
                         scr_max5=float(np.max(mx)), scr_frac_ge_real=float(np.mean(np.array(mx) >= real))))
scr = pd.DataFrame(scr_rows)
scr.to_csv(f"{OUT}/scrambles.csv", index=False)
say(f"scramble distribution: {len(scr)} ensemble pooled groups x5 scrambles; "
    f"median real_power={scr.real_power.median():.3f} median scr_max={scr.scr_max5.median():.3f}; "
    f"frac groups with real>=all5scrambles={(scr.scr_frac_ge_real==0).mean():.3f}")

# ============ injections ============
PERIODS_MIN = [5, 15, 45, 120, 360]
AMPS = [0.05, 0.10, 0.20, 0.40]
DEPTHS = [0.20, 0.40]
inj_rows = []
def inject_eval(star_groups, kind, amp_or_depth, period_min):
    """star_groups: list of (g_df) per visit (corrected, non-excluded). Returns (n_primary_testable, n_primary_rec, n_secondary_rec)."""
    nprim_test = nprim_rec = nsec_rec = 0
    P_d = period_min/1440.0
    for g in star_groups:
        med_vf = g.groupby("filt").flux_c.transform("median")
        base_med = med_vf.values
        t = g.mjd.values
        phase = rng.uniform(0, 2*np.pi)
        if kind == "sine":
            sig = amp_or_depth*np.sin(2*np.pi*t/P_d + phase)
        else:
            ph = ((t/P_d + phase/(2*np.pi)) % 1.0)
            sig = np.where(ph < 0.25, -amp_or_depth, 0.0)
        yinj = sig.copy()
        j = np.array([jitter.get((g.source.iloc[0], f), 0.0) for f in g.filt.values])
        dy = np.sqrt((g.err_c.values/base_med)**2 + j**2)
        s = chi2_screen(t, yinj, dy)
        if len(yinj) >= 6:
            nprim_test += 1
            if s["primary"]:
                nprim_rec += 1
        if s["secondary"]:
            nsec_rec += 1
    return nprim_test, nprim_rec, nsec_rec

for src, tiers in [("pm_cosmos", ["ENS_COS"]), ("pm_kepler", ["CTL_KEP"])]:
    stars = sorted(lc[(lc.source == src) & (lc.tier.isin(tiers))].target_id.unique())
    star_groups = []
    for tid in stars:
        gs_star = [g for _, g in lc[(lc.target_id == tid) & (~lc.excluded_exp)].groupby("visit") if len(g) >= 2]
        if gs_star:
            star_groups.append(gs_star)
    say(f"injections {src}: {len(star_groups)} ensemble stars with >=1 visit group n>=2")
    for kind, vals in [("sine", AMPS), ("box", DEPTHS)]:
        for P in PERIODS_MIN:
            for a in vals:
                npt = npr = nsr = 0; nstars_rec_any = 0
                for sgs in star_groups:
                    a1, a2, a3 = inject_eval(sgs, kind, a, P)
                    npt += a1; npr += a2; nsr += a3
                    if a2 > 0 or a3 > 0:
                        nstars_rec_any += 1
                inj_rows.append(dict(source=src, kind=kind, amplitude=a, period_min=P,
                                     n_stars=len(star_groups), n_primary_testable_groups=npt,
                                     n_primary_recovered=npr, n_secondary_recovered_groups=nsr,
                                     n_stars_recovered_any=nstars_rec_any))
                say(f"INJ {src} {kind} amp={a} P={P}min: stars={len(star_groups)} prim_testable={npt} "
                    f"prim_rec={npr} sec_rec_groups={nsr} stars_recovered={nstars_rec_any}")
inj = pd.DataFrame(inj_rows)
inj.to_csv(f"{OUT}/injections.csv", index=False)
with open(f"{OUT}/vet_log.txt", "w") as f:
    f.write("\n".join(log) + "\n")
say("DONE03")
