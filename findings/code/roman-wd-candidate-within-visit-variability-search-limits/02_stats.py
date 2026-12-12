"""Per-visit ensemble offsets, jitter, within-visit chi2/LS statistics, frozen screen.
Rules: work/muse_wdvar/RULES.md frozen 2026-12-12 17:35 UTC + secondary-screen amendment ~17:45 UTC.
Outputs: results/{offsets.csv,jitter.csv,group_stats.csv,screen_passers.csv,stats_log.txt}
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

lc = pd.read_parquet(f"{OUT}/lightcurves.parquet")
tg = pd.read_csv(f"{OUT}/targets.csv")
say(f"LC rows loaded={len(lc)}")
usable = np.isfinite(lc.flux.values) & np.isfinite(lc.err.values) & (lc.err.values > 0) & (lc.sn.values >= 3) & (lc.sep.values < 1.0)
lc = lc[usable].copy()
say(f"usable points (sn>=3) = {len(lc)} of loaded")
for tier, g in lc.groupby("tier"):
    say(f"  tier={tier}: points={len(g)} targets={g.target_id.nunique()} median fracerr={np.median(g.err/g.flux):.4f} median sep={np.median(g.sep):.3f} arcsec")

ENS_TIERS = {"pm_cosmos": ["ENS_COS", "CTL_COSF"], "pm_kepler": ["CTL_KEP"]}
lc["is_ens"] = False
for src, tiers in ENS_TIERS.items():
    m = (lc.source == src) & (lc.tier.isin(tiers))
    lc.loc[m, "is_ens"] = True

# ---- per (star,visit,filt) median flux (raw) for ensemble offset reference ----
key = ["target_id", "visit", "filt"]
med = lc.groupby(key).flux.transform("median")
lc["med_vf"] = med
lc["ratio"] = lc.flux / lc.med_vf

# ---- ensemble offsets per (source,visit,filt,exp) ----
off_rows = []
off_map = {}
for (src, vis, filt, exp), g in lc[lc.is_ens].groupby(["source", "visit", "filt", "exp"]):
    r = g.ratio.values[np.isfinite(g.ratio.values)]
    n = len(r)
    off = float(np.median(r) - 1.0) if n >= 5 else np.nan
    if not np.isfinite(off):
        action = "insufficient_ensemble_no_correction"
    elif abs(off) < 0.02:
        action = "none"
    elif abs(off) < 0.10:
        action = "correct"
    else:
        action = "exclude"
    off_rows.append(dict(source=src, visit=int(vis), filt=filt, exp=exp, n_ens=n,
                         offset=off, action=action, mjd=float(g.mjd.iloc[0])))
    off_map[(src, int(vis), filt, exp)] = (off, action)
offs = pd.DataFrame(off_rows)
offs.to_csv(f"{OUT}/offsets.csv", index=False)
say(f"offsets: {len(offs)} exp cells; actions={offs.action.value_counts().to_dict()}")
big = offs[offs.action == "exclude"].sort_values("offset", key=lambda s: s.abs(), ascending=False)
if len(big):
    say("EXCLUDED cells (|off|>=0.10):"); say(big.head(30).to_string())
corr = offs[offs.action == "correct"]
if len(corr):
    say("CORRECTED cells (0.02<=|off|<0.10):"); say(corr.to_string())

def apply_offset(row):
    o, a = off_map.get((row.source, int(row.visit), row.filt, row.exp), (np.nan, "none"))
    if a == "correct":
        return row.flux/(1.0+o), row.err/(1.0+o), False
    if a == "exclude":
        return row.flux, row.err, True
    return row.flux, row.err, False

res = lc.apply(apply_offset, axis=1, result_type="expand")
lc["flux_c"] = res[0]; lc["err_c"] = res[1]; lc["excluded_exp"] = res[2]
say(f"points in excluded exposures = {int(lc.excluded_exp.sum())}")

# ---- jitter per (source,filt) from ensemble residuals about visit-filt medians (corrected) ----
med_c = lc.groupby(key).flux_c.transform("median")
lc["med_vf_c"] = med_c
ens = lc[lc.is_ens & (~lc.excluded_exp)].copy()
ens["resid"] = (ens.flux_c - ens.med_vf_c)/ens.med_vf_c
ens["dy"] = ens.err_c/ens.med_vf_c
jit_rows = []; jitter = {}
for (src, filt), g in ens.groupby(["source", "filt"]):
    r = g.resid.values[np.isfinite(g.resid.values)]
    dy = g.dy.values[np.isfinite(g.dy.values)]
    mad_sig = 1.4826*np.median(np.abs(r - np.median(r)))
    jit = float(np.sqrt(max(mad_sig**2 - np.median(dy)**2, 0.0)))
    jitter[(src, filt)] = jit
    jit_rows.append(dict(source=src, filt=filt, n=len(r), mad_sigma=float(mad_sig),
                         median_dy=float(np.median(dy)), jitter=jit))
pd.DataFrame(jit_rows).to_csv(f"{OUT}/jitter.csv", index=False)
say("JITTER:"); say(pd.DataFrame(jit_rows).to_string())

lc.to_parquet(f"{OUT}/lightcurves_corr.parquet", index=False)

# ---- group statistics ----
def ls_best(t, y, dy):
    """Return best period(days), power, A_sampled, phase_cov, fap_baluev(or nan). t in days."""
    from astropy.timeseries import LombScargle
    span = t.max()-t.min()
    if len(t) < 6 or span <= 0:
        return (np.nan,)*5
    cad = np.median(np.diff(np.sort(t)))
    pmin = max(2*cad, span/50.0); pmax = 2*span
    if pmax <= pmin:
        return (np.nan,)*5
    df = 1.0/(10*span)
    freqs = np.arange(1.0/pmax, 1.0/pmin + df, df)
    if len(freqs) > 4000:
        freqs = np.linspace(1.0/pmax, 1.0/pmin, 4000)
    try:
        ls = LombScargle(t, y, dy, fit_mean=True)
        power = ls.power(freqs, normalization="standard")
        k = int(np.argmax(power)); fbest = float(freqs[k]); pbest = float(power[k])
        # linear sin/cos fit at fbest (weighted) for A_sampled
        w = 1.0/dy**2
        X = np.c_[np.ones_like(t), np.cos(2*np.pi*fbest*t), np.sin(2*np.pi*fbest*t)]
        XtW = X.T * w
        beta = np.linalg.solve(XtW @ X, XtW @ y)
        ymod = X @ beta
        a_samp = float((ymod.max()-ymod.min())/2)
        phase = (t*fbest) % 1.0
        bins = np.unique((phase*10).astype(int))
        cov = len(bins)/10.0
        fap = np.nan
        if pbest >= 0.3:
            try:
                fap = float(ls.false_alarm_probability(pbest, method="baluev"))
            except Exception:
                fap = np.nan
        return 1.0/fbest, pbest, a_samp, cov, fap
    except Exception as e:
        return (np.nan,)*5

def group_stats(df_pts, src):
    """df_pts: points of one star-visit with flux_c/err_c (primary) - returns dict per group kind."""
    out = []
    df = df_pts[~df_pts.excluded_exp].copy()
    if len(df) == 0:
        return out
    groups = {}
    for filt, g in df.groupby("filt"):
        groups[f"filt:{filt}"] = g
    groups["pooled"] = df
    for gname, g in groups.items():
        # y per point: normalise by per-(visit,filt) median of corrected flux
        med_vf = g.groupby("filt").flux_c.transform("median")
        y = (g.flux_c.values/med_vf.values) - 1.0
        jit = np.array([jitter.get((src, f), 0.0) for f in g.filt.values])
        dy = np.sqrt((g.err_c.values/med_vf.values)**2 + jit**2)
        t = g.mjd.values
        n = len(y)
        if n < 2:
            continue
        w = 1.0/dy**2
        ybar = np.sum(w*y)/np.sum(w)
        chi2 = float(np.sum(w*(y-ybar)**2)); dof = n-1
        pval = float(stats.chi2.sf(chi2, dof)) if dof > 0 else np.nan
        frac_range = float((y.max()-y.min())/2)
        dev = (y-ybar)/dy
        imax = int(np.argmax(np.abs(dev)))
        sgn = np.sign(dev[imax])
        n_dev_same = int(np.sum((dev*sgn) > 3.5))
        maxdev = float(np.abs(dev[imax]))
        is_pooled = (gname == "pooled")
        primary = False; secondary = False
        if is_pooled:
            primary = (n >= 6 and pval < 1e-4 and frac_range >= 0.15 and n_dev_same >= 2)
        else:
            primary = (n >= 4 and pval < 1e-4 and frac_range >= 0.15 and n_dev_same >= 2)
        secondary = (n >= 2 and pval < 1e-5 and frac_range >= 0.15 and maxdev > 4.0)
        P = pw = A = cov = fap = np.nan
        if is_pooled and n >= 6:
            P, pw, A, cov, fap = ls_best(t, y, dy)
        out.append(dict(group=gname, n=n, chi2=chi2, dof=dof, p=pval, frac_range=frac_range,
                        n_dev_same=n_dev_same, maxdev_sigma=maxdev, primary_pass=bool(primary),
                        secondary_pass=bool(secondary), ls_period_min=P*1440 if np.isfinite(P) else np.nan,
                        ls_power=pw, ls_A_sampled=A, ls_phase_cov=cov, ls_fap=fap,
                        span_min=float((t.max()-t.min())*1440),
                        med_cadence_s=float(np.median(np.diff(np.sort(t)))*86400) if n > 1 else np.nan))
    return out

tier_of = tg.set_index("target_id")["tier"].to_dict()
role_of = tg.set_index("target_id")["role"].to_dict()
name_of = tg.set_index("target_id")["name"].to_dict()
all_rows = []
for tid, g in lc.groupby("target_id"):
    src = g.source.iloc[0]
    for vis, gv in g.groupby("visit"):
        for s in group_stats(gv, src):
            s.update(dict(target_id=tid, tier=tier_of.get(tid, ""), role=role_of.get(tid, ""),
                          name=name_of.get(tid, ""), source=src, visit=int(vis)))
            all_rows.append(s)
gs = pd.DataFrame(all_rows)
gs.to_csv(f"{OUT}/group_stats.csv", index=False)
say(f"group_stats rows={len(gs)}")

for tier in ["C1", "C2", "K1", "ENS_COS", "CTL_COSF", "CTL_KEP"]:
    sub = gs[gs.tier == tier]
    if len(sub) == 0:
        say(f"tier {tier}: no groups"); continue
    prim = sub[sub.primary_pass]; sec = sub[sub.secondary_pass]
    say(f"tier {tier}: groups={len(sub)} targets={sub.target_id.nunique()} "
        f"primary_pass_groups={len(prim)} (targets={prim.target_id.nunique() if len(prim) else 0}) "
        f"secondary_pass_groups={len(sec)} (targets={sec.target_id.nunique() if len(sec) else 0}) "
        f"testable_primary={int(((sub.group=='pooled')&(sub.n>=6)).sum() + ((sub.group!='pooled')&(sub.n>=4)).sum())}")

prim_targets = gs[gs.primary_pass]
sec_targets = gs[gs.secondary_pass & (~gs.primary_pass)]
prim_targets.to_csv(f"{OUT}/screen_passers_primary.csv", index=False)
sec_targets.to_csv(f"{OUT}/screen_passers_secondary.csv", index=False)
if len(prim_targets):
    say("PRIMARY PASSERS:"); say(prim_targets.to_string())
if len(sec_targets):
    say(f"SECONDARY-ONLY PASSERS ({len(sec_targets)} groups):")
    say(sec_targets.to_string())

# per-target visit counts of passes (primary+secondary) for targets
tgt = gs[gs.tier.isin(["C1", "C2", "K1"])]
summ = tgt.groupby(["target_id", "tier"]).agg(
    n_groups=("group", "size"),
    n_primary_visits=("visit", lambda s: np.nan),
    ).reset_index()
rows = []
for tid, g in tgt.groupby("target_id"):
    rows.append(dict(target_id=tid, tier=g.tier.iloc[0],
                     primary_visits=sorted(set(g[g.primary_pass].visit)),
                     secondary_visits=sorted(set(g[g.secondary_pass].visit)),
                     any_pass_visits=sorted(set(g[g.primary_pass | g.secondary_pass].visit))))
pd.DataFrame(rows).to_csv(f"{OUT}/target_pass_visits.csv", index=False)
with open(f"{OUT}/stats_log.txt", "w") as f:
    f.write("\n".join(log) + "\n")
say("DONE02")
