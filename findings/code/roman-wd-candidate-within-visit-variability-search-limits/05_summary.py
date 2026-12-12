"""Summary numbers, figures, tables bundle and Skydex limits entry for muse_wdvar.
Run from project root. Outputs: work/muse_wdvar/results/summary.txt, figs/*.png,
skydex/muse_wdvar/<id>/{<id>.md,*.png,tables.txt}
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = "."; OUT = f"{ROOT}/work/muse_wdvar/results"; FIGS = f"{ROOT}/work/muse_wdvar/figs"
os.makedirs(FIGS, exist_ok=True)
EID = "roman-wd-candidate-within-visit-variability-search-limits"
SDIR = f"{ROOT}/skydex/muse_wdvar/{EID}"
os.makedirs(SDIR, exist_ok=True)
lines = []
def say(s):
    print(s, flush=True); lines.append(str(s))

tg = pd.read_csv(f"{OUT}/targets.csv")
lc = pd.read_parquet(f"{OUT}/lightcurves_corr.parquet")
gs = pd.read_csv(f"{OUT}/group_stats.csv")
cov = pd.read_csv(f"{OUT}/coverage_visit.csv")
vet = pd.read_csv(f"{OUT}/vetting.csv")
inj = pd.read_csv(f"{OUT}/injections.csv")
pix = pd.concat([pd.read_csv(f"{OUT}/vet_pixel_kepler.csv"), pd.read_csv(f"{OUT}/vet_pixel_cosmos.csv")], ignore_index=True)
lat = pd.concat([pd.read_csv(f"{OUT}/vet_latent_kepler.csv"), pd.read_csv(f"{OUT}/vet_latent_cosmos.csv")], ignore_index=True)
offs = pd.read_csv(f"{OUT}/offsets.csv"); jit = pd.read_csv(f"{OUT}/jitter.csv")

def uniq_tier(tier):
    sub = gs[gs.tier == tier]
    prim_visits = sub[sub.primary_pass].groupby(["target_id", "visit"]).ngroups if sub.primary_pass.any() else 0
    sec_visits = sub[sub.secondary_pass].groupby(["target_id", "visit"]).ngroups if sub.secondary_pass.any() else 0
    testable = sub[((sub.group == "pooled") & (sub.n >= 6)) | ((sub.group != "pooled") & (sub.n >= 4))]
    test_visits = testable.groupby(["target_id", "visit"]).ngroups if len(testable) else 0
    sec_testable = sub[sub.n >= 2]
    sec_test_visits = sec_testable.groupby(["target_id", "visit"]).ngroups if len(sec_testable) else 0
    return dict(groups=len(sub), prim_groups=int(sub.primary_pass.sum()), prim_visits=int(prim_visits),
                prim_targets=int(sub[sub.primary_pass].target_id.nunique()),
                sec_groups=int(sub.secondary_pass.sum()), sec_visits=int(sec_visits),
                sec_targets=int(sub[sub.secondary_pass].target_id.nunique()),
                testable_visits=int(test_visits), sec_testable_visits=int(sec_test_visits))

say("=== SUMMARY muse_wdvar ===")
for tier in ["C1", "C2", "K1", "ENS_COS", "CTL_COSF", "CTL_KEP"]:
    u = uniq_tier(tier)
    say(f"tier {tier}: {u}")
for tier in ["C1", "C2", "K1"]:
    sub = lc[lc.tier == tier]
    say(f"tier {tier}: points={len(sub)} targets={sub.target_id.nunique()} median_fracerr={np.median(sub.err/sub.flux):.4f} "
        f"median_mag={31.4-2.5*np.log10(np.median(sub.flux)):.2f}")
say(f"offsets actions: {offs.action.value_counts().to_dict()} (cells={len(offs)})")
say("jitter:"); say(jit.to_string())
K1SEC = ["kep_Roman J185701.25+455614.0", "kep_Roman J185834.14+460552.2", "kep_Roman J192059.92+511523.9",
         "kep_Roman J192245.93+504553.4", "kep_Roman J192540.53+415105.1", "kep_Roman J192734.48+411755.2",
         "kep_Roman J193346.32+411037.1"]
pix_summ = {}
for tid, g in pix.groupby("target_id"):
    cats = g.cat_flux.values; apers = g.pixel_aper.values
    ok = np.isfinite(apers)
    if ok.sum() >= 2:
        c2, a2 = cats[ok], apers[ok]
        imax, imin = int(np.argmax(c2)), int(np.argmin(c2))
        cf = (c2[imax]-c2[imin])/c2[imin] if c2[imin] > 0 else np.nan
        pf = (a2[imax]-a2[imin])/a2[imin] if a2[imin] > 0 else np.nan
        ratio = pf/cf if cf else np.nan
    else:
        cf = pf = ratio = np.nan
    pix_summ[tid] = (cf, pf, ratio)
    say(f"PIXSUM {tid}: cat_frac={cf:.3f} pix_frac={pf:.3f} ratio={ratio:.3f} pass_ratio={bool(np.isfinite(ratio) and 0.5<=ratio<=1.5)}")
latmax = lat.groupby("target_id").latent_frac_of_dev.max()
for tid, v in latmax.items():
    say(f"LATENT {tid}: max latent_frac_of_dev={v:.2g}")
say("INJECTIONS (primary recovery, COSMOS):")
sub = inj[inj.source == "pm_cosmos"]
for r in sub.itertuples():
    say(f"  {r.kind} amp={r.amplitude} P={r.period_min}min prim {r.n_primary_recovered}/{r.n_primary_testable_groups} sec_groups={r.n_secondary_recovered_groups} stars_any={r.n_stars_recovered_any}/{r.n_stars}")
say("INJECTIONS (secondary recovery, Kepler):")
sub = inj[inj.source == "pm_kepler"]
for r in sub.itertuples():
    say(f"  {r.kind} amp={r.amplitude} P={r.period_min}min sec_groups={r.n_secondary_recovered_groups} stars_any={r.n_stars_recovered_any}/{r.n_stars}")

# ---------- figure 1: K1 secondary passers ----------
fig, axes = plt.subplots(2, 4, figsize=(11, 4.6), sharey=True)
axes = axes.ravel()
for ax, tid in zip(axes, K1SEC):
    g = lc[lc.target_id == tid].sort_values("mjd")
    for vis, col in [(0, "#257de0"), (1, "#e07b25")]:
        gv = g[g.visit == vis]
        if len(gv):
            ax.scatter((gv.mjd.values-gv.mjd.values.min())*1440, gv.flux_c.values/np.median(gv.flux_c.values),
                       c=col, s=28, label=f"visit {vis}")
    ax.axhline(1.0, color="gray", lw=0.7)
    ax.set_title(tid.replace("kep_Roman ", ""), fontsize=8)
    ax.tick_params(labelsize=7)
axes[7].axis("off")
axes[7].text(0.02, 0.92, "Kepler F146 secondary-screen passers\n(all in visit 0 only):\nflux / visit median vs minutes.\nVisit 1 (orange) shows no\nmatching excursion. Four of seven\nfail the pixel ratio test.", fontsize=8, va="top")
fig.suptitle("muse_wdvar: the 7 Kepler secondary-screen passers (unresolved, not variables)", fontsize=10)
fig.tight_layout()
fig.savefig(f"{FIGS}/k1_secondary_passers.png", dpi=130)
plt.close(fig)

# ---------- figure 2: injection recovery ----------
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
ax = axes[0]
for (kind, amp), col in [(("sine", 0.2), "#257de0"), (("sine", 0.4), "#1a5fb4"), (("box", 0.4), "#e07b25")]:
    s = inj[(inj.source == "pm_cosmos") & (inj.kind == kind) & (inj.amplitude == amp)].sort_values("period_min")
    ax.plot(s.period_min, s.n_primary_recovered/s.n_primary_testable_groups, "o-", color=col, label=f"{kind} {amp}")
ax.set_xscale("log"); ax.set_xlabel("injected period (min)"); ax.set_ylabel("primary-screen recovery (COSMOS)")
ax.set_title("COSMOS within-visit recovery", fontsize=10); ax.legend(fontsize=8); ax.grid(alpha=0.3)
ax = axes[1]
for (kind, amp), col in [(("sine", 0.2), "#257de0"), (("sine", 0.4), "#1a5fb4"), (("box", 0.4), "#e07b25")]:
    s = inj[(inj.source == "pm_kepler") & (inj.kind == kind) & (inj.amplitude == amp)].sort_values("period_min")
    nv = 508  # secondary-testable control visit-groups approx; use stars_any/n_stars instead
    ax.plot(s.period_min, s.n_stars_recovered_any/s.n_stars, "o-", color=col, label=f"{kind} {amp}")
ax.set_xscale("log"); ax.set_xlabel("injected period (min)"); ax.set_ylabel("fraction recovered (>=1 visit)")
ax.set_title("Kepler secondary-screen recovery", fontsize=10); ax.legend(fontsize=8); ax.grid(alpha=0.3)
fig.suptitle("Injections into ensemble light curves (frozen screen; sinusoid semi-amplitude / box depth)", fontsize=10)
fig.tight_layout()
fig.savefig(f"{FIGS}/injection_recovery.png", dpi=130)
plt.close(fig)
say(f"figures written to {FIGS}")

# ---------- tables bundle ----------
def df_txt(df, name):
    return f"### {name}\n" + df.to_string(index=False) + "\n"
tab_parts = []
tab_parts.append(df_txt(tg.groupby(["tier", "role"]).size().reset_index(name="n"), "targets.csv (tier,role counts)"))
ep = pd.read_csv(f"{OUT}/epoch_inventory.csv")
tab_parts.append(df_txt(ep, "epoch_inventory.csv (COSMOS)"))
tab_parts.append(df_txt(jit, "jitter.csv"))
tab_parts.append(df_txt(offs.groupby(["source", "action"]).size().reset_index(name="n_cells"), "offsets.csv summary by action"))
prim_t = gs[gs.primary_pass & gs.tier.isin(["C1", "C2", "K1"])]
tab_parts.append(df_txt(prim_t if len(prim_t) else pd.DataFrame([{"note": "no primary-screen passes among C1/C2/K1 targets"}]), "screen_passers_primary.csv (targets)"))
sec_t = gs[gs.secondary_pass & gs.tier.isin(["C1", "C2", "K1"])].drop_duplicates(["target_id", "visit", "group"])
tab_parts.append(df_txt(sec_t, "screen_passers_secondary.csv (targets, deduplicated filt/pooled)"))
tab_parts.append(df_txt(vet, "vetting.csv (catalogue vetting of passers)"))
tab_parts.append(df_txt(pix, "vet_pixel.csv (pixel spot-checks)"))
tab_parts.append(df_txt(lat.groupby("target_id").agg(max_latent_frac=("latent_frac_of_dev", "max"), n=("latent_frac_of_dev", "size")).reset_index(),
                         "vet_latent.csv summary (max latent fraction of deviation per passer)"))
tab_parts.append(df_txt(inj, "injections.csv"))
scr = pd.read_csv(f"{OUT}/scrambles.csv")
tab_parts.append(df_txt(pd.DataFrame([dict(n_groups=len(scr), median_real_power=float(scr.real_power.median()),
                                            median_scr_max5=float(scr.scr_max5.median()),
                                            frac_real_beats_all5=float((scr.scr_frac_ge_real == 0).mean()))]),
                        "scrambles.csv summary (186 COSMOS ensemble pooled groups x 5 time scrambles)"))
with open(f"{SDIR}/tables.txt", "w") as f:
    f.write("\n".join(tab_parts))
for fn in ["k1_secondary_passers.png", "injection_recovery.png"]:
    import shutil; shutil.copy(f"{FIGS}/{fn}", f"{SDIR}/{fn}")
say("tables.txt and figures copied to skydex dir")
with open(f"{OUT}/summary.txt", "w") as f:
    f.write("\n".join(lines) + "\n")
say("DONE05")
