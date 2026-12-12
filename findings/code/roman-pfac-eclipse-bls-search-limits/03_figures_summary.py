"""Figures + summary numbers (RULES sec.8). Screen plane, injection recovery
vs deepvar sine, folded curves for passers (or top single-event diagnostics
labelled as such). Writes results/summary.txt."""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = "."; SRC = f"{ROOT}/work/muse_deepvar/results"; OUT = f"{ROOT}/work/muse_pfaceclipse/results"
FIG = f"{ROOT}/work/muse_pfaceclipse/figs"; os.makedirs(FIG, exist_ok=True)
lines = []
def say(s): print(s, flush=True); lines.append(str(s))

real = pd.read_csv(f"{OUT}/bls_real.csv"); scr = pd.read_csv(f"{OUT}/bls_scramble.csv"); inv = pd.read_csv(f"{OUT}/bls_inverted.csv")
inj = pd.read_csv(f"{OUT}/injections_bls.csv")
dv_ecl = pd.read_csv(f"{SRC}/injections_eclipse.csv")

for name, d in [("real", real), ("scramble", scr), ("inverted", inv)]:
    say(f"{name}: n={len(d)} screen_pass={int(d.screen_pass.sum())} single_diag={int(d.single_event_diag.sum())} "
        f"maxSNR={d.snr_pow.max():.2f} p99SNR={d.snr_pow.quantile(0.99):.2f} maxdepth={d.depth.max():.3f}")
    if int(d.screen_pass.sum()):
        say(" passers: " + "; ".join(f"rid{int(r.rid)}(P{r.P_best:.3f},SNR{r.snr_pow:.1f},d{r.depth:.2f},ndates{int(r.n_dates_in)})" for r in d[d.screen_pass==1].itertuples()))

# injection recovery table
g = inj.groupby(["P_inj", "duty_inj", "depth_inj"]).agg(n=("screen_pass", "size"), npass=("screen_pass", "sum"),
    nprec=("period_precise", "sum"), nharm=("harmonic", "sum")).reset_index()
g["pass_frac"] = g.npass/g.n; g["prec_frac"] = g.nprec/g.n
g.to_csv(f"{OUT}/injection_recovery.csv", index=False)
say("\nINJECTION RECOVERY (BLS frozen screen):")
say(g.to_string(index=False))
# direct comparison vs deepvar sine (duty 0.05)
say("\nDIRECT COMPARISON vs deepvar sine (duty 0.05, depth 0.5/0.3):")
dv = dv_ecl.groupby(["period_inj" if "period_inj" in dv_ecl else "P_inj", "A_inj"]).agg(n=("screen_pass","size"), npass=("screen_pass","sum"), nprec=("period_recovered","sum")).reset_index()
say("deepvar sine:\n" + dv.to_string(index=False))
for _, rr in g[(g.duty_inj == 0.05) & (g.P_inj.isin([1.7, 3.5, 9.0]))].iterrows():
    say(f"BLS P={rr.P_inj} duty=0.05 depth={rr.depth_inj}: pass {rr.pass_frac:.3f} ({int(rr.npass)}/{int(rr.n)}) precise {rr.prec_frac:.3f} harmonic {rr.nharm/int(rr.n):.3f}")

# diagnostic decomposition (NOT a frozen cut): SNR/depth-only layer of injections
inj2 = inj.copy(); inj2["snrdepth"] = ((inj2.snr_pow>=10)&(inj2.depth>=0.20)&(inj2.depth_snr>=10)).astype(int)
gd = inj2.groupby(["P_inj","duty_inj","depth_inj"])["snrdepth"].mean().reset_index()
say("\nDIAGNOSTIC decomposition (post-hoc, not a cut): fraction passing SNR>=10+depth>=0.20+depth_snr>=10 only:")
say(gd.to_string(index=False))
# 95% limits from pass efficiency if zero claim-ready (Poisson 3.0 expected)
_nclaim = 0
try:
    _vet = pd.read_csv(f"{OUT}/vet.csv"); _nclaim = int(_vet.claim_ready.sum()) if len(_vet) else 0
except Exception:
    _nclaim = int(real.screen_pass.sum())
if _nclaim == 0:
    say("\n95% LIMITS (0 claim-ready, Poisson <3.0 expected / (2649*eff_pass); eff_pass is the frozen-screen injection pass fraction, vetting assumed passed by a true eclipse):")
    for _, rr in g.iterrows():
        eff = rr.pass_frac
        lim = 3.0/(2649*eff) if eff > 0 else np.inf
        say(f" P={rr.P_inj} duty={rr.duty_inj} depth={rr.depth_inj}: eff_pass={eff:.3f} eff_precise={rr.prec_frac:.3f} fraction<{lim*100:.3f}% (pass-based)")

# --- figures ---
# 1 screen plane
fig, ax = plt.subplots(figsize=(7, 5))
for d, lab, col, mk in [(scr, "scrambled", "tab:orange", "x"), (inv, "inverted", "tab:green", "^"), (real, "real", "tab:blue", ".")]:
    ax.scatter(d.depth, d.snr_pow, s=28 if lab!="real" else 10, c=col, marker=mk, alpha=0.6, label=f"{lab} (n={len(d)}, pass={int(d.screen_pass.sum())})")
ax.axhline(10, color="k", ls="--", lw=1); ax.axvline(0.20, color="k", ls="--", lw=1)
ax.set_xlabel("BLS depth (fractional)"); ax.set_ylabel("BLS SNR power"); ax.set_title("PFAC BLS screen: real vs controls (frozen cuts dashed)")
ax.set_xlim(-0.05, 1.05); ax.set_ylim(0, max(real.snr_pow.max(), scr.snr_pow.max(), inv.snr_pow.max())*1.05)
ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(f"{FIG}/screen_plane.png", dpi=150); plt.close(fig)

# 2 injection recovery bars: direct configs BLS pass/precise vs deepvar sine pass/precise
fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
for ax, depth in zip(axes, [0.5, 0.3]):
    Ps = [1.7, 3.5, 9.0]; bls_p = []; bls_prec = []; sine_p = []; sine_prec = []
    for P in Ps:
        rr = g[(g.P_inj==P) & (g.duty_inj==0.05) & (g.depth_inj==depth)]
        bls_p.append(float(rr.pass_frac.iloc[0]) if len(rr) else 0); bls_prec.append(float(rr.prec_frac.iloc[0]) if len(rr) else 0)
        dd = dv_ecl[(dv_ecl.P_inj==P) & (dv_ecl.A_inj==depth)]
        sine_p.append(dd.screen_pass.mean() if len(dd) else 0); sine_prec.append(dd.period_recovered.mean() if len(dd) else 0)
    x = np.arange(len(Ps)); w = 0.2
    ax.bar(x-1.5*w, sine_p, w, label="deepvar sine pass"); ax.bar(x-0.5*w, sine_prec, w, label="deepvar sine precise")
    ax.bar(x+0.5*w, bls_p, w, label="BLS pass"); ax.bar(x+1.5*w, bls_prec, w, label="BLS precise")
    ax.set_xticks(x, [str(p) for p in Ps]); ax.set_xlabel("injected period (d)"); ax.set_title(f"duty 0.05, depth {depth}")
    ax.set_ylim(0, 1.05); ax.grid(axis="y", alpha=0.3)
axes[0].set_ylabel("fraction of 150 injections"); axes[0].legend(fontsize=8)
fig.suptitle("Eclipse injection recovery: BLS (this search) vs deepvar sine screen")
fig.tight_layout(); fig.savefig(f"{FIG}/injection_recovery.png", dpi=150); plt.close(fig)

# 3 folded curves: passers if any, else top-5 single-event diagnostics (labelled NOT candidates)
lc = pd.read_parquet(f"{SRC}/lightcurves.parquet")
off = pd.read_csv(f"{SRC}/ensemble_offsets.csv")
corr = {(r.date, r.filt): (r.offset if abs(r.offset) >= 0.02 else 0.0) for r in off.itertuples()}
lc["c"] = [corr.get((d, f), 0.0) for d, f in zip(lc.date.values, lc.filt.values)]
lc["fluxc"] = lc.flux.values/(1+lc.c.values)
med = lc.groupby(["rid", "filt"], observed=True)["fluxc"].transform("median")
lc["y"] = lc.fluxc.values/med.values - 1.0
jit = pd.read_csv(f"{SRC}/jitter.csv").set_index("filt")["jitter"].to_dict()

show = real[real.screen_pass==1].sort_values("snr_pow", ascending=False)
label = "passer"
if len(show) == 0:
    show = real[real.single_event_diag==1].sort_values("snr_pow", ascending=False).head(6)
    label = "single-event DIAGNOSTIC (not a candidate)"
say(f"\nfolded figure shows {len(show)} curves ({label})")
if len(show):
    fig, axes = plt.subplots(len(show), 1, figsize=(8, 2.6*len(show)), squeeze=False)
    for ax, r in zip(axes[:, 0], show.itertuples()):
        gg = lc[lc.rid == r.rid]
        ph = ((gg.mjd.values - r.transit_time)/r.P_best) % 1.0
        cen = ((gg.mjd.values - r.transit_time + 0.5*r.P_best) % r.P_best) - 0.5*r.P_best
        inm = np.abs(cen) <= 0.5*r.duration
        ax.scatter(ph[~inm], gg.y.values[~inm], s=8, c="tab:blue", alpha=0.7, label="out")
        ax.scatter(ph[inm], gg.y.values[inm], s=22, c="tab:red", marker="x", label="in-eclipse box")
        ax.axhline(0, color="k", lw=0.8); ax.axhline(-r.depth, color="tab:red", lw=0.8, ls="--")
        ax.set_xlim(0, 1); ax.set_xlabel("phase"); ax.set_ylabel("fractional flux - 1")
        ax.set_title(f"rid {int(r.rid)} P={r.P_best:.4f} SNR={r.snr_pow:.1f} depth={r.depth:.3f} n_in={int(r.n_in)} dates_in={int(r.n_dates_in)} [{label}]", fontsize=9)
        ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(f"{FIG}/folded_curves.png", dpi=150); plt.close(fig)

with open(f"{OUT}/summary.txt", "w") as f: f.write("\n".join(lines) + "\n")
say("DONE03 summary+figs written")
