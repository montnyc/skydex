"""Build WD-candidate target list + per-exposure L4 light curves for muse_wdvar.
Thread limits FIRST. Read-only reuse of work/pm. Rules: work/muse_wdvar/RULES.md (frozen 2026-12-12 17:35 UTC).
Outputs: work/muse_wdvar/results/{targets.csv, lightcurves.parquet, build_log.txt,
epoch_inventory.csv, coverage_visit.csv, l4_verify.txt}
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import sys
sys.path.insert(0, "code")
import numpy as np
import pandas as pd
import pyarrow as pa
pa.set_cpu_count(1); pa.set_io_thread_count(1)
from scipy.spatial import cKDTree

ROOT = "."
OUT = f"{ROOT}/work/muse_wdvar/results"
os.makedirs(OUT, exist_ok=True)
log = []
def say(s):
    print(s, flush=True); log.append(str(s))

ARC = 3600.0
def sep_arcsec(ra1, dec1, ra2, dec2):
    a1, d1, a2, d2 = [np.radians(np.asarray(v, float)) for v in (ra1, dec1, ra2, dec2)]
    h = np.sin((d2-d1)/2)**2 + np.cos(d1)*np.cos(d2)*np.sin((a2-a1)/2)**2
    return np.degrees(2*np.arcsin(np.sqrt(np.clip(h, 0, 1))))*ARC

# ---------- verification (a): known Kepler CPM pair, arcsec units ----------
kep_all = pd.read_csv(f"{ROOT}/work/pm/kepler_p1/products/kepler_candidates.csv")
pair = kep_all[kep_all.name.isin(["Roman J190116.26+381809.4", "Roman J190116.41+381812.0"])]
if len(pair) == 2:
    d_pair = float(sep_arcsec(pair.rra.values[0], pair.rdec.values[0], pair.rra.values[1], pair.rdec.values[1]))
    say(f"KNOWN_PAIR sep(J190116.26+381809.4, J190116.41+381812.0) = {d_pair:.2f} arcsec (pm HANDOFF: 3.1 arcsec; tol +-0.3)")
else:
    say(f"KNOWN_PAIR WARNING: CPM pair rows found = {len(pair)}")

# ---------- targets ----------
targets = []
def add(tid, tier, name, ra, dec, source, role="target", extra=""):
    targets.append(dict(target_id=tid, tier=tier, name=str(name), ra=float(ra), dec=float(dec),
                        source=source, role=role, extra=str(extra)))

cos = pd.read_csv(f"{ROOT}/work/pm/cosmos/products/cosmos_candidates_final.csv")
for _, r in cos.iterrows():
    if r["cls"] == "WD":
        add(f"cos_{r['name']}", "C1", r["name"], r["ra"], r["dec"], "pm_cosmos",
            extra=f"cls=WD;known={r.get('known','')};rid={r.get('rid','')};F158={r.get('F158','')};F062={r.get('F062','')}")
    elif r["cls"] == "white dwarf or halo subdwarf (ambiguous)":
        add(f"cos_{r['name']}", "C2", r["name"], r["ra"], r["dec"], "pm_cosmos",
            extra=f"cls=WDambig;known={r.get('known','')};rid={r.get('rid','')}")
    else:
        add(f"cosctl_{r['name']}", "CTL_COSF", r["name"], r["ra"], r["dec"], "pm_cosmos", role="control",
            extra=f"cls={r['cls']};known={r.get('known','')}")

for _, r in kep_all.iterrows():
    if r["class"] == "white dwarf candidate":
        add(f"kep_{r['name']}", "K1", r["name"], r["rra"], r["rdec"], "pm_kepler",
            extra=f"class=white dwarf candidate;magF146={r.get('mag','')};mu={r.get('mu','')}")
    elif r["class"] == "white dwarf or extreme subdwarf candidate":
        add(f"kep_{r['name']}", "K1", r["name"], r["rra"], r["rdec"], "pm_kepler",
            extra=f"class=white dwarf or extreme subdwarf candidate;magF146={r.get('mag','')};mu={r.get('mu','')}")
    elif r["class"] == "disc dwarf":
        add(f"kepctl_{r['name']}", "CTL_KEP", r["name"], r["rra"], r["rdec"], "pm_kepler", role="control",
            extra=f"class=disc dwarf;magF146={r.get('mag','')}")

tg = pd.DataFrame(targets)
say(f"TARGET rows (targets+kepler/cosmos named controls, excl. ensemble) = {len(tg)}")
say(tg.groupby(["tier", "role"]).size().to_string())
tg.to_csv(f"{OUT}/targets_namely.csv", index=False)

# ---------- COSMOS ensemble from master (magnitude-matched, seeded) ----------
mast = pd.read_parquet(f"{ROOT}/work/pm/cosmos/roman_master.parquet",
                       columns=["rid", "ra", "dec", "mag_f158", "mag_f062", "ext", "ndet", "n_f158"])
rng = np.random.default_rng(20261212)
ens_rids = {}
tgt_mag = cos[cos.cls.isin(["WD", "white dwarf or halo subdwarf (ambiguous)"])]
cand_pool = mast[np.isfinite(mast.mag_f158.values) & (mast.n_f158.values >= 4) & (mast.ext.values <= 0.2)]
say(f"COSMOS master ensemble pool (finite mag_f158, n_f158>=4, ext<=0.2) = {len(cand_pool)} of {len(mast)}")
pool_mag = cand_pool.mag_f158.values; pool_rid = cand_pool.rid.values
pool_ra = cand_pool.ra.values; pool_dec = cand_pool.dec.values
chosen = {}
for _, r in tgt_mag.iterrows():
    m0 = float(r["F158"]) if pd.notna(r.get("F158")) else np.nan
    if not np.isfinite(m0):
        continue
    sel = np.where(np.abs(pool_mag - m0) <= 0.75)[0]
    if len(sel) == 0:
        continue
    pick = rng.choice(sel, size=min(5, len(sel)), replace=False)
    for p in pick:
        chosen.setdefault(int(pool_rid[p]), (float(pool_ra[p]), float(pool_dec[p]), m0))
say(f"COSMOS ensemble chosen unique rid = {len(chosen)} (cap 5/target, seeded)")
for rid, (ra, dec, m0) in sorted(chosen.items()):
    add(f"ens_{rid}", "ENS_COS", f"ens_rid{rid}", ra, dec, "pm_cosmos_ens", role="control",
        extra=f"rid={rid};matched_target_magF158={m0}")
tg = pd.DataFrame(targets)
say(f"TARGET rows total incl ensemble = {len(tg)}")
say(tg.groupby(["tier", "role"]).size().to_string())
tg.to_csv(f"{OUT}/targets.csv", index=False)

# ---------- epoch inventories ----------
cosexp = pd.read_csv(f"{ROOT}/work/pm/cosmos/exposures.csv")
inv = []
for (ep, fi), g in cosexp.groupby(["epoch", "filt"]):
    mj = np.sort(g.mjd.values)
    inv.append(dict(field="cosmos1049", visit=int(ep), filt=fi, n_exp=len(g),
                    mjd_min=float(mj.min()), mjd_max=float(mj.max()),
                    span_min=float((mj.max()-mj.min())*1440),
                    median_cadence_s=float(np.median(np.diff(mj))*86400) if len(mj) > 1 else np.nan))
pd.DataFrame(inv).to_csv(f"{OUT}/epoch_inventory.csv", index=False)
say("COSMOS epoch inventory:"); say(pd.DataFrame(inv).to_string())

foot = pd.read_csv(f"{ROOT}/work/pm/kepler1087/footprint_det.csv")
mjds = np.sort(foot.mjd.unique())
epoch_of_mjd = {}; ep = 0; prev = None; clusters = [[]]
for m in mjds:
    if prev is not None and m - prev > 2.0:
        ep += 1; clusters.append([])
    clusters[ep].append(float(m)); epoch_of_mjd[float(m)] = ep; prev = m
say(f"KEPLER distinct MJDs={len(mjds)} clusters(gap>2d) = {[(len(c), round(c[0],3), round(c[-1],3)) for c in clusters]}")
say(f"KEPLER exposures total (foot rows/18) = {len(foot)//18}; per-exposure parquets present check in build")

rows = []
def emit(tid, tier, source, filt, visit, mjd, exp, det, flux, err, sep, iflag, pflag):
    rows.append(dict(target_id=tid, tier=tier, source=source, filt=str(filt).lower(),
                     visit=int(visit), mjd=float(mjd), exp=str(exp),
                     det=int(det) if pd.notna(det) else -1,
                     flux=float(flux), err=float(err), sep=float(sep),
                     image_flags=int(iflag) if pd.notna(iflag) else -1,
                     psf_flags=int(pflag) if pd.notna(pflag) else -1))

MATCH_R = 1.0

# ---------- COSMOS via roman_det lab linkage ----------
det = pd.read_parquet(f"{ROOT}/work/pm/cosmos/roman_det.parquet")
say(f"COSMOS roman_det rows={len(det)} cols={list(det.columns)}")
mast_full = pd.read_parquet(f"{ROOT}/work/pm/cosmos/roman_master.parquet", columns=["rid", "ra", "dec", "xi", "eta"])
det_by_lab = {int(k): g for k, g in det.groupby("lab", sort=False)}
mast_by_rid = mast_full.set_index("rid")
cos_tg = tg[tg.source.isin(["pm_cosmos", "pm_cosmos_ens"])].reset_index(drop=True)
master_seps = []
for _, r in cos_tg.iterrows():
    if r.source == "pm_cosmos_ens":
        rid = int(r.target_id.split("_")[1]); msep = 0.0
    else:
        dra = (mast_full.ra.values - r.ra) * np.cos(np.radians(r.dec)) * 3600
        ddec = (mast_full.dec.values - r.dec) * 3600
        k = int(np.argmin(dra**2 + ddec**2)); msep = float(np.hypot(dra[k], ddec[k]))
        rid = int(mast_full.rid.values[k])
    master_seps.append(msep)
    g = det_by_lab.get(rid)
    if g is None or len(g) == 0:
        say(f"  COSMOS {r.target_id} tier={r.tier}: master sep={msep:.2f} rid={rid} NO det rows")
        continue
    mrow = mast_by_rid.loc[rid]
    for _, drow in g.iterrows():
        ie = int(drow.ie)
        if ie >= len(cosexp):
            continue
        e = cosexp.iloc[ie]
        flux = 10**((31.4 - float(drow.mag))/2.5) if pd.notna(drow.mag) else np.nan
        err = flux/float(drow.sn) if pd.notna(drow.sn) and float(drow.sn) else np.nan
        dsep = float(np.hypot(float(drow.xi)-float(mrow.xi), float(drow.eta)-float(mrow.eta)))
        emit(r.target_id, r.tier, "pm_cosmos", drow.filt, e.epoch, e.mjd, e.exp, drow.det,
             flux, err, dsep, drow.image_flags, drow.psf_flags)
say(f"COSMOS master-sep: median={np.median(master_seps):.3f} arcsec max={np.max(master_seps):.3f} n={len(master_seps)}")
say(f"After COSMOS LC rows={len(rows)}")
del det, det_by_lab

# ---------- COSMOS L4 verification (>=6 exp-det combos) ----------
verify_lines = []
try:
    import s3util
    done = 0; tried = set()
    cos_rows = [r for r in rows if r["tier"] in ("C1", "C2")]
    cache = {}
    for r in cos_rows:
        if done >= 6:
            break
        key = (r["exp"], r["det"], r["filt"])
        if key in tried:
            continue
        tried.add(key)
        expname, det, filt = r["exp"], int(r["det"]), r["filt"]
        base = expname.rsplit("_", 1)[0] if expname.rsplit("_", 1)[-1] in ("f062", "f158", "f146") else expname
        fkey = f"roman/public/1049/L4/{base}_wfi{det:02d}_{filt}_cat.parquet"
        dest = f"work/muse_wdvar/scratch_l4/{expname}_wfi{det:02d}_{filt}_cat.parquet"
        os.makedirs(os.path.dirname(dest), exist_ok=True)
        try:
            s3util.get(fkey, dest)
        except Exception as ex:
            verify_lines.append(f"FETCH_FAIL {fkey}: {ex}")
            continue
        try:
            c = pd.read_parquet(dest)
            trow = tg[tg.target_id == r["target_id"]].iloc[0]
            dd = sep_arcsec(c.ra_psf.values, c.dec_psf.values, trow.ra, trow.dec)
            k = int(np.argmin(dd))
            if dd[k] < 1.0:
                l4mag = 31.4 - 2.5*np.log10(float(c.psf_flux.values[k]))
                detmag = 31.4 - 2.5*np.log10(r["flux"])
                l4sn = float(c.psf_flux.values[k])/float(c.psf_flux_err.values[k])
                detsn = r["flux"]/r["err"] if r["err"] else np.nan
                verify_lines.append(f"VERIFY {expname} wfi{det:02d} {filt} target={r['target_id']} "
                                    f"sep={dd[k]:.3f} dmag={l4mag-detmag:+.4f} l4sn={l4sn:.2f} detsn={detsn:.2f} "
                                    f"snratio={l4sn/detsn:.3f}")
                done += 1
            else:
                verify_lines.append(f"VERIFY_NOMATCH {expname} wfi{det:02d} {filt} target={r['target_id']} nearest={dd[k]:.2f}")
        finally:
            cache[key] = dest
            if os.path.exists(dest):
                os.remove(dest)
    for L in verify_lines:
        say(L)
except Exception as ex:
    say(f"L4_VERIFY exception: {ex}")
with open(f"{OUT}/l4_verify.txt", "w") as f:
    f.write("\n".join(verify_lines) + "\n")

# ---------- Kepler via per-exposure parquets + footprint ----------
def point_in_quad(ra, dec, ras, decs):
    x = ra*np.cos(np.radians(dec)); y = dec
    xs = np.asarray(ras)*np.cos(np.radians(dec)); ys = np.asarray(decs)
    inside = False
    for i in range(len(xs)):
        j = (i-1) % len(xs)
        if ((ys[i] > y) != (ys[j] > y)) and (x < (xs[j]-xs[i])*(y-ys[i])/(ys[j]-ys[i]+1e-30) + xs[i]):
            inside = not inside
    return inside

kep_tg = tg[tg.source == "pm_kepler"].reset_index(drop=True)
ras_all = foot[["ra1", "ra2", "ra3", "ra4"]].values; decs_all = foot[["dec1", "dec2", "dec3", "dec4"]].values
ra_min = ras_all.min(axis=1)-0.05; ra_max = ras_all.max(axis=1)+0.05
dec_min = decs_all.min(axis=1)-0.05; dec_max = decs_all.max(axis=1)+0.05
exp_to_targets = {}
for ti, r in kep_tg.iterrows():
    cand = np.where((ra_min <= r.ra) & (r.ra <= ra_max) & (dec_min <= r.dec) & (r.dec <= dec_max))[0]
    for k in cand:
        if point_in_quad(r.ra, r.dec, ras_all[k], decs_all[k]):
            exp_to_targets.setdefault(str(foot.exp.values[k]), []).append(ti)
say(f"KEPLER unique exposures covering >=1 target/control = {len(exp_to_targets)}")
mjd_of_exp = foot.groupby("exp").mjd.first().to_dict()
missing = 0
for ei, (exp, tis) in enumerate(sorted(exp_to_targets.items())):
    path = f"{ROOT}/work/pm/kepler1087/roman/{exp}_f146.parquet"
    if not os.path.exists(path):
        missing += 1; continue
    t = pd.read_parquet(path, columns=["ra_psf", "dec_psf", "psf_flux", "psf_flux_err", "det", "image_flags", "psf_flags"])
    t = t[np.isfinite(t.ra_psf.values) & np.isfinite(t.dec_psf.values) &
          np.isfinite(t.psf_flux.values) & np.isfinite(t.psf_flux_err.values)].reset_index(drop=True)
    ras = kep_tg.ra.values[tis]; decs = kep_tg.dec.values[tis]
    dra = (t.ra_psf.values[:, None] - ras[None, :]) * np.cos(np.radians(decs))[None, :] * 3600
    ddec = (t.dec_psf.values[:, None] - decs[None, :]) * 3600
    d2 = dra**2 + ddec**2
    kk = np.argmin(d2, axis=0); dd = np.sqrt(d2[kk, np.arange(len(tis))])
    mjd = float(mjd_of_exp[exp]); visit = epoch_of_mjd[mjd]
    for j, ti in enumerate(tis):
        if dd[j] < MATCH_R:
            row = t.iloc[int(kk[j])]; r = kep_tg.iloc[ti]
            emit(r.target_id, r.tier, "pm_kepler", "f146", visit, mjd, exp, row.det,
                 row.psf_flux, row.psf_flux_err, dd[j], row.image_flags, row.psf_flags)
    if (ei+1) % 200 == 0:
        say(f"KEPLER processed {ei+1}/{len(exp_to_targets)} exposures, LC rows={len(rows)}")
say(f"KEPLER done missing_parquets={missing} LC rows total={len(rows)}")

lc = pd.DataFrame(rows)
lc["sn"] = lc.flux / lc.err
lc.to_parquet(f"{OUT}/lightcurves.parquet", index=False)
# coverage per target x visit x filter (counts only)
cov = lc.groupby(["target_id", "tier", "source", "visit", "filt"]).agg(
    n=("flux", "size"), med_flux=("flux", "median"), med_sep=("sep", "median"),
    med_fracerr=("err", lambda s: np.nan)).reset_index()
# med_fracerr computed properly below
lc2 = lc.assign(fe=lc.err/lc.flux)
cov2 = lc2.groupby(["target_id", "tier", "source", "visit", "filt"]).agg(
    n=("flux", "size"), med_flux=("flux", "median"), med_sep=("sep", "median"),
    med_fracerr=("fe", "median")).reset_index()
cov2.to_csv(f"{OUT}/coverage_visit.csv", index=False)
for name, bit in [("OTHER_BAD_PIXEL_bit30", 1 << 30), ("DO_NOT_USE_bit0", 1)]:
    frac_all = float(((lc.image_flags.values & bit) != 0).mean()) if len(lc) else np.nan
    m = lc.sn.values >= 10
    frac_s10 = float(((lc.image_flags.values[m] & bit) != 0).mean()) if m.sum() else np.nan
    say(f"FLAG {name}: fraction matched points={frac_all:.4f}; of sn>=10 ({int(m.sum())}) = {frac_s10:.4f}")
say(f"LC rows={len(lc)} targets with >=1 row={lc.target_id.nunique()} of {len(tg)}")
for tier in ["C1", "C2", "K1", "ENS_COS", "CTL_COSF", "CTL_KEP"]:
    sub = cov2[cov2.tier == tier]
    tgts = tg[tg.tier == tier]
    withrows = sub.target_id.nunique() if len(sub) else 0
    say(f"COVER tier={tier}: targets={len(tgts)} with>=1row={withrows} groups(visitxfilt) distribution n: "
        f"{sub.groupby('n').size().to_dict() if len(sub) else {}}")
with open(f"{OUT}/build_log.txt", "w") as f:
    f.write("\n".join(log) + "\n")
say("DONE01")
