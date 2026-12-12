"""Catalogue checks (RULES sec.7): Skydex match.py for passers; VSX/SIMBAD
via on-disk tables with PFAC-box coverage check, else Harvard TAP with a
control, failures recorded as NOT CHECKED. Writes results/catalogue_checks.log.
If no passers, Skydex/TAP per-object queries do not trigger (recorded);
on-disk coverage counts are still measured."""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import sys, glob, subprocess
import numpy as np, pandas as pd, requests

ROOT = "."; OUT = f"{ROOT}/work/muse_pfaceclipse/results"
log = []
def say(s): print(s, flush=True); log.append(str(s))
say("catalogue checks run 2026-12-12 (muse_pfaceclipse, RULES sec.7)")

bls = pd.read_csv(f"{OUT}/bls_real.csv")
passers = bls[bls.screen_pass == 1]
say(f"screen passers needing catalogue checks: {len(passers)}")

# --- on-disk VSX bycatch coverage of PFAC box ---
ra_lo, ra_hi, dec_lo, dec_hi = 263.0, 265.6, 72.8, 73.6
for pat in ["work/bulge/ext/vsx_*.tsv", "work/lmcvar/ext/vsx.tsv", "work/m13/ext/*", "work/highz/known/*"]:
    for fn in sorted(glob.glob(f"{ROOT}/{pat}")):
        if os.path.isdir(fn): continue
        try:
            head = open(fn, errors="ignore").readline().strip().split("\t")
            say(f"on-disk {fn}: header={head[:8]}")
            # try common column names
            df = pd.read_csv(fn, sep="\t", low_memory=False, nrows=2000000, usecols=lambda c: c.lower() in ("ra","raj2000","ra_j2000","dec","dej2000","dec_j2000"))
            if len(df.columns) >= 2:
                ra_c, dec_c = df.columns[0], df.columns[1]
                inb = int(((df[ra_c]>=ra_lo)&(df[ra_c]<=ra_hi)&(df[dec_c]>=dec_lo)&(df[dec_c]<=dec_hi)).sum())
                say(f"  rows read={len(df)} in PFAC box={inb} (ra col {ra_c}, dec col {dec_c})")
            else:
                say(f"  no RA/Dec columns recognised; rows={len(df)}")
        except Exception as e:
            say(f"on-disk {fn}: UNREADABLE {type(e).__name__}: {e}")

UA = {"User-Agent": "pfaceclipse-search/1.0"}

def simbad_tap(ra, dec, rad_deg=0.01):
    q = (f"SELECT TOP 5 main_id, ra, dec, otype FROM basic WHERE CONTAINS(CIRCLE('ICRS',{ra},{dec},{rad_deg}))=1")
    r = requests.get("https://simbad.harvard.edu/simbad/sim-tap/sync", params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, headers=UA, timeout=120)
    return r

# control first: Sirius must return rows
try:
    r = simbad_tap(101.287155, -16.716116)
    say(f"SIMBAD TAP control (Sirius): HTTP {r.status_code}, bytes={len(r.content)}, head={r.text[:200]!r}")
    control_ok = (r.status_code == 200 and "Sirius" in r.text or "SIR" in r.text.upper())
except Exception as e:
    control_ok = False; say(f"SIMBAD TAP control FAILED: {type(e).__name__}: {e}")
say(f"SIMBAD TAP control_ok={control_ok}")

def skydex(ra, dec, rid):
    try:
        p = subprocess.run([f"{ROOT}/.venv/bin/python", f"{ROOT}/code/skydex/match.py", str(ra), str(dec), "10"],
                           capture_output=True, text=True, timeout=300, cwd=ROOT)
        say(f"Skydex match rid {rid} ra={ra:.5f} dec={dec:.5f} rc={p.returncode}: {(p.stdout+p.stderr)[:800]}")
    except Exception as e:
        say(f"Skydex match rid {rid} FAILED: {type(e).__name__}: {e}")

try:
    vet = pd.read_csv(f"{OUT}/vet.csv") if os.path.exists(f"{OUT}/vet.csv") else passers
except Exception:
    vet = passers
targets = vet if len(passers) else bls.sort_values("snr_pow", ascending=False).head(5)
mode_note = "passers" if len(passers) else "top-5 SNR diagnostics (no passer triggers; diagnostic lookups only)"
say(f"catalogue lookups for: {mode_note}")
for r in targets.itertuples():
    skydex(float(r.ra), float(r.dec), int(r.rid))
    if control_ok and len(passers):
        try:
            rr = simbad_tap(float(r.ra), float(r.dec), rad_deg=10/3600)
            say(f"SIMBAD TAP rid {int(r.rid)}: HTTP {rr.status_code} bytes={len(rr.content)} head={rr.text[:300]!r}")
        except Exception as e:
            say(f"SIMBAD TAP rid {int(r.rid)} FAILED: {type(e).__name__}: {e}")
    elif len(passers):
        say(f"SIMBAD TAP rid {int(r.rid)}: NOT CHECKED (control failed)")

if len(passers) == 0:
    say("VSX: NOT CHECKED per-object (no passer triggers a query; on-disk coverage above; nothing sent to VSX)")
    say("SIMBAD: per-object NOT CHECKED (no passer); control attempt recorded above")
else:
    say("VSX: see on-disk coverage above; TAP VSX not attempted beyond SIMBAD TAP unless on-disk table covers PFAC (nothing sent to VSX)")

with open(f"{OUT}/catalogue_checks.log", "w") as f: f.write("\n".join(log) + "\n")
say("DONE04")
