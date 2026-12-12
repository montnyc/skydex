"""TOI-Recall: Werden bekannte TOI-Transite in unseren Lichtkurven als Einzelereignis gefunden?

Aufruf: python3 recall.py CALDIR RUNDIR TOI.csv
Nutzt events.parquet, lc (inkl. Segmente aus den Chunks), badwindows.json.
Zählt je vorhergesagtem Transit (vollständig in Daten, Abstand > 0,25 d vom Rand):
  gefunden = bestandenes Ereignis (why None) innerhalb max(D/2, 0,1 d) + 3 sigma Ephemeride.
"""
import sys, os, json, glob
import numpy as np, pandas as pd

CAL, RUN, TOIF = sys.argv[1:4]
E = pd.read_parquet(os.path.join(CAL, 'events.parquet'))
BW = json.load(open(os.path.join(CAL, 'badwindows.json')))
toi = pd.read_csv(TOIF)
toi = toi[~toi['TFOPWG Disposition'].isin(['FP', 'FA'])]
toi = toi[toi['TESS Disposition'] != 'EB']
toi = toi[toi['Period (days)'].notna() & toi['Epoch (BJD)'].notna() & toi['Duration (hours)'].notna()]
toi['t0'] = toi['Epoch (BJD)'] - 2457000.0
tics = set(toi['TIC ID'].astype(int))

# Segmente je (tic, sector)
seg = {}
for d in sorted(glob.glob(os.path.join(RUN, 's0*'))):
    sec = int(os.path.basename(d)[1:])
    for f in glob.glob(os.path.join(d, 'c*.json')):
        x = json.load(open(f))
        for l in x['lc']:
            if l[0] in tics:
                seg[(l[0], sec)] = (l[1], l[2], l[7], l[5])

Eg = {k: g for k, g in E.groupby(['tic', 'sector'])}
rows = []
for _, r in toi.iterrows():
    tic = int(r['TIC ID'])
    P = float(r['Period (days)']); t0 = float(r['t0']); D = float(r['Duration (hours)']) / 24
    eP = float(r['Period (days) err']) if np.isfinite(r['Period (days) err']) else 0.0
    e0 = float(r['Epoch (BJD) err']) if np.isfinite(r['Epoch (BJD) err']) else 0.0
    dep = float(r['Depth (ppm)']) * 1e-6 if np.isfinite(r['Depth (ppm)']) else np.nan
    for (tt, sec), (cam, ccd, segs, sd6) in [(k, v) for k, v in seg.items() if k[0] == tic]:
        bad = BW.get(str(sec), {}).get(f'{cam}-{ccd}', [])
        for a, b in segs:
            if P <= 0:
                continue
            n0 = np.ceil((a + 0.25 + D / 2 - t0) / P); n1 = np.floor((b - 0.25 - D / 2 - t0) / P)
            for n in np.arange(n0, n1 + 1):
                tp = t0 + n * P
                sig = np.hypot(e0, abs(n) * eP)
                inbad = any(x0 <= tp <= x1 for x0, x1 in bad)
                g = Eg.get((tic, sec))
                found = False; anyev = False; snr = 0.0
                if g is not None:
                    m = np.abs(g.tc - tp) < max(D / 2, 0.1) + 3 * sig
                    anyev = bool(m.any())
                    if m.any():
                        snr = float(g.snr[m].max())
                    found = bool((m & g.why.isna()).any())
                snr_exp = dep / (sd6 * np.sqrt(6 / 24 / D)) if np.isfinite(dep) and sd6 and sd6 > 0 else np.nan
                rows.append(dict(toi=r['TOI'], tic=tic, sector=sec, tp=tp, P=P, D=D, dep=dep, sig=sig,
                                 inbad=inbad, found=found, anyev=anyev, snr=snr, snr_exp=snr_exp,
                                 tmag=r['TESS Mag']))
X = pd.DataFrame(rows)
X.to_parquet(os.path.join(CAL, 'recall.parquet'))
rep = {}
ok = X[(X.sig < 0.1)]
rep['n_transits'] = int(len(ok)); rep['n_toi'] = int(ok.toi.nunique())
rep['recall_all_transits'] = round(float(ok.found.mean()), 3)
nb = ok[~ok.inbad]
rep['recall_not_masked'] = round(float(nb.found.mean()), 3)
bins = [0, 5, 7.5, 10, 15, 25, 50, 1e9]
c = pd.cut(nb.snr_exp, bins)
rep['recall_vs_snr_exp'] = {str(k): [round(float(v['mean']), 3), int(v['size'])]
                            for k, v in nb.groupby(c, observed=False)['found'].agg(['mean', 'size']).iterrows()}
big = nb[nb.snr_exp >= 10]
rep['recall_snr_exp_ge10'] = round(float(big.found.mean()), 3) if len(big) else None
rep['n_snr_exp_ge10'] = int(len(big))
# TOI-Ebene: mindestens ein Transit gefunden (unter TOIs mit >=1 Transit snr_exp>=10)
g = big.groupby('toi').found.any()
rep['toi_level_recall_snr_exp_ge10'] = round(float(g.mean()), 3) if len(g) else None
rep['toi_level_n'] = int(len(g))
# nach Periode (kurze Perioden: nur die 8 stärksten Ereignisse je LC werden gespeichert -> Recall pro Transit unterschätzt)
for lo, hi in ((0, 3), (3, 10), (10, 1e9)):
    s_ = big[(big.P >= lo) & (big.P < hi)]
    rep[f'recall_snr_exp_ge10_P{lo}-{int(hi) if hi < 1e8 else "inf"}d'] = [round(float(s_.found.mean()), 3) if len(s_) else None, int(len(s_))]
# Ursachen für Nicht-Finden (snr_exp >= 10)
miss = big[~big.found]
rep['miss_any_event_but_cut'] = int(miss.anyev.sum())
rep['miss_no_event'] = int((~miss.anyev).sum())
json.dump(rep, open(os.path.join(CAL, 'recall.json'), 'w'), indent=1)
print(json.dumps(rep, indent=1))
