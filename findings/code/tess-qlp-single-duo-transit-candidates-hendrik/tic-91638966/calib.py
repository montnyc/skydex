"""Kalibrierung: Injektion/Wiederfindung, Nullkontrolle (invertierte LC), TOI-Recall,
und Sammeln der bestandenen Ereignisse je Stern.

Aufruf: python3 calib.py RUNDIR OUTDIR [SNRMIN]
"""
import sys, os, json, glob, collections
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import agg

RUN, OUT = sys.argv[1], sys.argv[2]
SNRMIN = float(sys.argv[3]) if len(sys.argv) > 3 else 7.5
WORK = os.path.dirname(os.path.abspath(RUN))
os.makedirs(OUT, exist_ok=True)

secs = sorted(glob.glob(os.path.join(RUN, 's0*')))
ev_rows, null_rows, inj_rows, lc_rows = [], [], [], []
bwsave = {}
for d in secs:
    sec = int(os.path.basename(d)[1:])
    R = agg.load_sector(d)
    if not R['lc']:
        continue
    BW = agg.bad_windows(R)
    nb = sum(int(b.sum()) for b in BW['bad'].values())
    bwsave[sec] = {f'{k[0]}-{k[1]}': [[float(BW['edges'][i]), float(BW['edges'][i + 1])] for i in np.where(b)[0]]
                   for k, b in BW['bad'].items()}
    for e in R['ev']:
        e['sector'] = sec; e['why'] = agg.reason(e, BW, SNRMIN); ev_rows.append(e)
    for e in R['null']:
        e['sector'] = sec; e['why'] = agg.reason(e, BW, SNRMIN); null_rows.append(e)
    for i in R['inj']:
        m = i.pop('m')
        i['sector'] = sec
        if m:
            m['cam'] = i['cam']; m['ccd'] = i['ccd']
            i['snr'] = m['snr']; i['why'] = agg.reason(m, BW, SNRMIN)
            i['dur_found'] = m['dur']; i['dep_found'] = m['depth']
        else:
            i['snr'] = 0.0; i['why'] = 'none'
        inj_rows.append(i)
    for l in R['lc']:
        lc_rows.append(dict(tic=l[0], sector=sec, cam=l[1], ccd=l[2], n=l[3], sig1=l[4], sD6=l[5],
                            tmag=l[6], segs=l[7] if len(l) > 7 else None))
    print(sec, len(R['lc']), 'LC', len(R['ev']), 'ev', 'badbins', nb, flush=True)

EV = pd.DataFrame(ev_rows); NU = pd.DataFrame(null_rows); INJ = pd.DataFrame(inj_rows); LC = pd.DataFrame(lc_rows)
EV.to_parquet(os.path.join(OUT, 'events.parquet'))
NU.to_parquet(os.path.join(OUT, 'null.parquet'))
INJ.to_parquet(os.path.join(OUT, 'inj.parquet'))
LC.drop(columns=['segs']).to_parquet(os.path.join(OUT, 'lc.parquet'))
json.dump(bwsave, open(os.path.join(OUT, 'badwindows.json'), 'w'))

rep = {}
rep['n_lc'] = int(len(LC)); rep['n_star'] = int(LC.tic.nunique())
rep['why_real'] = EV.why.fillna('PASS').value_counts().to_dict()
rep['why_null'] = NU.why.fillna('PASS').value_counts().to_dict()

# --- Injektion
INJ['pass'] = INJ.why.isna()
INJ['durh'] = INJ.dur * 24
INJ['snr_exp'] = INJ.dep / (INJ.sD6 * np.sqrt(6.0 / INJ.durh))
full = INJ[INJ.nin >= 0.6 * INJ.dur / (1 / 48.)]
bins = [0, 3, 5, 7.5, 10, 15, 20, 30, 50, 1e9]
c = pd.cut(full.snr_exp, bins)
rec = full.groupby(c, observed=False)['pass'].agg(['mean', 'size'])
rep['inj_vs_snrexp'] = {str(k): [round(float(v['mean']), 3), int(v['size'])] for k, v in rec.iterrows()}
dbins = [3e-4, 1e-3, 2e-3, 5e-3, 1e-2, 3e-2]
tb = [10, 11, 12, 13, 13.6]
tab = {}
for (a, b) in zip(tb[:-1], tb[1:]):
    s = full[(full.tmag >= a) & (full.tmag < b)] if 'tmag' in full else None
row = {}
LCt = LC.set_index(['tic', 'sector']).tmag
full = full.join(LCt, on=['tic', 'sector'])
for (a, b) in zip(tb[:-1], tb[1:]):
    s = full[(full.tmag >= a) & (full.tmag < b)]
    row[f'T{a}-{b}'] = {f'{d0*1e3:.1f}-{d1*1e3:.1f}ppt': [round(float(s[(s.dep >= d0) & (s.dep < d1)]['pass'].mean()), 3),
                                                           int(((s.dep >= d0) & (s.dep < d1)).sum())]
                        for d0, d1 in zip(dbins[:-1], dbins[1:])}
rep['inj_vs_tmag_depth'] = row
rep['inj_n'] = int(len(INJ)); rep['inj_full'] = int(len(full))

# --- Nullkontrolle: bestandene Ereignisse pro 1000 LC (echt vs invertiert)
rep['pass_per_1000lc_real'] = round(1000 * EV.why.isna().sum() / len(LC), 3)
rep['pass_per_1000lc_null'] = round(1000 * NU.why.isna().sum() / len(LC), 3)
json.dump(rep, open(os.path.join(OUT, 'calib.json'), 'w'), indent=1)
print(json.dumps(rep, indent=1))
