"""Persistence / single-position check for candidates: per detection night and filter, flux of each exposure in time order,
number of independent detector positions (pix id), first-exposure excess (first vs median of the rest of the same pointing sequence).
usage: persist_check.py lcdir names out.json"""
import sys, json, numpy as np, pandas as pd
LCD, NAMES, OUT = sys.argv[1], sys.argv[2].split(','), sys.argv[3]
L = pd.DataFrame(json.load(open(f'{LCD}/lc.json'))); L = L[~L.bad_near]; L['d'] = L.start.str[:10]; res = {}
for n in NAMES:
    g = L[L.name == n].sort_values('start'); base = g.groupby('filt').flux_ujy.median()
    out = []
    for (d, f), h in g.groupby(['d', 'filt']):
        fl = h.flux_ujy.values; e = np.median(h.err_ujy)
        if fl.mean() < 5 * e / np.sqrt(len(fl)) or fl.mean() < 0.05: continue      # only nights where it is detected
        seq = []
        for p, hp in h.groupby('pix', sort=False):
            v = hp.flux_ujy.values
            seq.append(dict(pix=p, n=len(v), first=round(float(v[0]), 3), rest_med=round(float(np.median(v[1:])), 3) if len(v) > 1 else None))
        hi = int((fl > 0.5 * fl.max()).sum())
        pos_det = len({s['pix'] for s in seq if (s['rest_med'] if s['rest_med'] is not None else s['first']) > 0.5 * fl.max()})
        persist = all(s['rest_med'] is not None and s['first'] > 2 * max(s['rest_med'], 0.02) for s in seq)
        out.append(dict(date=d, filt=f, n_exp=len(fl), n_high=hi, n_pos=len(seq), n_pos_with_signal=pos_det, persistence_pattern=persist, seq=seq))
    res[n] = out
    print(n, [(o['date'][5:], o['filt'], o['n_exp'], o['n_high'], o['n_pos'], o['n_pos_with_signal'], 'P' if o['persistence_pattern'] else '') for o in out])
json.dump(res, open(OUT, 'w'), indent=1)
