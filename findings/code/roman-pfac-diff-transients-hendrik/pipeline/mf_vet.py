"""Scripted vetting of forced photometry (mf_lc.py) at transient-candidate positions (generalised nf_vet.py).
Per exposure: absolute aperture flux (uJy, r=3 px, no aperture correction). Baseline per filter = median of all
clean exposures of that filter; d = flux - baseline; error = formal (+3 % of |baseline| for calibration).
Group = (observing day, filter). Significant if one exposure has |S/N| >= 5. Consistent if >= 2 exposures from
>= 2 different detector positions (pix), chi2/dof < 5 and |mean|/err >= 5 (same change everywhere minutes apart:
this is also the halving test). Verdicts as nf_vet.py: kandidat / unbestaetigt / inkonsistent / keine_aenderung / gemischt.
usage: mf_vet.py lcdir out.json [hdr.json,...]"""
import sys, json, numpy as np, pandas as pd
LCD, OUTF = sys.argv[1:3]
L = pd.DataFrame(json.load(open(f'{LCD}/lc.json')))
if 'error' in L: L = L[L.error.isna()]
L = L[~L.bad_near & np.isfinite(L.flux_ujy)].copy()
L['t'] = pd.to_datetime(L.start)
if len(sys.argv) > 3:      # hdr json(s) -> detector-pixel identity (dithers < 2 px are NOT independent)
    sys.path.insert(0, __import__('os').path.dirname(__file__)); from pixid import pixmap
    H = [h for f in sys.argv[3].split(',') for h in json.load(open(f)) if h.get('ra_v1') is not None]
    L['pix'] = L.key.map(pixmap(H)).fillna(L.pix)
res = {}
for name, M in L.groupby('name'):
    M = M.sort_values('t').copy()
    # observing day: clusters with gap > 1 d (per program)
    M['day'] = ''
    for p, g in M.groupby('prog'):
        lab = None; last = None
        for i, r in g.iterrows():
            if last is None or (r.t - last).total_seconds() > 86400: lab = f"{p}_{r.start[:10]}"
            M.at[i, 'day'] = lab; last = r.t
    M['base'] = M.groupby('filt').flux_ujy.transform('median')
    M['e'] = np.hypot(M.err_ujy, 0.03 * M.base.abs()); M['d'] = M.flux_ujy - M.base; M['snr'] = M.d / M.e
    groups = []
    for (day, f), g in M.groupby(['day', 'filt']):
        w = 1 / g.e ** 2; mu = float((w * g.d).sum() / w.sum()); chi = float(((g.d - mu) ** 2 * w).sum() / max(len(g) - 1, 1))
        sig = bool(g.snr.abs().max() >= 5)
        cons = sig and len(g) >= 2 and g.pix.nunique() >= 2 and chi < 5 and abs(mu) * np.sqrt(w.sum()) >= 5
        groups.append(dict(day=day, filt=f, n=int(len(g)), npix=int(g.pix.nunique()), mean_ujy=round(mu, 3), err=round(float(1 / np.sqrt(w.sum())), 3),
                           chi2dof=round(chi, 1), significant=sig, consistent=bool(cons), base=round(float(g.base.iloc[0]), 3)))
    C = [g for g in groups if g['consistent']]; I = [g for g in groups if g['significant'] and not g['consistent'] and g['n'] >= 2]
    if not any(g['significant'] for g in groups): v = 'keine_aenderung'
    elif not C: v = 'inkonsistent'
    elif (len({g['filt'] for g in C}) >= 2 or len({g['day'] for g in C}) >= 2) and len(C) > len(I): v = 'kandidat'
    elif len(C) == 1 and not I: v = 'unbestaetigt'
    else: v = 'gemischt'
    res[name] = dict(verdict=v, n_exp=int(len(M)), groups=groups)
    print(f"{name:12s} {v:16s} cons={[(g['day'][5:], g['filt'], g['mean_ujy']) for g in C]} incons={[(g['day'][5:], g['filt'], g['mean_ujy'], g['chi2dof']) for g in I][:4]}")
json.dump(res, open(OUTF, 'w'), indent=1)
