"""Auswahl der Einzel-/Doppeltransit-Kandidaten aus den bestandenen Ereignissen.

Aufruf: python3 select_cands.py CALDIR TICPARQUET OUT.parquet
"""
import sys, os
import numpy as np, pandas as pd

CAL, TICP, OUT = sys.argv[1:4]
RSUN_REARTH = 109.08
E = pd.read_parquet(os.path.join(CAL, 'events.parquet'))
N = pd.read_parquet(os.path.join(CAL, 'null.parquet'))
L = pd.read_parquet(os.path.join(CAL, 'lc.parquet'))
P = E[E.why.isna()].copy()
npass = P.groupby('tic').size()
nnull = N[N.why.isna()].groupby('tic').size()
nsec = L.groupby('tic').sector.nunique()
# alle Ereignisse (auch knapp unter Schwelle) je Stern, um "fast periodische" Fälle zu erkennen
nweak = E[(E.snr >= 6) & E.why.isin(['snr', None]) | E.why.isna()].groupby('tic').size()

single = P[P.tic.isin(npass[npass == 1].index) & (P.snr >= 10)].copy()
single['typ'] = 'einzel'
dbl = P[P.tic.isin(npass[npass == 2].index)].copy()
rows = [single]
dd = []
for tic, g in dbl.groupby('tic'):
    g = g.sort_values('tc')
    a, b = g.iloc[0], g.iloc[1]
    if min(a.snr, b.snr) < 7.5 or max(a.snr, b.snr) < 9:
        continue
    rdep = max(a.depth, b.depth) / max(min(a.depth, b.depth), 1e-6)
    rdur = max(a.dur, b.dur) / min(a.dur, b.dur)
    x = g.copy()
    x['typ'] = 'doppel'
    x['dep_ratio'] = rdep; x['dur_ratio'] = rdur; x['dt'] = b.tc - a.tc
    dd.append(x)
if dd:
    rows.append(pd.concat(dd))
C = pd.concat(rows, ignore_index=True)
T = pd.read_parquet(TICP, columns=['ID', 'ra', 'dec', 'Tmag', 'rad', 'mass', 'Teff', 'logg', 'contratio', 'GAIA'])
T['ID'] = T.ID.astype(np.int64)
C = C.merge(T, left_on='tic', right_on='ID', how='left')
# gleichzeitige Ereignisse bei Nachbarsternen (< 3 Bogenminuten): Hinweis auf Kontamination
Ea = E[E.snr >= 6][['tic', 'sector', 'tc', 'depth', 'snr']].merge(T[['ID', 'ra', 'dec']], left_on='tic', right_on='ID', how='left')
grp = {s: g.sort_values('tc') for s, g in Ea.groupby('sector')}
nb_cnt, nb_list = [], []
for _, r in C.iterrows():
    g = grp.get(r.sector)
    lst = []
    if g is not None:
        i0, i1 = np.searchsorted(g.tc.values, [r.tc - 0.06, r.tc + 0.06])
        h = g.iloc[i0:i1]
        h = h[h.tic != r.tic]
        if len(h):
            d = np.degrees(np.arccos(np.clip(np.sin(np.radians(r.dec)) * np.sin(np.radians(h.dec)) +
                np.cos(np.radians(r.dec)) * np.cos(np.radians(h.dec)) * np.cos(np.radians(h.ra - r.ra)), -1, 1))) * 3600
            h = h[d < 180]
            lst = [(int(a), round(float(b) * 1e3, 2), round(float(c), 1)) for a, b, c in zip(h.tic, h.depth, h.snr)]
    nb_cnt.append(len(lst)); nb_list.append(str(lst))
C['n_nb_gleichz'] = nb_cnt
C['nb_gleichz'] = nb_list
C['rp_re'] = np.sqrt(np.clip(C.depth, 0, None)) * C.rad * RSUN_REARTH
C['n_null'] = C.tic.map(nnull).fillna(0).astype(int)
C['n_sec'] = C.tic.map(nsec).fillna(0).astype(int)
C['n_weak'] = C.tic.map(nweak).fillna(0).astype(int)
toi = pd.read_csv(os.path.join(os.environ.get('STCAT', './cat'), 'toi.csv'))
C['ist_toi'] = C.tic.isin(set(toi['TIC ID']))
# erwartete Dauer für zentralen Transit bei P=30 d / 365 d (Stunden), aus Dichte
rho = C.mass / C.rad ** 3
C['T30'] = 13.0 * (30 / 365.25) ** (1 / 3) * rho ** (-1 / 3)
C['T365'] = 13.0 * rho ** (-1 / 3)
C = C.sort_values(['typ', 'snr'], ascending=[True, False])
C.to_parquet(OUT)
print(C.typ.value_counts().to_dict(), 'davon TOI:', C.groupby('typ').ist_toi.sum().to_dict())
print('Rp<=25:', (C.rp_re <= 25).sum(), ' n_null==0:', ((C.rp_re <= 25) & (C.n_null == 0)).sum())
