"""Stage 2 for diffpipe2 output (generalised new_fields/tools/nf_group.py):
shape cuts calibrated on injected sources, clustering per (epoch, sign), >=2 independent exposures
(other detector position or other filter), consistency (covering target exposures of the same epoch/filter that
miss a strong source), control clusters, completeness through the whole chain.
usage: mf_group.py slots.json outdir resdir hdr.json"""
import sys, glob, json, os
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy.sparse.csgraph import connected_components
import scipy.sparse as sp
from matplotlib.path import Path

SL, OUT, RES, HDR = sys.argv[1:5]; os.makedirs(RES, exist_ok=True)
R_MATCH = 0.3
slots = json.load(open(SL))
D = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(f'{OUT}/det_*.parquet'))], ignore_index=True)
fkf = [pd.read_parquet(f) for f in sorted(glob.glob(f'{OUT}/fk_*.parquet'))]
FK = pd.concat([f for f in fkf if len(f)], ignore_index=True) if any(len(f) for f in fkf) else pd.DataFrame()
done = {os.path.basename(f)[5:-5] for f in glob.glob(f'{OUT}/meta_*.json')}
slots = [s for s in slots if s['name'] in done]
ra0 = D.ra[D.ra != 0].median(); dec0 = D.dec[D.dec != 0].median()
def XY(ra, dec): return (np.asarray(ra) - ra0) * np.cos(np.radians(dec0)) * 3600, (np.asarray(dec) - dec0) * 3600
D['X'], D['Y'] = XY(D.ra, D.dec)
D['sign'] = np.sign(D.sn).astype(int); D['day'] = D.ep
sys.path.insert(0, os.path.dirname(__file__))
from pixid import pixmap
_H = json.load(open(HDR)); PIX = pixmap([h for h in _H if h.get('ra_v1') is not None])
D['pix'] = D.key.map(PIX).fillna(D.pix)


def fof(df, r=R_MATCH):
    if len(df) == 0: return np.zeros(0, int)
    t = cKDTree(df[['X', 'Y']].values); pr = t.query_pairs(r, output_type='ndarray')
    n = len(df); M = sp.coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(n, n))
    return connected_components(M, directed=False)[1]


# ---- shape cuts from injected sources
inj = D[(D.run == 'inj') & (D.sn > 0)]
cuts = json.load(open(os.path.join(os.path.dirname(__file__), '..', '..', 'new_fields', 'stats.json')))['cuts']
src = 'new_fields (Fallback)'
if len(FK):
    FK['X'], FK['Y'] = XY(FK.ra, FK.dec); FK['pix'] = FK.key.map(PIX).fillna(FK.pix)
    tI = cKDTree(inj[['X', 'Y']].values)
    m = tI.query_ball_point(FK[['X', 'Y']].values, R_MATCH)
    key_i = inj.key.values; slot_i = inj.slot.values
    hit = [[j for j in js if key_i[j] == k and slot_i[j] == s] for js, k, s in zip(m, FK.key, FK.slot)]
    FK['hit'] = [len(h) > 0 for h in hit]
    H = inj.iloc[sorted({j for h in hit for j in h})]   # all brightnesses (bright fakes are sharper: smaller mxx/myy)
    if len(H) > 200:
        cuts = dict(frac=(float(H.frac.quantile(0.005)), float(H.frac.quantile(0.995))), opp=float(H.opp.quantile(0.995)),
                    mxx=(float(H.mxx.quantile(0.005)), float(H.mxx.quantile(0.995))), myy=(float(H.myy.quantile(0.005)), float(H.myy.quantile(0.995))))
        src = f'{len(H)} injizierte Detektionen'
print('cuts', src, cuts, flush=True)
D['good'] = ((D.frac > cuts['frac'][0]) & (D.frac < cuts['frac'][1]) & (D.opp < cuts['opp']) & D.mxx.between(*cuts['mxx']) & D.myy.between(*cuts['myy']))


def candidates(df):
    out = []
    for (day, sg), g in df[df.good].groupby(['day', 'sign']):
        g = g.copy(); g['c'] = fof(g)
        g['pf'] = g.pix.astype(str) + '|' + g.filt
        nind = g.groupby('c').pf.nunique(); keep = nind[nind >= 2].index
        g = g[g.c.isin(keep)]
        if len(g) == 0: continue
        g['kk'] = g.key.str.extract(r'/r(\d+_\d+_wfi\d+)')[0]
        gb = g.groupby('c')
        a = gb.agg(ra=('ra', 'median'), dec=('dec', 'median'), X=('X', 'median'), Y=('Y', 'median'), nexp=('key', 'nunique'),
                   nind=('pf', 'nunique'), npix=('pix', 'nunique'), nfilt=('filt', 'nunique'), mag=('mag', 'median'),
                   fR=('fR', 'median'), fI=('fI', 'median'), rmax=('rmax', 'max'))
        a['snmax'] = g.assign(asn=g.sn.abs()).groupby('c').asn.max()
        a['filts'] = gb.filt.agg(lambda v: ','.join(sorted(set(v))))
        a['keys'] = gb.kk.agg(lambda v: ','.join(sorted(set(v.dropna())))[:300])
        a['day'] = day; a['sign'] = sg
        out.append(a.reset_index(drop=True))
    if not out: return pd.DataFrame()
    C = pd.concat(out, ignore_index=True)
    return C[['day', 'sign', 'ra', 'dec', 'X', 'Y', 'nexp', 'nind', 'npix', 'nfilt', 'filts', 'snmax', 'mag', 'fR', 'fI', 'rmax', 'keys']]


# ---- consistency: target exposures (same epoch, filter) covering the position without a detection of the same sign
hdr = {h['key']: h for h in json.load(open(HDR))}
tg = {}
for s in slots:
    for t in s['tasks']:
        if t[0] in ('sci', 'ctl'):
            k = s['members'][t[1]]['key']; tg.setdefault((t[0], s['members'][t[1]]['ep'], s['filt']), set()).add(k)
paths = {}
for k, h in hdr.items():
    if len(h['poly']) == 8:
        x, y = XY(h['poly'][0::2], h['poly'][1::2]); paths[k] = Path(np.c_[x, y])


def consistency(C, det, kind):
    nc = np.zeros(len(C), int); nm = np.zeros(len(C), int)
    C = C.reset_index(drop=True)
    for (day, sg), cg in C.groupby(['day', 'sign']):
        dg = det[(det.day == day) & (det.sign == sg)]
        if len(dg) == 0: continue
        tr = cKDTree(dg[['X', 'Y']].values)
        idx = tr.query_ball_point(cg[['X', 'Y']].values, R_MATCH)
        fv, kv, sv = dg.filt.values, dg.key.values, dg.sn.abs().values
        for ci, js in zip(cg.index, idx):
            n = m = 0
            X, Y = C.at[ci, 'X'], C.at[ci, 'Y']
            byf = {}
            for j in js: byf.setdefault(fv[j], []).append(j)
            for f, jj in byf.items():
                if sv[jj].max() < 8: continue
                got = set(kv[jj])
                for k in tg.get((kind, day, f), ()):
                    p = paths.get(k)
                    if p is not None and p.contains_point((X, Y), radius=-6):
                        n += 1; m += k not in got
            nc[ci] = n; nm[ci] = m
    C['n_cover_strong'] = nc; C['n_missing'] = nm
    return C


sci = D[(D.run == 'sci') & (D.kind == 'sci')]; ctl = D[(D.run == 'sci') & (D.kind == 'ctl')]
C = candidates(sci); Cc = candidates(ctl); print('clusters', len(C), len(Cc), flush=True)
if len(C): C = consistency(C, sci, 'sci')
if len(Cc): Cc = consistency(Cc, ctl, 'ctl')
C.to_parquet(f'{RES}/clusters.parquet'); Cc.to_parquet(f'{RES}/control_clusters.parquet')
# ---- completeness through the whole chain
stats = dict(n_slots=len(slots), n_det=int(len(D)), n_det_sci=int(len(sci)), n_det_ctl=int(len(ctl)), cuts=cuts, cuts_from=src,
             n_tasks_sci=sum(1 for s in slots for t in s['tasks'] if t[0] == 'sci'), n_tasks_ctl=sum(1 for s in slots for t in s['tasks'] if t[0] == 'ctl'),
             n_clusters_sci=int(len(C)), n_clusters_ctl=int(len(Cc)))
for nm_, df in (('sci', C), ('ctl', Cc)):
    if len(df):
        stats[f'{nm_}_pos'] = int((df.sign > 0).sum()); stats[f'{nm_}_neg'] = int((df.sign < 0).sum())
        q = df[(df.n_missing == 0) & (df.rmax < 200)]
        stats[f'{nm_}_after_cuts_by_snmax'] = {str(k): int(v) for k, v in q.groupby(pd.cut(q.snmax, [5, 8, 12, 15, 20, 1e9])).size().items()}
if len(FK):
    Ci = candidates(D[(D.run == 'inj') & (D.kind == 'sci')])
    Fg = FK.groupby('fid').agg(mag=('mag', 'first'), X=('X', 'first'), Y=('Y', 'first'), ep=('ep', 'first'), filt=('filt', 'first'),
                               nexp=('key', 'nunique'), npix=('pix', 'nunique')).reset_index()
    rec = np.zeros(len(Fg), bool)
    if len(Ci):
        Cip = Ci[Ci.sign > 0]
        for day, g in Fg.groupby('ep'):
            c = Cip[Cip.day == day]
            if len(c) == 0: continue
            dd, _ = cKDTree(c[['X', 'Y']].values).query(g[['X', 'Y']].values); rec[g.index] = dd < R_MATCH
    Fg['rec'] = rec
    bins = np.arange(20.5, 27.0, 0.5)
    sel = Fg[Fg.npix >= 2]
    stats['completeness_ge2pix'] = {str(k): [round(float(v['mean']), 3) if v['size'] else None, int(v['size'])] for k, v in sel.groupby(pd.cut(sel.mag, bins), observed=False)['rec'].agg(['mean', 'size']).iterrows()}
    stats['completeness_ge2pix_by_filter'] = {f: {str(k): [round(float(v['mean']), 3) if v['size'] else None, int(v['size'])] for k, v in g.groupby(pd.cut(g.mag, bins), observed=False)['rec'].agg(['mean', 'size']).iterrows()} for f, g in sel.groupby('filt')}
    stats['single_exposure_5sigma'] = {str(k): [round(float(v['mean']), 3) if v['size'] else None, int(v['size'])] for k, v in FK.groupby(pd.cut(FK.mag, bins), observed=False)['hit'].agg(['mean', 'size']).iterrows()}
    stats['n_fakes_covered'] = int(len(Fg)); stats['n_fakes_ge2pix'] = int(len(sel))
    Fg.to_parquet(f'{RES}/fakes_rec.parquet')
json.dump(stats, open(f'{RES}/stats.json', 'w'), indent=1)
print(json.dumps(stats, indent=0)[:3000])
