"""TOI-Wiederfindung fuer die QLP-Kette (search_qlp.py), neueste Nordsektoren.
Alle TOIs, deren Wirt in den gewaehlten QLP-Sektoren liegt (beliebige Sektorzahl), T 12..13,5 laut Header.
Aufruf: python toi_recall_qlp.py <new_targets.parquet> <toi.csv> <out.jsonl>"""
import sys, json, numpy as np, pandas as pd
from multiprocessing import Pool
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import search as S, search_qlp as Q

tf, toif, outf = sys.argv[1:4]
T = pd.read_parquet(tf); toi = pd.read_csv(toif)
toi = toi[toi['TIC ID'].isin(set(T.tic))]
TOIS = {}
for _, r in toi.iterrows():
    TOIS.setdefault(int(r['TIC ID']), []).append(dict(
        toi=float(r['TOI']), P=float(r['Period (days)']) if np.isfinite(r['Period (days)']) else 0.,
        ep=float(r['Epoch (BJD)']) - 2457000, dur=float(r['Duration (hours)']), dep=float(r['Depth (ppm)']),
        disp=str(r['TFOPWG Disposition']), tdisp=str(r['TESS Disposition']), tmag=float(r['TESS Mag'])))
jobs = [(int(a), int(b)) for a, b in T[T.tic.isin(TOIS)][['tic', 'sector']].values]


def work(job):
    tic, sec = job
    L = Q.load(tic, sec)
    if L is None: return []
    h0, d = L
    if not (Q.TMIN <= (h0.get('TESSMAG') or 0) <= Q.TMAX): return []
    t, f, q = d['t'], d['f'], d['q']
    o = S.run_one(t, f, q, d['bkg'], d['c1'], d['c2'], float(np.nanmedian(np.diff(t))))
    if o is None: return []
    tb = o['tb']; evs = []
    for (snr, t0, D, dep, jj, di) in o['ev']:
        e = dict(snr=float(snr), t0=float(t0), dur_h=float(D), depth=float(dep))
        e.update(S.event_metrics(t0, D, t, q, tb, o['r'], o['bb'], o['c1b'], o['c2b']))
        evs.append(e)
    out = []
    for X in TOIS[tic]:
        D = (X['dur'] if np.isfinite(X['dur']) and X['dur'] > 0 else 3.) / 24
        if X['P'] > 0:
            n0 = np.ceil((tb.min() - X['ep']) / X['P']); n1 = np.floor((tb.max() - X['ep']) / X['P'])
            tt = X['ep'] + X['P'] * np.arange(n0, n1 + 1)
        else:
            tt = np.array([X['ep']])
        cov = [tx for tx in tt if (np.abs(tb - tx) < D / 2).sum() >= 0.6 * max(1, D / S.CAD)]
        if not cov: continue
        hit = None
        for i, e in enumerate(evs):
            if min(abs(e['t0'] - tx) for tx in cov) < max(D / 2, 0.1):
                hit = dict(e, rank=i); break
        exp_snr = X['dep'] * 1e-6 / (o['sig'] / np.sqrt(max(1, D / S.CAD)))
        out.append(dict(tic=tic, sector=sec, n_in_data=len(cov), exp_snr=float(exp_snr), hit=hit, **X))
    return out


if __name__ == '__main__':
    print(len(TOIS), 'TOI-Wirte,', len(jobs), 'Lichtkurven', flush=True)
    with Pool(12) as p, open(outf, 'w') as fo:
        for res in p.imap_unordered(work, jobs, chunksize=2):
            for r in res: fo.write(json.dumps(r) + '\n')
