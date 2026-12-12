# Auswertung eines Feldes: Kandidaten, Nullkontrollen, Injektion; Ergebnis als pickle
import sys, json, pickle, numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
sys.path.insert(0, sys.argv[0].rsplit('/', 1)[0])
import pipe

def null_perm(lc, rng):
    """Besuchsreihenfolge je Quelle zufällig vertauschen (W1 und W2 gemeinsam)."""
    L = {k: v.copy() for k, v in lc.items() if isinstance(v, np.ndarray) and v.ndim == 2}
    for i in range(L['m1'].shape[0]):
        p = rng.permutation(L['m1'].shape[1])
        for k in L: L[k][i] = L[k][i, p]
    return L

def null_shift(lc, rng):
    """W2-Lichtkurve gegenüber W1 zyklisch verschieben (entkoppelt die Bänder)."""
    L = {k: v.copy() for k, v in lc.items() if isinstance(v, np.ndarray) and v.ndim == 2}
    nv = L['m1'].shape[1]
    for i in range(L['m1'].shape[0]):
        s = rng.integers(4, nv-4)
        L['m2'][i] = np.roll(L['m2'][i], s); L['e2'][i] = np.roll(L['e2'][i], s)
    return L

def inject(df, pos, lc, rng, nsrc=40):
    """Signale auf Ebene der Einzelmessungen einfügen; danach komplette Pipeline neu."""
    nv = lc['m1'].shape[1]
    okv = (np.isfinite(lc['m1']).sum(1) >= 12) & (np.isfinite(lc['m2']).sum(1) >= 12)
    cand = np.where(okv)[0]
    if len(cand) == 0: return None, []
    pick = rng.choice(cand, min(nsrc, len(cand)), replace=False)
    df = df.copy(); truth = []
    for i in pick:
        sid = pos.index[i]
        amp = rng.choice([0.1, 0.15, 0.2, 0.3, 0.5, 1.0])
        kind = rng.choice(['hell', 'dunkel'])
        if kind == 'hell':      # Stufe/Anstieg ins IR (Staub): W2 stärker
            k0 = rng.integers(4, nv-3); vis = np.arange(k0, nv); d1, d2 = -amp, -1.3*amp
        else:                   # Verdunkelung über 3-5 Besuche: W2 schwächer (Extinktion)
            ln = rng.integers(3, 6); k0 = rng.integers(2, nv-ln-1); vis = np.arange(k0, k0+ln); d1, d2 = amp, 0.7*amp
        sel = (df.sid == sid) & df.vis.isin(vis)
        df.loc[sel, 'w1mpro'] += d1; df.loc[sel, 'w2mpro'] += d2
        f1, f2 = 10**(0.4*d1), 10**(0.4*d2)
        df.loc[sel, 'w1sigmpro'] *= f1; df.loc[sel, 'w2sigmpro'] *= f2
        if kind == 'dunkel':   # zu schwache Einzelmessungen fallen heraus
            df.loc[sel & (df.w2sigmpro > 0.36), ['w2mpro', 'w2sigmpro']] = np.nan
            df = df[~(sel & (df.w1sigmpro > 0.36))]
        truth.append(dict(x=pos.x.iloc[i], y=pos.y.iloc[i], amp=amp, kind=kind, w1=np.nanmedian(lc['m1'][i])))
    return df, truth

def main(path, ra0, dec0, out, seed=1):
    rng = np.random.default_rng(seed)
    raw = pd.read_parquet(path)
    df, pos, cov = pipe.prepare(raw, ra0, dec0)
    lc = pipe.visit_lc(df, pos, cov)
    sc = pipe.score(lc); ap = pipe.appear(lc)
    nuse = int(((np.isfinite(lc['m1']).sum(1) >= 8) & (np.isfinite(lc['m2']).sum(1) >= 8)).sum())
    res = dict(npos=len(pos), nuse=nuse, nv=lc['m1'].shape[1], sc=sc, ap=ap, pos=pos,
               lc={k: v for k, v in lc.items()},
               w1all=np.nanmedian(lc['m1'], 1), mjdvis=df.groupby('vis').mjd.median().values)
    # Nullkontrollen (je 3 Wiederholungen)
    res['null_perm'] = [len(pipe.score(null_perm(lc, rng))) for _ in range(3)]
    res['null_shift'] = [len(pipe.score(null_shift(lc, rng))) for _ in range(3)]
    # Injektion (2 Durchgänge), komplette Pipeline ab Einzelmessungen
    inj = []
    for rep in range(2):
        dfi, truth = inject(df, pos, lc, rng)
        if dfi is None: break
        raw_i = dfi[raw.columns.intersection(dfi.columns)]
        d2, p2, c2 = pipe.prepare(raw_i, ra0, dec0)
        l2 = pipe.visit_lc(d2, p2, c2); s2 = pipe.score(l2)
        flagged = set(s2.i) if len(s2) else set()
        for t in truth:
            dd = np.hypot(p2.x.values-t['x'], p2.y.values-t['y']); j = int(np.argmin(dd))
            ok = False
            if dd[j] < 2 and j in flagged:
                ok = True
            t['found'] = ok; inj.append(t)
    res['inj'] = pd.DataFrame(inj)
    pickle.dump(res, open(out, 'wb'))
    print(path, len(pos), nuse, 'kand', len(sc), 'auft', len(ap), 'null', res['null_perm'], res['null_shift'],
          'inj', res['inj'].found.mean() if len(inj) else None, flush=True)

if __name__ == '__main__':
    main(sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4])
