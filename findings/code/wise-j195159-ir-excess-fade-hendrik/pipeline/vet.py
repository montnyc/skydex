# Prüfung der Rohkandidaten: Artefakt-Diagnosen aus den Einzelmessungen + Katalogabgleich
import sys, pickle, json, numpy as np, pandas as pd, warnings, traceback
warnings.filterwarnings('ignore')
sys.path.insert(0, sys.argv[0].rsplit('/', 1)[0])
import pipe, xmatch as X

F = {l.split()[0]: l.split() for l in open('fields.txt')}
F.update({l.split()[0]: l.split() for l in open('known.txt')})
cache = {}

def field(n):
    if n not in cache:
        cache.clear()
        raw = pd.read_parquet(f'dl/{n}.parquet')
        df, pos, cov = pipe.prepare(raw, float(F[n][1]), float(F[n][2]))
        cache[n] = (df, pickle.load(open(f'res/{n}.pkl', 'rb')))
    return cache[n]

def diag(n, i, c):
    df, r = field(n); lc = r['lc']; sid = r['pos'].index[i]
    d = df[df.sid == sid]
    nv = lc['m1'].shape[1]
    # Abweichende Besuche (Lauf) vs. Rest
    if pd.notna(c.get('s1')):
        run = np.zeros(nv, bool); run[int(c['s1']):int(c['e1'])+1] = True
    else:
        run = lc['frac'][i] >= 0.8
    rv = np.where(run)[0]
    a, b = d[d.vis.isin(rv)], d[~d.vis.isin(rv)]
    out = {}
    out['moon_run'] = float((a.moon_masked != '00').mean()) if len(a) else np.nan
    out['moon_rest'] = float((b.moon_masked != '00').mean()) if len(b) else np.nan
    out['ccflag_run'] = float((a.cc_flags.str[:2] != '00').mean()) if len(a) else np.nan
    out['ccflag_rest'] = float((b.cc_flags.str[:2] != '00').mean()) if len(b) else np.nan
    out['latent_P'] = float(d.cc_flags.str[:2].str.contains('P|p').mean())
    out['ghost_O'] = float(d.cc_flags.str[:2].str.contains('O|o').mean())
    out['blend_nb'] = float((d.nb > 1).mean())
    # Schwerpunktverschiebung (Blending/Eigenbewegung)
    if len(a) > 5 and len(b) > 5:
        out['shift_as'] = float(np.hypot(a.x.median()-b.x.median(), a.y.median()-b.y.median()))
    else:
        out['shift_as'] = np.nan
    # Positionsdrift über die Zeit (Eigenbewegung), Bogensekunden pro 10 Jahre
    if len(d) > 20:
        t = (d.mjd-d.mjd.mean())/3652.5
        out['drift_10yr'] = float(np.hypot(np.polyfit(t, d.x, 1)[0], np.polyfit(t, d.y, 1)[0]))
    out['sat'] = float(np.nanmin([d.w1sat.max(), 1]))
    return out

def xm(ra, dec):
    o = {}
    try:
        s = X.simbad(ra, dec)
        o['simbad'] = [dict(id=r.main_id, otype=r.otype, sep=round(r.sep, 2), nbref=int(r.nbref), ids=r.ids[:300]) for _, r in s.iterrows()]
    except Exception as e: o['simbad'] = f'FEHLER {e}'[:200]
    try:
        g = X.gaia(ra, dec)
        o['gaia'] = [{k: (None if pd.isna(v) else (round(v, 3) if isinstance(v, float) else (str(v) if k == 'source_id' else v))) for k, v in r.items()} for _, r in g.iterrows()]
    except Exception as e: o['gaia'] = f'FEHLER {e}'[:200]
    try:
        v = X.varwise(ra, dec); o['varwise'] = v.drop(columns=['ra', 'dec']).to_dict('records')
    except Exception as e: o['varwise'] = f'FEHLER {e}'[:200]
    try:
        a = X.allwise(ra, dec); o['allwise'] = a[['designation', 'w1mpro', 'w2mpro', 'w3mpro', 'w4mpro', 'ext_flg', 'cc_flags', 'sep']].round(2).to_dict('records')
    except Exception as e: o['allwise'] = f'FEHLER {e}'[:200]
    try:
        b = X.bright(ra, dec); o['bright_w1lt8_4arcmin'] = b[['designation', 'w1mpro', 'sep']].round(1).to_dict('records')
    except Exception as e: o['bright_w1lt8_4arcmin'] = f'FEHLER {e}'[:200]
    o['lists'] = X.lists(ra, dec)
    return o

if __name__ == '__main__':
    c = pd.read_csv(sys.argv[1]); out = sys.argv[2]
    try: done = json.load(open(out))
    except Exception: done = {}
    for _, r in c.iterrows():
        key = f'{r.field}_{int(r.i)}'
        if key in done: continue
        try:
            dd = diag(r.field, int(r.i), r.to_dict())
            dd.update(xm(r.ra, r.dec))
            done[key] = dd
        except Exception as e:
            traceback.print_exc(); continue
        json.dump(done, open(out, 'w'), indent=1, default=str)
        print(key, flush=True)
