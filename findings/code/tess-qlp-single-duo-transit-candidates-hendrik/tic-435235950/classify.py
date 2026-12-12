"""Form- und Periodenanalyse fuer gepruefte Einzelereignisse.
- Trapezanpassung (t0, Tiefe, T14, T23/T14) an die QLP-SAP-Lichtkurve (lokaler Polynomtrend, 30-min-Bins)
- Mindestperiode aus der Datenabdeckung: kleinste Periode, bei der kein zweiter Transit in gueltigen Daten
  dieses Sektors oder des zweiten QLP-Sektors des Sterns laege
- erwartete Dauer eines zentralen Transits bei P_min aus TIC-Radius und log g
- Planetenradius = sqrt(Tiefe) * R_stern (ohne Verduennungskorrektur; QLP-SAP ist auf TIC-Kontamination
  nicht korrigiert -> Untergrenze fuer Radius, falls Nachbarn Licht beitragen)
Aufruf: python classify.py <vet.jsonl> <new_targets.parquet> <out.json> [tic_sektoren.json]"""
import sys, json, numpy as np, pandas as pd
from scipy.optimize import least_squares
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import search as S, search_qlp as Q


def trap(t, t0, dep, T14, f23):
    T23 = f23 * T14
    x = np.abs(t - t0)
    ing = max((T14 - T23) / 2, 1e-4)
    return 1 - dep * np.clip((T14 / 2 - x) / ing, 0, 1)


def prepare(tic, sec):
    L = Q.load(tic, sec)
    if L is None: return None
    h0, d = L
    m = (d['q'] == 0) & np.isfinite(d['f']) & (d['f'] > 0)
    tb, (fb,) = S.binned(d['t'][m], [d['f'][m]], float(np.nanmedian(np.diff(d['t']))))
    return h0, tb, fb / np.nanmedian(fb)


def fit(tb, fb, t0, D):
    w = np.abs(tb - t0) < 1.0 + D
    t, f = tb[w], fb[w]
    o = np.abs(t - t0) > 0.75 * D
    p = np.polyfit(t[o] - t0, f[o], 2); f = f / np.polyval(p, t - t0)
    sd = 1.4826 * np.median(np.abs(f[o] - np.median(f[o])))
    best = None
    for f23 in [0.05, 0.4, 0.7]:
        r = least_squares(lambda x: (trap(t, *x) - f) / sd, [t0, 1 - f[np.abs(t - t0) < D / 4].mean() if (np.abs(t - t0) < D / 4).any() else 0.01, D, f23],
                          bounds=([t0 - D, 0, 0.02, 0.0], [t0 + D, 0.5, 1.0, 0.98]))
        if best is None or r.cost < best.cost: best = r
    x = best.x
    J = best.jac
    try:
        cov = np.linalg.inv(J.T @ J); err = np.sqrt(np.diag(cov))
    except Exception:
        err = np.full(4, np.nan)
    return dict(t0=x[0], tiefe=x[1], tiefe_err=err[1], T14_h=x[2] * 24, T14_err_h=err[2] * 24, f23=x[3], f23_err=err[3],
                chi2=2 * best.cost / max(1, len(t) - 4))


def covered(tb, tx, D):
    return (np.abs(tb - tx) < D / 2).sum() >= 0.5 * max(1, D / S.CAD)


if __name__ == '__main__':
    vf, tf, outf = sys.argv[1:4]
    T = pd.read_parquet(tf)
    SEKMAP = json.load(open(sys.argv[4])) if len(sys.argv) > 4 else {}
    V = [json.loads(l) for l in open(vf)]
    out = []
    for v in V:
        if 'fehler' in v: continue
        tic, sec, t0, D = v['tic'], v['sector'], v['t0_btjd'], v['dur_h'] / 24
        P = prepare(tic, sec)
        if P is None: continue
        h0, tb, fb = P
        r = dict(tic=tic, sector=sec)
        try:
            r.update(fit(tb, fb, t0, D))
        except Exception as e:
            r['fitfehler'] = repr(e)[:100]
        # weitere QLP-Sektoren des Sterns (aus allen Ziellisten nur S82-86/91/92 bekannt; dazu Suche in allen QLP-Sektoren)
        secs = sorted(set(SEKMAP.get(str(tic), [])) | set(T[T.tic == tic].sector))
        others = []
        for s2 in range(1, 99):
            if s2 == sec: continue
            L2 = prepare(tic, s2) if s2 in secs or False else None
            if L2 is not None: others.append((s2, L2[1]))
        r['weitere_sektoren_geprueft'] = [s for s, _ in others]
        # zweites Ereignis (Duo) im anderen Sektor? gleiche Suchkette, bestes Ereignis aehnlicher Tiefe
        duo = []
        for s2, _ in others:
            L = Q.load(tic, s2)
            if L is None: continue
            d2 = L[1]
            o = S.run_one(d2['t'], d2['f'], d2['q'], d2['bkg'], d2['c1'], d2['c2'], float(np.nanmedian(np.diff(d2['t']))))
            if o is None: continue
            for (snr, tt0, DD, dep, jj, di) in o['ev']:
                if snr >= 7 and 0.4 < dep / max(v['tiefe_spoc'], 1e-6) < 2.5:
                    duo.append(dict(sektor=s2, t0=float(tt0), snr=float(snr), tiefe=float(dep), dauer_h=float(DD)))
        r['duo_ereignisse'] = duo
        allt = [tb] + [x for _, x in others]
        Dfit = r.get('T14_h', v['dur_h']) / 24
        pmin = None
        for Pp in np.arange(0.5, 400, 0.05):
            hit = False
            for tt in allt:
                k0 = int(np.ceil((tt.min() - t0) / Pp)); k1 = int(np.floor((tt.max() - t0) / Pp))
                for k in range(k0, k1 + 1):
                    if k == 0 and tt is tb: continue
                    if covered(tt, t0 + k * Pp, Dfit): hit = True; break
                if hit: break
            if not hit:
                pmin = float(Pp); break
        r['P_min_d'] = pmin
        R = v.get('r_stern'); lg = v.get('logg')
        if R and R > 0:
            M = (10 ** lg / 27420.) * R ** 2 if lg and lg > 0 else R ** 0.8 if R < 1 else R
            rho = M / R ** 3
            r['M_stern_ann'] = M
            if pmin:
                r['T_zentral_bei_Pmin_h'] = 13.0 * (pmin / 365.25) ** (1 / 3) * rho ** (-1 / 3)
            # Periode, die zur gemessenen Dauer bei zentralem Transit passt (Groessenordnung)
            if 'T14_h' in r:
                r['P_aus_Dauer_zentral_d'] = 365.25 * (r['T14_h'] / 13.0) ** 3 * rho
            r['rp_erde'] = float(np.sqrt(r.get('tiefe', v['tiefe_spoc'])) * R * 109.1)
            r['rp_jup'] = r['rp_erde'] / 11.21
        out.append(r)
        print(json.dumps(r, default=float)[:300], flush=True)
    json.dump(out, open(outf, 'w'), indent=1, default=float)
