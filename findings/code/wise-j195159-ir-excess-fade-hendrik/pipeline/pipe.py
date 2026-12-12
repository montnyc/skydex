# NEOWISE-R Einzelmessungen -> Quellen -> Besuchs-Lichtkurven -> Kandidaten
import numpy as np, pandas as pd
from scipy import ndimage

AS = 1/3600.

def tangent(ra, dec, ra0, dec0):
    r, d, r0, d0 = map(np.radians, (ra, dec, ra0, dec0))
    c = np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(r-r0)
    x = np.cos(d)*np.sin(r-r0)/c
    y = (np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(r-r0))/c
    return np.degrees(x)*3600, np.degrees(y)*3600

def untangent(x, y, ra0, dec0):
    x, y = np.radians(x/3600), np.radians(y/3600)
    r0, d0 = np.radians(ra0), np.radians(dec0)
    rho = np.hypot(x, y); c = np.arctan(rho)
    with np.errstate(invalid='ignore', divide='ignore'):
        dec = np.arcsin(np.cos(c)*np.sin(d0) + np.where(rho > 0, y*np.sin(c)*np.cos(d0)/rho, 0))
    ra = r0 + np.arctan2(x*np.sin(c), rho*np.cos(d0)*np.cos(c)-y*np.sin(d0)*np.sin(c))
    return np.degrees(ra) % 360, np.degrees(dec)

def visits(mjd):
    """Besuche: Lücken > 10 d trennen; lange Blöcke (Polnähe) in 30-d-Stücke."""
    u = np.unique(mjd); vid = np.zeros(len(u), int); cur = 0; start = u[0]
    for i in range(1, len(u)):
        if u[i]-u[i-1] > 10 or u[i]-start > 30:
            cur += 1; start = u[i]
        vid[i] = cur
    return dict(zip(u, vid))

def find_sources(df, ra0, dec0, pix=0.5, minc=8):
    x, y = tangent(df.ra.values, df.dec.values, ra0, dec0)
    R = np.max(np.hypot(x, y))+5
    n = int(2*R/pix)+1
    H, _, _ = np.histogram2d(x, y, bins=n, range=[[-R, R], [-R, R]])
    S = ndimage.gaussian_filter(H, 1.0/pix)*2*np.pi*(1.0/pix)**2
    mx = ndimage.maximum_filter(S, size=int(5/pix))
    pk = np.argwhere((S == mx) & (S >= minc))
    sx = -R+(pk[:, 0]+0.5)*pix; sy = -R+(pk[:, 1]+0.5)*pix
    from scipy.spatial import cKDTree
    t = cKDTree(np.c_[sx, sy]); dd, ii = t.query(np.c_[x, y])
    sid = np.where(dd < 2.5, ii, -1)
    df = df.assign(x=x, y=y, sid=sid)
    # Positionen neu berechnen (Median)
    g = df[df.sid >= 0].groupby('sid')
    pos = pd.DataFrame({'x': g.x.median(), 'y': g.y.median(), 'ndet': g.size()})
    pos['ra'], pos['dec'] = untangent(pos.x.values, pos.y.values, ra0, dec0)
    return df, pos

def coverage(df):
    """Je Besuch die Belichtungen und ihre Ausdehnung (Bounding Box der Detektionen)."""
    fr = df.groupby('mjd').agg(vis=('vis', 'first'), x0=('x', 'min'), x1=('x', 'max'),
                               y0=('y', 'min'), y1=('y', 'max'), n=('x', 'size'))
    return fr[fr.n >= 20]

def good_mask(df, b):
    k = 0 if b == 1 else 1
    m = (df[f'w{b}sigmpro'].notna() & (df.qual_frame > 0) & (df.qi_fact > 0) & (df.saa_sep > 0)
         & (df.cc_flags.str[k] == '0') & (df.moon_masked.str[k] == '0') & (df.na == 0) & (df.nb <= 1)
         & (df[f'w{b}sat'] <= 0.05) & (df.sid >= 0))
    return m

def visit_lc(df, pos, cov):
    """Besuchsweise Helligkeiten je Quelle und Band, mit Abdeckung, Detektionsanteil, Nullpunkt."""
    nv = df.vis.max()+1
    ns = len(pos); sidx = {s: i for i, s in enumerate(pos.index)}
    # erwartete Belichtungen je Quelle und Besuch
    nexp = np.zeros((ns, nv))
    px, py = pos.x.values, pos.y.values
    for (v), grp in cov.groupby('vis'):
        inside = ((px[:, None] > grp.x0.values+30) & (px[:, None] < grp.x1.values-30) &
                  (py[:, None] > grp.y0.values+30) & (py[:, None] < grp.y1.values-30))
        nexp[:, v] = inside.sum(1)
    out = {'nexp': nexp}
    alld = df[df.sid >= 0]
    cnt = alld.groupby(['sid', 'vis']).size()
    ndet = np.zeros((ns, nv))
    ndet[[sidx[s] for s in cnt.index.get_level_values(0)], cnt.index.get_level_values(1)] = cnt.values
    out['ndet'] = ndet
    for b in (1, 2):
        d = df[good_mask(df, b)]
        g = d.groupby(['sid', 'vis'])[f'w{b}mpro']
        med = g.median(); n = g.size()
        mad = g.apply(lambda s: 1.4826*np.median(np.abs(s-np.median(s))))
        sig = d.groupby(['sid', 'vis'])[f'w{b}sigmpro'].median()
        M = np.full((ns, nv), np.nan); E = np.full((ns, nv), np.nan); N = np.zeros((ns, nv))
        ii = [sidx[s] for s in med.index.get_level_values(0)]; jj = med.index.get_level_values(1)
        M[ii, jj] = med.values; N[ii, jj] = n.values
        E[ii, jj] = 1.2533*np.maximum(mad.values, sig.values)/np.sqrt(n.values)
        out[f'm{b}'] = M; out[f'e{b}'] = E; out[f'n{b}'] = N
    # Gültigkeit: Abdeckung, Detektionsanteil, genug gute Punkte
    frac = np.where(nexp > 0, ndet/np.maximum(nexp, 1), np.nan)
    out['frac'] = frac
    for b in (1, 2):
        rc = alld[alld[f'w{b}sigmpro'].notna()].groupby(['sid', 'vis']).size()
        nr = np.zeros((ns, nv))
        nr[[sidx[s] for s in rc.index.get_level_values(0)], rc.index.get_level_values(1)] = rc.values
        out[f'F{b}'] = (nexp >= 4) & (nr < 0.5*nexp)
        out[f'fr{b}'] = np.where(nexp >= 4, nr/np.maximum(nexp, 1), np.nan)     # abgedeckt, aber (fast) nicht nachgewiesen
        ok = (nexp >= 4) & (frac >= 0.6) & (out[f'n{b}'] >= 4)
        out[f'm{b}'][~ok] = np.nan
        # Nullpunkt je Besuch aus hellen, stabilen Quellen
        M = out[f'm{b}']; ref = np.nanmedian(M, 1)
        sel = (ref > 9) & (ref < 14) & (np.sum(np.isfinite(M), 1) >= 0.7*nv)
        zp = np.nanmedian(M[sel]-ref[sel, None], 0) if sel.sum() >= 5 else np.zeros(nv)
        zp = np.nan_to_num(zp)
        out[f'zp{b}'] = zp
        out[f'm{b}'] = M-zp
        out[f'e{b}'] = np.sqrt(out[f'e{b}']**2+0.02**2)   # Systematik-Boden
    return out

def runs(dev, sig, thr_mag, thr_sig, sign):
    """längste Folge aufeinanderfolgender gültiger Besuche mit Abweichung in Richtung sign"""
    best = (0, -1, -1); cur = 0; st = -1
    ok = np.isfinite(dev)
    idx = np.where(ok)[0]
    for k, j in enumerate(idx):
        hit = sign*dev[j] >= thr_mag and sign*dev[j] >= thr_sig*sig[j]
        if hit:
            if cur == 0: st = j
            cur += 1
            if cur > best[0]: best = (cur, st, j)
        else:
            cur = 0
    return best

def baseline(m):
    """Ruhehelligkeit: Median; bei Ausbrüchen/Abdunkelung bleibt der Median der Mehrheit"""
    return np.nanmedian(m)

def score(lc, thr_mag=0.2, thr_sig=5.0, thr_sig2=3.0, minrun=3):
    """Kandidaten: in W1 und W2 jeweils >= minrun aufeinanderfolgende Besuche mit gleicher Richtung,
    überlappend, Abweichung >= thr_mag und >= thr_sig sigma gegenüber dem Basiswert (frühe Besuche
    bei Trend, sonst Median)."""
    ns, nv = lc['m1'].shape
    rows = []
    for i in range(ns):
        m1, m2, e1, e2 = lc['m1'][i], lc['m2'][i], lc['e1'][i], lc['e2'][i]
        F1, F2 = lc['F1'][i].copy(), lc['F2'][i].copy()
        # 'nicht nachgewiesen' zählt nur, wenn die Quelle sonst sicher in jeder Belichtung steht
        if np.nanmedian(lc['fr1'][i]) < 0.85: F1[:] = False
        if np.nanmedian(lc['fr2'][i]) < 0.85: F2[:] = False
        n1, n2 = np.isfinite(m1).sum(), np.isfinite(m2).sum()
        if n1 < 5 or n2 < 5 or n1+F1.sum() < 8 or n2+F2.sum() < 8:
            continue
        res = {'i': i, 'nv1': n1, 'nv2': n2, 'w1': np.nanmedian(m1), 'w2': np.nanmedian(m2)}
        # Streuung von Besuch zu Besuch (robust)
        for b, m, e in ((1, m1, e1), (2, m2, e2)):
            dm = np.diff(m[np.isfinite(m)])
            res[f'jit{b}'] = 1.4826*np.median(np.abs(dm))/np.sqrt(2) if len(dm) > 3 else np.nan
        best = None
        for refmode in ('med', 'early', 'late'):
            for sgn in (-1, 1):   # -1: heller (Magnitude kleiner), +1: dunkler
                ok = True; info = {}
                for b, m, e, F in ((1, m1, e1, F1), (2, m2, e2, F2)):
                    f = np.where(np.isfinite(m))[0]
                    if refmode == 'med': ref = np.nanmedian(m)
                    elif refmode == 'early': ref = np.nanmedian(m[f[:4]])
                    else: ref = np.nanmedian(m[f[-4:]])
                    s = np.sqrt(e**2+(0.5*res[f'jit{b}'])**2)
                    dev = m-ref
                    dev = np.where(F & ~np.isfinite(m), 2*thr_mag, dev); s = np.where(F & ~np.isfinite(m), 0.01, s)
                    r = runs(dev, s, thr_mag, thr_sig if b == 1 else thr_sig2, sgn)
                    if r[0] < minrun: ok = False; break
                    info[b] = (r, ref, np.nanmax(sgn*(m-ref)))
                if not ok: continue
                (r1, ref1, a1), (r2, ref2, a2) = info[1], info[2]
                ov = min(r1[2], r2[2])-max(r1[1], r2[1])
                if ov < 1: continue
                nF = int(F1[r1[1]:r1[2]+1].sum()+F2[r2[1]:r2[2]+1].sum())
                cand = dict(mode=refmode, sign=sgn, nF=nF, run1=r1[0], run2=r2[0], s1=r1[1], e1=r1[2], s2=r2[1], e2=r2[2],
                            amp1=a1, amp2=a2)
                if best is None or a1 > best['amp1']: best = cand
        if best:
            res.update(best); rows.append(res)
    return pd.DataFrame(rows)

def prepare(df, ra0, dec0):
    df = df.copy()
    df['cc_flags'] = df.cc_flags.fillna('0000').astype(str).str.pad(4, fillchar='0')
    df['moon_masked'] = df.moon_masked.fillna('00').astype(str).str.zfill(2)
    vm = visits(df.mjd.values); df['vis'] = df.mjd.map(vm)
    df, pos = find_sources(df, ra0, dec0)
    cov = coverage(df)
    return df, pos, cov

def run_field(df, ra0, dec0, **kw):
    df, pos, cov = prepare(df, ra0, dec0)
    lc = visit_lc(df, pos, cov)
    sc = score(lc, **kw)
    return df, pos, cov, lc, sc

def appear(lc, lo=0.25, hi=0.8, minrun=3):
    """Auftauchen/Verschwinden: >= minrun abgedeckte Besuche mit Detektionsanteil < lo und
    >= minrun Besuche mit Anteil >= hi und gültigen W1- und W2-Werten, zeitlich getrennt (kein Wechselspiel)."""
    fr, ne = lc['frac'], lc['nexp']
    rows = []
    for i in range(fr.shape[0]):
        cov = ne[i] >= 4
        if cov.sum() < 8: continue
        f = np.where(cov, fr[i], np.nan)
        on = (f >= hi) & np.isfinite(lc['m1'][i]) & np.isfinite(lc['m2'][i])
        off = f < lo
        if on.sum() < minrun or off.sum() < minrun: continue
        jon, joff = np.where(on)[0], np.where(off)[0]
        # monoton: alle 'off' vor allen 'on' (Auftauchen) oder umgekehrt, Ausnahmen höchstens 1
        app = np.sum(joff[:, None] > jon[None, :]); dis = np.sum(joff[:, None] < jon[None, :])
        tot = len(jon)*len(joff)
        if app <= 1 or dis <= 1:
            rows.append(dict(i=i, kind='auftauchen' if app <= 1 else 'verschwinden', non=on.sum(), noff=off.sum(),
                             w1=np.nanmedian(lc['m1'][i]), w2=np.nanmedian(lc['m2'][i])))
    return pd.DataFrame(rows)
