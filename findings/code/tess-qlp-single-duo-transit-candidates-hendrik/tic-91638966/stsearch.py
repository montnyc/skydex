"""Einzeltransit-Suche in TESS-FFI-Lichtkurven (QLP/TGLC/eigene).

Kernfunktionen:
  read_qlp(bytes|path)       -> dict mit t, f (SAP), q, orbit, bkg, x, y
  detrend(t, f)              -> normierter, trendbereinigter Fluss (wotan biweight)
  find_events(t, r, ...)     -> Liste einzelner kastenförmiger Einbrüche mit Merkmalen
  inject(t, f, t0, dur, dep) -> Fluss mit eingepflanztem Trapez-Transit
"""
import io
import numpy as np
from astropy.io import fits
from wotan import flatten

DURS_H = np.array([2.0, 3.0, 4.5, 6.0, 8.0, 10.5, 14.0])  # Kastenbreiten (Stunden)


def read_qlp(src):
    if isinstance(src, (bytes, bytearray)):
        src = io.BytesIO(src)
    with fits.open(src, memmap=False) as h:
        hd = h[0].header
        d = h[1].data
        out = dict(t=np.array(d['TIME'], float), f=np.array(d['SAP_FLUX'], float),
                   q=np.array(d['QUALITY'], int), orbit=np.array(d['ORBITID'], int),
                   bkg=np.array(d['SAP_BKG'], float), x=np.array(d['SAP_X'], float),
                   y=np.array(d['SAP_Y'], float))
        meta = dict(tic=int(hd['TICID']), sector=int(hd['SECTOR']), cam=int(hd['CAMERA']),
                    ccd=int(hd['CCD']), ra=float(hd['RA_OBJ']), dec=float(hd['DEC_OBJ']),
                    tmag=float(hd['TESSMAG']), rad=float(hd['RADIUS']), teff=float(hd['TEFF']))
    return out, meta


def clean(lc):
    m = (lc['q'] == 0) & np.isfinite(lc['t']) & np.isfinite(lc['f']) & (lc['f'] > 0)
    return {k: v[m] for k, v in lc.items()}


def bin30(lc, w=1 / 48.):
    """Kürzere Kadenzen (10 min / 200 s) auf 30 min mitteln (nur volle Bins >= 2 Punkte)."""
    t = lc['t']
    k = np.floor((t - t[0]) / w).astype(int)
    n = np.bincount(k)
    g = n >= 2
    out = {}
    for key, v in lc.items():
        if key in ('q', 'orbit'):
            continue
        out[key] = (np.bincount(k, weights=v) / np.maximum(n, 1))[g]
    out['q'] = np.zeros(g.sum(), int)
    out['orbit'] = np.zeros(g.sum(), int)
    return out


def segments(t, gap=0.5):
    """Indexgrenzen zusammenhängender Abschnitte (Lücke > gap Tage)."""
    br = np.where(np.diff(t) > gap)[0] + 1
    return np.concatenate([[0], br, [len(t)]])


def detrend(t, f, window=1.5):
    r = np.full_like(f, np.nan)
    seg = segments(t)
    for a, b in zip(seg[:-1], seg[1:]):
        if b - a < 10:
            continue
        ff = f[a:b] / np.nanmedian(f[a:b])
        tr = flatten(t[a:b], ff, method='biweight', window_length=window,
                     edge_cutoff=0.0, break_tolerance=0.5, return_trend=True)[1]
        r[a:b] = ff / tr
    return r


def box_stats(t, r, dur):
    """Gleitender Kasten (Breite dur Tage) zentriert auf jedem Datenpunkt.
    Rückgabe: Mittelwert-Defizit (1 - Mittel), Anzahl Punkte."""
    c = np.concatenate([[0.0], np.cumsum(r)])
    lo = np.searchsorted(t, t - dur / 2, 'left')
    hi = np.searchsorted(t, t + dur / 2, 'right')
    n = hi - lo
    s = c[hi] - c[lo]
    with np.errstate(invalid='ignore', divide='ignore'):
        mean = s / n
    return 1.0 - mean, n


def find_events(t, r, cad, snr_min=6.0, nmax=4, extra=None):
    """Sucht bis zu nmax einzelne Einbrüche. cad = Kadenz (Tage).
    Rauschen je Kastenbreite = robuste Streuung aller Kastenmittel (enthält rotes Rauschen)."""
    ok = np.isfinite(r)
    t = t[ok]; r = r[ok]
    if len(t) < 100:
        return [], {}
    seg = segments(t)
    starts = t[seg[:-1]]; ends = t[seg[1:] - 1]
    res = []
    sig1 = 1.4826 * np.median(np.abs(r - np.median(r)))
    best = []
    for D in DURS_H / 24.0:
        dep, n = box_stats(t, r, D)
        nexp = D / cad
        good = n >= 0.6 * nexp
        if good.sum() < 20:
            continue
        # robuste Streuung der Kastenmittel nur aus nicht überlappenden Stichproben
        idx = np.where(good)[0]
        step = max(1, int(round(nexp)))
        samp = dep[idx[::step]]
        sD = 1.4826 * np.median(np.abs(samp - np.median(samp)))
        sD = max(sD, sig1 / np.sqrt(nexp))
        snr = np.where(good, dep / sD, 0.0)
        best.append((D, snr, dep, n, sD))
    if not best:
        return [], {}
    S = np.array([b[1] for b in best])  # (nD, nt)
    masked = np.zeros(len(t), bool)
    stats = dict(sig1=float(sig1), sD=[float(b[4]) for b in best])
    for k in range(nmax):
        Sm = np.where(masked[None, :], 0.0, S)
        i_d, i_t = np.unravel_index(np.argmax(Sm), Sm.shape)
        s = Sm[i_d, i_t]
        if s < snr_min:
            break
        D, _, dep, n, sD = best[i_d]
        tc = t[i_t]
        # Feinzentrierung: Mittelpunkt der Punkte im Kasten
        inb = np.abs(t - tc) < D / 2
        ev = dict(tc=float(tc), dur=float(D), depth=float(dep[i_t]), snr=float(s),
                  n=int(n[i_t]), sD=float(sD))
        # Abstand zu Lücke / Abschnittsrand
        ev['dedge'] = float(np.min(np.concatenate([np.abs(tc - starts), np.abs(tc - ends)])))
        # Ausreißer-Test: Tiefe ohne den tiefsten Punkt
        rin = r[inb]
        if len(rin) > 2:
            rr = np.sort(rin)[1:]
            ev['depth_drop1'] = float(1 - rr.mean())
        else:
            ev['depth_drop1'] = 0.0
        # Anzahl Punkte unter halber Tiefe (Form)
        ev['nhalf'] = int(np.sum(1 - rin > 0.5 * ev['depth']))
        # Flanken: Mittel direkt davor/danach (je 1 Dauer)
        pre = (t > tc - 1.5 * D) & (t < tc - 0.5 * D)
        post = (t > tc + 0.5 * D) & (t < tc + 1.5 * D)
        ev['pre'] = float(1 - r[pre].mean()) if pre.any() else np.nan
        ev['post'] = float(1 - r[post].mean()) if post.any() else np.nan
        if extra is not None:
            for key, arr in extra.items():
                a = arr[ok]
                oot = (np.abs(t - tc) > D) & (np.abs(t - tc) < 3 * D)
                if oot.sum() > 3 and inb.sum() > 1:
                    sd = np.std(a[oot]) + 1e-12
                    ev['d_' + key] = float((np.mean(a[inb]) - np.mean(a[oot])) / (sd / np.sqrt(inb.sum())))
                else:
                    ev['d_' + key] = np.nan
        res.append(ev)
        masked |= np.abs(t - tc) < max(D, 0.5)
    return res, stats


def trapezoid(t, t0, dur, depth, ingress_frac=0.15):
    x = np.abs(t - t0)
    half = dur / 2
    ti = ingress_frac * dur
    m = np.zeros_like(t)
    full = x <= half - ti
    m[full] = depth
    ing = (x > half - ti) & (x < half)
    m[ing] = depth * (half - x[ing]) / ti
    return 1 - m


def inject(t, f, t0, dur, depth):
    return f * trapezoid(t, t0, dur, depth)
