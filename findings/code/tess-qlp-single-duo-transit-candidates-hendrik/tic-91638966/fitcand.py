"""Trapez-Fit eines einzelnen Transits (Tiefe, Gesamtdauer T14, Mitte) mit Fehlern aus Bootstrap der Residuen.
Außerdem: Radius aus TIC (inkl. Fehler), Abschätzung der Periode für zentrale Transite aus der Sterndichte."""
import numpy as np
from scipy.optimize import least_squares


def trap(t, t0, dep, T14, fin):
    x = np.abs(t - t0)
    ti = np.clip(fin, 0.02, 0.5) * T14
    m = np.where(x <= T14 / 2 - ti, dep, np.where(x < T14 / 2, dep * (T14 / 2 - x) / ti, 0.0))
    return 1 - m


def fit(t, r, tc, dur, dep0):
    ok = np.isfinite(r) & (np.abs(t - tc) < max(3 * dur, 0.75))
    t, r = t[ok], r[ok]
    if len(t) < 15:
        return None
    p0 = [tc, max(dep0, 1e-4), max(dur * 1.2, 0.06), 0.15]
    lo = [tc - dur, 0, 0.03, 0.02]; hi = [tc + dur, 0.5, 1.5, 0.5]

    def res(p, tt, rr):
        return rr - trap(tt, *p)
    s = least_squares(res, p0, bounds=(lo, hi), args=(t, r))
    p = s.x
    resid = res(p, t, r)
    sd = 1.4826 * np.median(np.abs(resid - np.median(resid)))
    rng = np.random.default_rng(1)
    bs = []
    model = trap(t, *p)
    for k in range(150):
        # Block-Bootstrap der Residuen (Blocklänge ~ 1 h) für rotes Rauschen
        n = len(t); L = max(2, int(round((1 / 24) / np.median(np.diff(t)))))
        idx = np.concatenate([np.arange(i, i + L) % n for i in rng.integers(0, n, n // L + 2)])[:n]
        rr = model + resid[idx]
        try:
            bs.append(least_squares(res, p, bounds=(lo, hi), args=(t, rr)).x)
        except Exception:
            pass
    bs = np.array(bs)
    e = np.std(bs, axis=0) if len(bs) > 10 else np.full(4, np.nan)
    return dict(t0=float(p[0]), e_t0=float(e[0]), depth=float(p[1]), e_depth=float(e[1]),
                T14_h=float(p[2] * 24), e_T14_h=float(e[2] * 24), fin=float(p[3]), rms=float(sd), npt=int(len(t)))


def radius(depth, e_depth, rs, e_rs):
    """Rp in Erdradien, einfache Fehlerfortpflanzung (keine Verdünnung/ Randverdunkelung)."""
    k = np.sqrt(max(depth, 0))
    rp = k * rs * 109.08
    e = rp * np.sqrt((0.5 * e_depth / max(depth, 1e-9)) ** 2 + (e_rs / rs) ** 2) if rs > 0 else np.nan
    return float(rp), float(e)


def p_from_dur(T14_h, depth, rs, ms, b=0.0):
    """Periode (Tage) für einen Transit mit Dauer T14 bei Stoßparameter b (Kreisbahn)."""
    k = np.sqrt(max(depth, 0))
    rho = ms / rs ** 3 * 1.41  # g/cm3
    # T14 = P/pi * (R*/a) * sqrt((1+k)^2 - b^2);  a/R* = (G rho P^2 / 3 pi)^(1/3)
    G = 6.674e-8
    c = np.sqrt((1 + k) ** 2 - b ** 2)
    T = T14_h * 3600
    # T = P/pi * c / (G rho P^2/(3 pi))^(1/3)  -> P^(1/3) = T*pi/c * (G rho/(3 pi))^(1/3)
    P13 = T * np.pi / c * (G * rho / (3 * np.pi)) ** (1 / 3)
    return float(P13 ** 3 / 86400)
