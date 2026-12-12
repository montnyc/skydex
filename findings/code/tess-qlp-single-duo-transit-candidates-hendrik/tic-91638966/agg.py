"""Auswertung der Sektorläufe: Störzeitfenster, Schnitte, Nullkontrolle, Injektionen.

Funktionen werden von vet.py / calib.py importiert.
"""
import json, glob, os
import numpy as np

BIN = 0.2  # Tage


def load_sector(d):
    R = dict(ev=[], null=[], inj=[], lc=[], fail=0)
    for f in sorted(glob.glob(os.path.join(d, 'c*.json'))):
        x = json.load(open(f))
        for k in ('ev', 'null', 'inj', 'lc'):
            R[k] += x[k]
        R['fail'] += x['fail']
    return R


def bad_windows(R, k=3.0, nmin=4, snr=7.0):
    """Je (Kamera, CCD): Zeitbins (0,2 d), in denen auffällig viele Sterne (echt + invertiert)
    ein Ereignis haben -> Systematik (Streulicht, Momentum-Dumps, Lageregelung).
    Kriterium: Anzahl > k * Median + 4*sqrt(Median) (und >= nmin); dazu dasselbe je Kamera (4 CCDs zusammen)."""
    tt = {}
    for e in R['ev'] + R['null']:
        if e['snr'] >= snr:
            tt.setdefault((e['cam'], e['ccd']), []).append(e['tc'])
    keys = set((l[1], l[2]) for l in R['lc'])
    allt = np.concatenate([np.array(v) for v in tt.values()]) if tt else np.array([0.0])
    t0 = np.floor(allt.min()) - 1
    t1 = np.ceil(allt.max()) + 1
    edges = np.arange(t0, t1 + BIN, BIN)

    def flag(h):
        base = np.median(h[h > 0]) if np.any(h > 0) else 0.0
        return h > max(nmin, k * base + 4 * np.sqrt(base))

    camt = {}
    for (c, d), v in tt.items():
        camt.setdefault(c, []).extend(v)
    cbad = {c: flag(np.histogram(np.array(v), edges)[0]) for c, v in camt.items()}
    bad = {}
    for key in keys:
        h = np.histogram(np.array(tt.get(key, [])), edges)[0]
        b = flag(h) | cbad.get(key[0], np.zeros(len(edges) - 1, bool))
        b = b | np.roll(b, 1) | np.roll(b, -1)
        bad[key] = b
    return dict(edges=edges, bad=bad)


def in_bad(e, BW):
    b = BW['bad'].get((e['cam'], e['ccd']))
    if b is None:
        return False
    i = np.searchsorted(BW['edges'], e['tc']) - 1
    return 0 <= i < len(b) and bool(b[i])


def reason(e, BW, snr_min=7.5):
    """Grund für Verwerfen (None = besteht)."""
    if e['snr'] < snr_min:
        return 'snr'
    if in_bad(e, BW):
        return 'badtime'
    if e['dedge'] < 0.25:
        return 'edge'
    if e['depth_drop1'] < 0.6 * e['depth']:
        return 'outlier'
    if e['nhalf'] < 3:
        return 'shape'
    for k in ('pre', 'post'):
        v = e.get(k)
        if v is not None and np.isfinite(v) and v > 0.5 * e['depth']:
            return 'flank'
    v = e.get('d_bkg')
    if v is not None and np.isfinite(v) and abs(v) > 5:
        return 'bkg'
    return None
