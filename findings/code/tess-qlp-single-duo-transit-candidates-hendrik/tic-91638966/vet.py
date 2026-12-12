"""Nachprüfung von Einzel-/Doppeltransit-Kandidaten über mehrere Pipelines und alle Sektoren.

check(tic, events) -> dict
  events: Liste dict(sector, tc, dur, depth, snr)
  - holt alle QLP/TGLC/eleanor-lite/TESS-SPOC/SPOC-LC (fetch.all_lcs)
  - misst Tiefe/SNR an jedem Ereignis in jeder Pipeline
  - sucht in allen übrigen Sektoren/Pipelines nach weiteren Ereignissen (gleiche Tiefe/Dauer)
plot(...) -> PNG (Gesamt-LC + Ausschnitte je Ereignis und Pipeline)
"""
import os, sys, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import stsearch as S
import fetch as F

COL = {'QLP': '#1f77b4', 'TGLC': '#d62728', 'eleanor-lite': '#2ca02c', 'TESS-SPOC': '#9467bd',
       'SPOC-2min': '#8c564b', 'TESScut': '#ff7f0e'}
ORDER = list(COL)


def prep(x):
    t, f = x['t'], x['f']
    o = np.argsort(t)
    t, f = t[o], f[o]
    cad = np.median(np.diff(t))
    x['t'], x['f'] = t, f
    x['cad'] = cad
    x['r'] = S.detrend(t, f, window=1.5)
    # 30-min-gebinnte Version für Suche
    if cad < 0.015:
        lc = dict(t=t, f=x['r'], q=np.zeros(len(t), int), orbit=np.zeros(len(t), int))
        ok = np.isfinite(x['r'])
        b = S.bin30({k: v[ok] for k, v in lc.items()})
        x['tb'], x['rb'] = b['t'], b['f']
    else:
        x['tb'], x['rb'] = t, x['r']
    return x


def measure(x, tc, dur):
    """Tiefe und SNR eines Kastens (Breite dur) bei tc in einer LC."""
    t, r = x['tb'], x['rb']
    ok = np.isfinite(r)
    t, r = t[ok], r[ok]
    inb = np.abs(t - tc) < dur / 2
    n_exp = dur / (1 / 48.)
    if inb.sum() < max(2, 0.5 * n_exp):
        return None
    oot = (np.abs(t - tc) > 0.6 * dur) & (np.abs(t - tc) < 0.6 * dur + 1.0)
    if oot.sum() < 6:
        return None
    dep = float(np.median(r[oot]) - np.mean(r[inb]))
    da, nn = S.box_stats(t, r, dur)
    g = nn >= 0.6 * n_exp
    step = max(1, int(round(n_exp)))
    sm = da[g][::step]
    s = 1.4826 * np.median(np.abs(sm - np.median(sm))) if len(sm) > 8 else np.nan
    return dict(depth=dep, snr=float(dep / s) if s > 0 else np.nan, n=int(inb.sum()), noise=float(s))


def check(tic, events, lcs=None, light=False):
    if lcs is None:
        so = set(e['sector'] for e in events) if light else None
        lcs = [prep(x) for x in F.all_lcs(tic, sectors_other=so)]
    res = dict(tic=int(tic), pipes=sorted(set((x['pipe'], x['sector']) for x in lcs)), ev=[], other=[])
    for e in events:
        row = dict(e)
        row['meas'] = {}
        for x in lcs:
            m = measure(x, e['tc'], e['dur'])
            if m is not None:
                row['meas'][f"{x['pipe']}:S{x['sector']}"] = m
        res['ev'].append(row)
    # weitere Ereignisse in allen LCs (gleiche Dauer +-50 %)
    for x in lcs:
        ok = np.isfinite(x['rb'])
        if ok.sum() < 100:
            continue
        evs, _ = S.find_events(x['tb'][ok], x['rb'][ok], 1 / 48., snr_min=6.0, nmax=6)
        for v in evs:
            if any(abs(v['tc'] - e['tc']) < 0.3 for e in events):
                continue
            v['pipe'] = x['pipe']; v['sector'] = x['sector']
            res['other'].append(v)
    return res, lcs


def binlc(t, f, w):
    ok = np.isfinite(f)
    t, f = t[ok], f[ok]
    if len(t) == 0:
        return t, f
    k = np.floor((t - t[0]) / w).astype(int)
    n = np.bincount(k)
    g = n > 0
    return (np.bincount(k, t) / np.maximum(n, 1))[g], (np.bincount(k, f) / np.maximum(n, 1))[g]


def plot(res, lcs, title, out, depth):
    evs = res['ev']
    nev = len(evs)
    fig = plt.figure(figsize=(14, 3.0 + 3.0 * nev))
    gs = fig.add_gridspec(1 + nev, 1, height_ratios=[1.1] + [1.3] * nev)
    ax = fig.add_subplot(gs[0])
    main = [x for x in lcs if x['pipe'] == 'QLP'] or lcs
    secs = sorted(set(x['sector'] for x in main))
    # Gesamt-LC: Sektoren nebeneinander (komprimierte Zeitachse)
    xo = 0.0
    ticks = []
    for s in secs:
        xs = [x for x in main if x['sector'] == s][0]
        t, r = xs['tb'], xs['rb']
        ok = np.isfinite(r)
        if not ok.any():
            continue
        t0 = t[ok][0]
        ax.plot(t[ok] - t0 + xo, r[ok], '.', ms=1.2, color='0.55')
        tb, rb = binlc(t[ok], r[ok], 0.125)
        ax.plot(tb - t0 + xo, rb, '.', ms=2.5, color=COL.get(xs['pipe'], 'k'))
        for e in evs:
            if t[ok][0] - 0.5 < e['tc'] < t[ok][-1] + 0.5:
                ax.axvline(e['tc'] - t0 + xo, color='r', alpha=0.35, lw=4)
        ticks.append((xo + (t[ok][-1] - t0) / 2, 'S%d' % s))
        xo += t[ok][-1] - t0 + 2.0
        ax.axvline(xo - 1.0, color='k', lw=0.5, alpha=0.3)
    ax.set_xticks([a for a, b in ticks]); ax.set_xticklabels([b for a, b in ticks], fontsize=7)
    ax.set_ylim(1 - 2.2 * depth, 1 + 1.2 * depth)
    ax.set_ylabel('rel. Fluss (%s)' % main[0]['pipe'])
    ax.set_title(title, fontsize=10)
    for k, e in enumerate(evs):
        a = fig.add_subplot(gs[1 + k])
        win = max(2.5 * e['dur'], 0.8)
        off = 0.0
        step = 1.6 * depth
        sel = [x for x in lcs if np.any(np.abs(x['t'] - e['tc']) < e['dur'])]
        sel.sort(key=lambda x: ORDER.index(x['pipe']) if x['pipe'] in ORDER else 9)
        for x in sel:
            m = np.abs(x['t'] - e['tc']) < win
            c = COL.get(x['pipe'], 'k')
            a.plot((x['t'][m] - e['tc']) * 24, x['r'][m] - off, '.', ms=2, color=c, alpha=0.35)
            tb, rb = binlc(x['t'][m], x['r'][m], 1 / 48.)
            a.plot((tb - e['tc']) * 24, rb - off, 'o-', ms=3, lw=0.6, color=c)
            mm = e['meas'].get(f"{x['pipe']}:S{x['sector']}")
            lab = '%s S%d' % (x['pipe'], x['sector'])
            if mm:
                lab += '  Tiefe %.1f ppt, SNR %.1f' % (mm['depth'] * 1e3, mm['snr'])
            a.text(-win * 24 * 0.98, 1 - off + 0.35 * depth, lab, color=c, fontsize=8)
            off += step
        a.axvspan(-e['dur'] * 12, e['dur'] * 12, color='r', alpha=0.07)
        a.set_ylim(1 - off - 0.5 * depth, 1 + 0.9 * depth)
        a.set_xlim(-win * 24, win * 24)
        a.set_xlabel('Stunden relativ zu BTJD %.3f (Sektor %d)' % (e['tc'], e['sector']))
        a.set_ylabel('rel. Fluss (versetzt)')
    fig.tight_layout()
    fig.savefig(out, dpi=100)
    plt.close(fig)
