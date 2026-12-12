"""Doppeltransit-Pruefung: zwei Ereignisse desselben Sterns in zwei Sektoren.
- Trapezanpassung je Ereignis (QLP SAP), Tiefen- und Dauervergleich (gerade/ungerade-Ersatz: Ereignis A vs. B)
- zweite Pipeline: TESS-SPOC-FFI im aelteren Sektor (falls vorhanden, <= S81), eigene TESScut-Photometrie + Differenzbild in beiden Sektoren
- erlaubte Perioden P = dT/n: n verworfen, wenn ein vorhergesagter Transit in gueltigen Daten eines der beiden Sektoren laege
- Sekundaerbedeckung: Kasten gleicher Dauer bei Phase 0,5 fuer jede erlaubte Periode (bester Wert)
- PNG: beide Transitausschnitte + ganze Lichtkurven
Aufruf: python duo.py <duo.json> <outdir>   (duo.json: [{tic, s1, t1, s2, t2, dur_h}])"""
import sys, os, io, json, numpy as np, requests
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import search as S, search_qlp as Q, vet as V, classify as C
from astropy.io import fits
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def spoc_key(tic, sec):
    """TESS-SPOC-FFI-Pfad (Verzeichnis nach TIC-Ziffern)"""
    s = '%016d' % tic
    return 's%04d/target/%s/%s/%s/%s/hlsp_tess-spoc_tess_phot_%s-s%04d_tess_v1_lc.fits' % (sec, s[:4], s[4:8], s[8:12], s[12:], s, sec)


def spoc_lc(tic, sec):
    if sec > 81: return None
    b = V._get(V.S3 + 'mast/hlsp/tess-spoc/' + spoc_key(tic, sec))
    if b is None: return None
    d = fits.open(io.BytesIO(b))[1].data
    t = np.array(d['TIME'], float); f = np.array(d['PDCSAP_FLUX'], float); q = np.array(d['QUALITY'], int)
    m = np.isfinite(t) & np.isfinite(f) & (q == 0)
    return t[m], f[m] / np.nanmedian(f[m])


def box_at(tb, fb, tx, D):
    """Tiefe (lokal trendbereinigt) und SNR an fester Zeit"""
    w = np.abs(tb - tx) < 1.0 + D
    if w.sum() < 10: return None, None
    t, f = tb[w], fb[w]
    o = np.abs(t - tx) > 0.75 * D; i = np.abs(t - tx) < 0.4 * D
    if o.sum() < 8 or i.sum() < 1: return None, None
    p = np.polyfit(t[o] - tx, f[o], 2); f = f / np.polyval(p, t - tx)
    sd = 1.4826 * np.median(np.abs(f[o] - np.median(f[o])))
    dep = 1 - f[i].mean()
    return float(dep), float(dep / (sd / np.sqrt(i.sum())))


def run(c, outd):
    tic = c['tic']; res = dict(c)
    lcs = {}
    for k in ('1', '2'):
        s, t0 = c['s' + k], c['t' + k]
        h0, tb, fb = C.prepare(tic, s)
        lcs[k] = (tb, fb)
        fr = C.fit(tb, fb, t0, c['dur_h'] / 24)
        res['fit' + k] = fr
        res['t' + k] = fr['t0']
        sp = spoc_lc(tic, s)
        if sp is not None:
            res['spoc_tiefe_snr' + k] = box_at(sp[0], sp[1], fr['t0'], fr['T14_h'] / 24)
        res['hdr'] = dict(tmag=h0.get('TESSMAG'), ra=h0.get('RA_OBJ'), dec=h0.get('DEC_OBJ'), rad=h0.get('RADIUS'),
                          teff=h0.get('TEFF'), logg=h0.get('LOGG'))
        try:
            tc = V.tesscut(h0['RA_OBJ'], h0['DEC_OBJ'], s, cache=os.path.join(outd, 'tc'))
            px = V.pixel_test(tc, h0['RA_OBJ'], h0['DEC_OBJ'], fr['t0'], fr['T14_h'])
            res['pix' + k] = {x: px.get(x) for x in ['diff_off_px', 'diff_peak_pix_off', 'ap_depth']}
            if 'own_t' in px:
                res['eigen_tiefe_snr' + k] = box_at(px['own_t'], px['own_f'], fr['t0'], fr['T14_h'] / 24)
                res['_own' + k] = (px['own_t'], px['own_f'])
            res['_px' + k] = px
        except Exception as e:
            res['pix' + k] = 'TESScut fehlgeschlagen: ' + repr(e)[:80]
    f1, f2 = res['fit1'], res['fit2']
    res['tiefen_diff_sigma'] = float(abs(f1['tiefe'] - f2['tiefe']) / np.hypot(f1['tiefe_err'], f2['tiefe_err']))
    res['dauer_diff_sigma'] = float(abs(f1['T14_h'] - f2['T14_h']) / np.hypot(f1['T14_err_h'], f2['T14_err_h']))
    dT = res['t2'] - res['t1']
    D = 0.5 * (f1['T14_h'] + f2['T14_h']) / 24
    allowed = []
    for n in range(1, int(abs(dT) / 5) + 1):
        P = abs(dT) / n
        bad = False
        for k, (tb, fb) in lcs.items():
            t0 = res['t' + k]
            kk = np.arange(int(np.floor((tb.min() - t0) / P)) - 1, int(np.ceil((tb.max() - t0) / P)) + 2)
            for j in kk:
                if j == 0: continue
                if C.covered(tb, t0 + j * P, D): bad = True; break
            if bad: break
        if not bad: allowed.append(P)
    res['dT_d'] = float(dT)
    res['n_erlaubt'] = len(allowed)
    res['P_erlaubt_d'] = [round(p, 3) for p in allowed[:12]] + (['...'] if len(allowed) > 12 else [])
    res['P_max_d'] = round(max(allowed), 2) if allowed else None
    res['P_min_erlaubt_d'] = round(min(allowed), 2) if allowed else None
    # Sekundaerbedeckung bei Phase 0,5 fuer erlaubte Perioden (sofern in Daten)
    sec = []
    for P in allowed:
        for k, (tb, fb) in lcs.items():
            for j in range(-3, 4):
                tx = res['t' + k] + (j + 0.5) * P
                if C.covered(tb, tx, D):
                    dd, sn = box_at(tb, fb, tx, D)
                    if sn is not None: sec.append((sn, P))
    res['sekundaer_max_snr'] = round(max(sec)[0], 2) if sec else None
    # PNG
    fig, axs = plt.subplots(2, 2, figsize=(13, 7.5), gridspec_kw=dict(height_ratios=[1, 1.4]))
    for col, k in enumerate(('1', '2')):
        tb, fb = lcs[k]; t0 = res['t' + k]; s = c['s' + k]
        ax = axs[0, col]; ax.plot(tb, fb, '.', ms=1.5, color='k'); ax.axvline(t0, color='r', alpha=0.4)
        ax.set_title(f'TIC {tic}  Sektor {s}  (QLP SAP, 30 min)', fontsize=9); ax.set_xlabel('BTJD')
        ax = axs[1, col]
        series = [('QLP SAP', tb, fb)]
        sp = spoc_lc(tic, s)
        if sp is not None: series.append(('TESS-SPOC PDCSAP', sp[0], sp[1]))
        if '_own' + k in res: series.append(('eigene 3x3 (TESScut)', *res['_own' + k]))
        off = 0; step = max(2.5 * f1['tiefe'], 0.01)
        for name, tt, ff in series:
            t2, f2_ = V.detr(tt, ff, t0, D, 1.0)
            ax.plot((t2 - t0) * 24, f2_ - off, '.', ms=2, color='0.6')
            if np.nanmedian(np.diff(t2)) < 0.019:
                b1, b2 = V.binlc(t2, f2_, 0.0208); ax.plot((b1 - t0) * 24, b2 - off, 'o', ms=3)
            ax.text(-24, 1 - off + 0.2 * step, name, fontsize=8)
            off += step
        tm = np.linspace(-1, 1, 400) / 1 + t0
        fr = res['fit' + k]
        ax.plot((tm - t0) * 24, C.trap(tm, fr['t0'], fr['tiefe'], fr['T14_h'] / 24, fr['f23']), 'r-', lw=1)
        ax.set_xlim(-24, 24); ax.set_xlabel('Stunden seit Transitmitte')
        ax.set_title(f"t0={t0:.3f} BTJD  Tiefe={fr['tiefe']*1e6:.0f}±{fr['tiefe_err']*1e6:.0f} ppm  T14={fr['T14_h']:.1f} h", fontsize=9)
    fig.suptitle(f"TIC {tic}: Doppeltransit-Kandidat, dT={dT:.2f} d, erlaubte Perioden: {res['n_erlaubt']} (max {res['P_max_d']} d)", fontsize=10)
    fig.tight_layout(); fn = os.path.join(outd, f'TIC{tic}_duo.png'); fig.savefig(fn, dpi=90); plt.close(fig)
    res['png'] = os.path.basename(fn)
    # Pixelbilder
    fig, axs = plt.subplots(1, 4, figsize=(13, 3.4))
    for i, k in enumerate(('1', '2')):
        px = res.get('_px' + k)
        if px and 'diff' in px:
            axs[2 * i].imshow(px['oot'], origin='lower', cmap='gray'); axs[2 * i].plot(px['x0'], px['y0'], 'r+', ms=12)
            axs[2 * i].set_title(f"S{c['s'+k]} Pixel aussen", fontsize=8)
            axs[2 * i + 1].imshow(px['diff'], origin='lower'); axs[2 * i + 1].plot(px['x0'], px['y0'], 'r+', ms=12)
            if 'diff_cx' in px: axs[2 * i + 1].plot(px['diff_cx'], px['diff_cy'], 'wx', ms=10)
            axs[2 * i + 1].set_title(f"S{c['s'+k]} Differenz aus-in", fontsize=8)
    fig.tight_layout(); fn2 = os.path.join(outd, f'TIC{tic}_pixel.png'); fig.savefig(fn2, dpi=80); plt.close(fig)
    res['png_pixel'] = os.path.basename(fn2)
    for k in list(res):
        if k.startswith('_'): res.pop(k)
    return res


if __name__ == '__main__':
    cands = json.load(open(sys.argv[1])); outd = sys.argv[2]; os.makedirs(outd, exist_ok=True)
    out = []
    for c in cands:
        try:
            r = run(c, outd)
        except Exception as e:
            import traceback; r = dict(c, fehler=traceback.format_exc()[-300:])
        out.append(r); print(json.dumps(r, default=float)[:400], flush=True)
        json.dump(out, open(os.path.join(outd, 'duo.json'), 'w'), indent=1, default=float)
