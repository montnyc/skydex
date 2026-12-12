"""Einzeltransit-Suche in TESS-SPOC-FFI-Lichtkurven (S3, ohne Login).

Aufruf: python search.py <keylist.txt> <out_prefix> [nproc]
keylist: Zeilen 'sXXXX/target/.../..._lc.fits' (relativ zu mast/hlsp/tess-spoc/)

Je Lichtkurve:
  - PDCSAP, QUALITY==0, auf 30 min gebinnt (Jahr-4-Daten 10 min -> 3er-Bins)
  - Trend: gleitender Median 1,0 d je Segment (Segmente an Luecken > 0,5 d)
  - Kastenfilter fuer Dauern 1..14 h; SNR = -Kastenmittel / (1,4826*MAD aller Kastenmittel
    dieser Dauer) -> rotes Rauschen ist automatisch enthalten
  - die 3 staerksten getrennten Ereignisse (Abstand > 1 d) + Kennwerte zur Pruefung
  - Nullkontrolle: dieselbe Suche auf der invertierten Lichtkurve (beste 'Aufhellung')
  - Injektion: fuer ~6 % der Lichtkurven zusaetzlich ein kuenstlicher Transit in den
    Rohfluss, danach dieselbe komplette Kette
"""
import sys, io, os, json, time, threading, zlib
import numpy as np, requests
from astropy.io import fits
from scipy.ndimage import median_filter
from multiprocessing import Pool

B = 'https://stpubdata.s3.amazonaws.com/mast/hlsp/tess-spoc/'
DURS_H = np.array([1, 1.5, 2, 3, 4, 5, 6.5, 8, 10, 12, 14.0])
CAD = 1 / 48.  # 30 min
_loc = threading.local()


def fetch(key):
    s = getattr(_loc, 's', None)
    if s is None:
        s = _loc.s = requests.Session()
    for i in range(5):
        try:
            r = s.get(B + key, timeout=60)
            if r.status_code == 200:
                return r.content
        except Exception:
            time.sleep(1 + i)
    return None


def binned(t, arrs, cad):
    """auf 30-min-Raster binnen (Mittelwert) ab erstem Zeitpunkt"""
    nb = max(1, int(round(CAD / cad)))
    if nb == 1:
        return t, arrs
    idx = np.floor((t - t[0]) / CAD + 1e-6).astype(int)
    u, inv, cnt = np.unique(idx, return_inverse=True, return_counts=True)
    ok = cnt >= max(1, nb - 1)
    out_t = np.bincount(inv, t)[ok] / cnt[ok]
    out = [np.bincount(inv, a)[ok] / cnt[ok] for a in arrs]
    return out_t, out


def segments(t, gap=0.5):
    br = np.where(np.diff(t) > gap)[0] + 1
    return np.split(np.arange(len(t)), br)


def detrend(t, f, win=1.0):
    tr = np.empty_like(f)
    for s in segments(t):
        w = int(round(win / CAD)) | 1
        if len(s) < 5:
            tr[s] = np.median(f[s]); continue
        tr[s] = median_filter(f[s], size=min(w, (len(s) // 2) * 2 - 1 if len(s) > 2 else 1), mode='nearest')
    return f / tr - 1.0


def boxsearch(t, r, sign=1.0):
    """liefert fuer jede Dauer Arrays (center_t, mean, snr) nur ueber luekenlose Fenster"""
    res = []
    x = sign * r
    # Rasterindex: Position auf idealem 30-min-Gitter
    g = np.round((t - t[0]) / CAD).astype(int)
    cs = np.concatenate([[0], np.cumsum(x)])
    for D in DURS_H:
        n = max(1, int(round(D / 24 / CAD)))
        if len(x) <= n + 10:
            res.append(None); continue
        span = g[n - 1:] - g[:len(g) - n + 1]
        ok = span <= int(np.ceil(n * 1.25))  # hoechstens 25 % fehlende Punkte im Fenster
        m = (cs[n:] - cs[:-n]) / n
        tc = 0.5 * (t[n - 1:] + t[:len(t) - n + 1])
        mm = m[ok]
        if len(mm) < 20:
            res.append(None); continue
        sig = 1.4826 * np.median(np.abs(mm - np.median(mm)))
        if not sig > 0:
            res.append(None); continue
        snr = -(m - np.median(mm)) / sig
        snr[~ok] = 0
        res.append((n, tc, m, snr, sig))
    return res


def top_events(t, res, k=3, sep=1.0):
    cand = []
    for di, rr in enumerate(res):
        if rr is None: continue
        n, tc, m, snr, sig = rr
        j = np.argsort(snr)[::-1][:60]
        for jj in j:
            cand.append((snr[jj], tc[jj], DURS_H[di], -m[jj], jj, di))
    cand.sort(key=lambda c: -c[0])
    out = []
    for c in cand:
        if all(abs(c[1] - o[1]) > sep for o in out):
            out.append(c)
        if len(out) >= k: break
    return out


def event_metrics(t0, D_h, traw, qraw, tb, rb, bkg, c1, c2):
    D = D_h / 24
    inw = np.abs(tb - t0) < 0.5 * D
    oow = (np.abs(tb - t0) > 0.75 * D) & (np.abs(tb - t0) < 0.75 * D + 1.0)
    m = {}
    m['nin'] = int(inw.sum())
    m['frac_below'] = float(np.mean(rb[inw] < 0)) if inw.any() else 0.
    # Abstand zum naechsten Segmentrand / Datenluecke (Tage)
    segs = segments(tb)
    ed = 99.
    for s in segs:
        a, b = tb[s[0]], tb[s[-1]]
        if a - 0.1 <= t0 <= b + 0.1:
            ed = min(t0 - a, b - t0)
    m['edge_d'] = float(ed)
    # Qualitaetsflags (Rohdaten) im Fenster +-D
    w = np.abs(traw - t0) < D
    qq = np.bitwise_or.reduce(qraw[w]) if w.any() else 0
    m['qflags'] = int(qq)
    m['n_flag'] = int((qraw[w] != 0).sum())
    # Hintergrund und Zentroid in/out
    for name, a in (('bkg', bkg), ('c1', c1), ('c2', c2)):
        ai, ao = a[inw], a[oow]
        ai = ai[np.isfinite(ai)]; ao = ao[np.isfinite(ao)]
        if len(ai) >= 1 and len(ao) >= 5:
            sd = 1.4826 * np.median(np.abs(ao - np.median(ao))) + 1e-12
            m[name + '_shift'] = float(np.median(ai) - np.median(ao))
            m[name + '_z'] = float((np.median(ai) - np.median(ao)) / (sd / np.sqrt(len(ai))))
        else:
            m[name + '_shift'] = None; m[name + '_z'] = None
    return m


def run_one(t, f, q, bkg, c1, c2, cad):
    """komplette Kette ab Rohfluss"""
    good = np.isfinite(t) & np.isfinite(f) & (q == 0) & (f > 0)
    if good.sum() < 200:
        return None
    tg = t[good]
    tb, (fb, bb, c1b, c2b) = binned(tg, [f[good], bkg[good], c1[good], c2[good]], cad)
    fb = fb / np.nanmedian(fb)
    r = detrend(tb, fb)
    # grobe Ausreisser (> 8 sigma nach oben) entfernen
    s0 = 1.4826 * np.median(np.abs(r - np.median(r)))
    k = r < 8 * s0
    tb, r, bb, c1b, c2b = tb[k], r[k], bb[k], c1b[k], c2b[k]
    res = boxsearch(tb, r, 1.0)
    ev = top_events(tb, res)
    resn = boxsearch(tb, r, -1.0)
    evn = top_events(tb, resn, k=1)
    return dict(tb=tb, r=r, bb=bb, c1b=c1b, c2b=c2b, ev=ev, null=evn[0][0] if evn else 0., sig=s0)


def inject(t, f, q, rng):
    """Trapez-Transit in den Rohfluss; Tiefe log-uniform 300 ppm..2 %, Dauer 1.5..13 h;
    Mittelzeit zufaellig aus den gueltigen Messzeiten (nicht in Luecken)"""
    ok = np.isfinite(f) & np.isfinite(t) & (q == 0)
    tt = t[ok]
    t0 = rng.choice(tt[(tt > tt.min() + 0.3) & (tt < tt.max() - 0.3)])
    depth = 10 ** rng.uniform(np.log10(3e-4), np.log10(2e-2))
    D = rng.uniform(1.5, 13) / 24
    ing = 0.15 * D
    x = np.abs(t - t0)
    prof = np.clip((0.5 * D - x) / ing, 0, 1)
    return f * (1 - depth * prof), dict(t0=t0, depth=depth, dur_h=D * 24)


def process(key):
    b = fetch(key)
    if b is None:
        return dict(key=key, err='download')
    try:
        h = fits.open(io.BytesIO(b), memmap=False)
        h0 = h[0].header; d = h[1].data
        meta = dict(key=key, tic=int(h0['TICID']), sector=int(h0['SECTOR']), cam=int(h0['CAMERA']),
                    ccd=int(h0['CCD']), tmag=h0.get('TESSMAG'), ra=h0.get('RA_OBJ'), dec=h0.get('DEC_OBJ'),
                    rad=h0.get('RADIUS'), teff=h0.get('TEFF'), logg=h0.get('LOGG'))
        t = np.array(d['TIME'], float); f = np.array(d['PDCSAP_FLUX'], float)
        q = np.array(d['QUALITY'], int); bkg = np.array(d['SAP_BKG'], float)
        c1 = np.array(d['MOM_CENTR1'], float); c2 = np.array(d['MOM_CENTR2'], float)
        cad = float(np.nanmedian(np.diff(t)))
        if os.environ.get('NULLRUN') == '1':
            # Nullkontrolle: Lichtkurve am Median gespiegelt -> echte Transits werden zu Aufhellungen,
            # alles, was danach noch als 'Transit' durch alle Filter kommt, ist Fehlalarm
            f = 2 * np.nanmedian(f) - f
        out = run_one(t, f, q, bkg, c1, c2, cad)
        if out is None:
            return dict(meta, err='wenig Daten')
        evs = []
        for (snr, t0, D, dep, jj, di) in out['ev']:
            e = dict(snr=round(float(snr), 2), t0=round(float(t0), 4), dur_h=float(D), depth=float(dep))
            e.update(event_metrics(t0, D, t, q, out['tb'], out['r'], out['bb'], out['c1b'], out['c2b']))
            evs.append(e)
        meta.update(ev=evs, null=round(float(out['null']), 2), sig_ppm=round(out['sig'] * 1e6, 1),
                    npts=int(len(out['tb'])), cad_min=round(cad * 1440, 2))
        # Injektion fuer ~6 % (deterministisch ueber TIC+Sektor)
        seed = zlib.crc32(key.encode())
        if seed % 100 < 6 and os.environ.get('NULLRUN') != '1':
            rng = np.random.default_rng(seed)
            fi, inj = inject(t, f, q, rng)
            oi = run_one(t, fi, q, bkg, c1, c2, cad)
            if oi is not None and oi['ev']:
                best = oi['ev'][0]
                hit = [e for e in oi['ev'] if abs(e[1] - inj['t0']) < max(0.5 * inj['dur_h'] / 24, 0.1)]
                inj.update(best_snr=float(best[0]), rec_snr=float(hit[0][0]) if hit else 0.,
                           rec_rank=int(oi['ev'].index(hit[0])) if hit else -1)
            meta['inj'] = inj
        return meta
    except Exception as ex:
        return dict(key=key, err=repr(ex)[:200])


if __name__ == '__main__':
    kl, outp = sys.argv[1], sys.argv[2]
    npr = int(sys.argv[3]) if len(sys.argv) > 3 else 14
    keys = [l.strip() for l in open(kl) if l.strip()]
    done = set()
    if os.path.exists(outp + '.jsonl'):
        for l in open(outp + '.jsonl'):
            try: done.add(json.loads(l)['key'])
            except Exception: pass
    keys = [k for k in keys if k not in done]
    print('zu tun', len(keys), 'bereits', len(done), flush=True)
    t0 = time.time()
    with Pool(npr) as p, open(outp + '.jsonl', 'a') as fo:
        for i, r in enumerate(p.imap_unordered(process, keys, chunksize=4)):
            fo.write(json.dumps(r) + '\n')
            if i % 2000 == 0:
                fo.flush(); print(i, round(time.time() - t0), flush=True)
    print('fertig', time.time() - t0, flush=True)
