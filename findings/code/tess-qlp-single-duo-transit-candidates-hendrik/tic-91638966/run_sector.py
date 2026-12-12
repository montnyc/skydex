"""Durchlauf über alle QLP-Lichtkurven eines Sektors für die Stichprobe.

Aufruf: python3 run_sector.py SECTOR URLLISTE SAMPLE.npy OUTDIR [NPROC]
 - SAMPLE.npy: sortiertes int64-Array der TIC-IDs der Stichprobe
Je Chunk (400 LC) eine JSON-Datei mit:
  ev   : Ereignisse (echt)
  null : Ereignisse in invertierter Lichtkurve (Nullkontrolle)
  inj  : Injektionen (10 % der LC) mit bestem passendem Ereignis
  lc   : je LC [tic, cam, ccd, npts, sig1, sD_6h]
"""
import sys, os, json, re, time, threading
import numpy as np
from concurrent.futures import ThreadPoolExecutor
from multiprocessing import Pool
import requests

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import stsearch as S

CH = 400
loc = threading.local()


def get(u):
    s = getattr(loc, 's', None)
    if s is None:
        s = loc.s = requests.Session()
    for a in range(4):
        try:
            r = s.get(u, timeout=60)
            if r.ok:
                return r.content
            if r.status_code == 404:
                return None
        except Exception:
            pass
        time.sleep(2 + 3 * a)
    return None


def match(evs, t0, dur):
    best = None
    for e in evs:
        if abs(e['tc'] - t0) < max(dur / 2, 0.1):
            if best is None or e['snr'] > best['snr']:
                best = e
    return best


def work(args):
    ci, urls, outdir, seed = args
    out = os.path.join(outdir, 'c%05d.json' % ci)
    if os.path.exists(out):
        return ci, 0
    rng = np.random.default_rng(seed)
    with ThreadPoolExecutor(int(os.environ.get('NTHR', 8))) as ex:
        blobs = list(ex.map(get, urls))
    R = dict(ev=[], null=[], inj=[], lc=[], fail=0)
    for u, b in zip(urls, blobs):
        if b is None:
            R['fail'] += 1
            continue
        try:
            lc, meta = S.read_qlp(b)
            lc = S.clean(lc)
            if len(lc['t']) > 50 and np.median(np.diff(lc['t'])) < 0.015:
                lc = S.bin30(lc)
            if len(lc['t']) < 200:
                continue
            t = lc['t']
            cad = float(np.median(np.diff(t)))
            r = S.detrend(t, lc['f'])
            extra = {'bkg': lc['bkg'], 'x': lc['x'], 'y': lc['y']}
            ev, st = S.find_events(t, r, cad, snr_min=6.0, nmax=8, extra=extra)
            tic = meta['tic']
            for e in ev:
                e['tic'] = tic; e['cam'] = meta['cam']; e['ccd'] = meta['ccd']
            R['ev'] += ev
            nv, _ = S.find_events(t, 2.0 - r, cad, snr_min=6.0, nmax=8, extra=extra)
            for e in nv:
                e['tic'] = tic; e['cam'] = meta['cam']; e['ccd'] = meta['ccd']
            R['null'] += nv
            sd6 = st['sD'][3] if len(st.get('sD', [])) > 3 else np.nan
            ok = np.isfinite(r)
            sg = S.segments(t[ok])
            segs = [[round(float(t[ok][a]), 4), round(float(t[ok][b - 1]), 4)] for a, b in zip(sg[:-1], sg[1:])]
            R['lc'].append([tic, meta['cam'], meta['ccd'], int(ok.sum()),
                            st.get('sig1', np.nan), sd6, meta['tmag'], segs])
            if rng.random() < 0.10:
                ok = np.isfinite(r)
                t0 = rng.uniform(t[ok][0] + 0.2, t[ok][-1] - 0.2)
                dur = np.exp(rng.uniform(np.log(2 / 24), np.log(14 / 24)))
                dep = np.exp(rng.uniform(np.log(3e-4), np.log(3e-2)))
                fi = S.inject(t, lc['f'], t0, dur, dep)
                ri = S.detrend(t, fi)
                evi, _ = S.find_events(t, ri, cad, snr_min=6.0, nmax=8, extra=extra)
                m = match(evi, t0, dur)
                # wie viel Daten liegen im injizierten Transit?
                nin = int(np.sum(np.abs(t[ok] - t0) < dur / 2))
                R['inj'].append(dict(tic=tic, cam=meta['cam'], ccd=meta['ccd'], t0=t0, dur=dur,
                                     dep=dep, nin=nin, sD6=sd6, m=m))
        except Exception as ex:
            R['fail'] += 1
    with open(out + '.tmp', 'w') as fh:
        json.dump(R, fh, default=float)
    os.replace(out + '.tmp', out)
    return ci, len(urls)


def tic_of(u):
    m = re.search(r'-(\d{16})_tess', u)
    return int(m.group(1))


if __name__ == '__main__':
    sec, ulist, samp, outdir = sys.argv[1:5]
    nproc = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    os.makedirs(outdir, exist_ok=True)
    sample = np.load(samp)
    urls = [l.strip() for l in open(ulist) if l.strip()]
    tics = np.array([tic_of(u) for u in urls])
    keep = np.isin(tics, sample)
    urls = [u for u, k in zip(urls, keep) if k]
    if os.environ.get('SHUFFLE'):
        rng = np.random.default_rng(int(os.environ['SHUFFLE']))
        urls = [urls[i] for i in rng.permutation(len(urls))]
    print('sector', sec, 'urls in sample', len(urls), flush=True)
    jobs = [(i, urls[i * CH:(i + 1) * CH], outdir, int(sec) * 100000 + i)
            for i in range((len(urls) + CH - 1) // CH)]
    t0 = time.time(); n = 0
    with Pool(nproc) as p:
        for k, (ci, m) in enumerate(p.imap_unordered(work, jobs)):
            n += m
            if k % 20 == 0:
                print(f'{k}/{len(jobs)} chunks, {n} LC, {n/(time.time()-t0+1e-9):.0f}/s', flush=True)
    print('DONE', sec, time.time() - t0, flush=True)
