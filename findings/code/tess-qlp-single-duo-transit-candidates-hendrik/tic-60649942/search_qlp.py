"""Einzeltransit-Suche auf QLP-Lichtkurven der neuesten Nordsektoren (gleiche Kette wie search.py).

Aufruf: python search_qlp.py <jobs.txt> <out_prefix> [nproc]
jobs: Zeilen 'tic sector' (Reihenfolge = Bearbeitungsreihenfolge)
Ablauf je Job: 2880-Byte-Primaerheader per Range-Request -> nur T 12..13,5, log g >= 3,8 oder unbekannt,
Radius <= 2,5 R_sun oder unbekannt -> ganze Datei -> SAP_FLUX (QUALITY==0), Hintergrund SAP_BKG,
Zentroid SAP_X/SAP_Y -> run_one() aus search.py (30-min-Bins, 1-d-Median, Kastenfilter 1..14 h).
NULLRUN=1: Fluss am Median gespiegelt (Nullkontrolle ueber die ganze Kette). Injektion bei ~6 %.
"""
import sys, io, os, json, time, zlib, threading
import numpy as np, requests
from astropy.io import fits
from multiprocessing import Pool
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import search as S

B = 'https://stpubdata.s3.amazonaws.com/mast/hlsp/qlp/'
TMIN, TMAX = float(os.environ.get('TMIN', 12.0)), float(os.environ.get('TMAX', 13.5))
_loc = threading.local()


def key(tic, sec):
    s = '%016d' % tic
    return 's%04d/%s/%s/%s/%s/hlsp_qlp_tess_ffi_s%04d-%s_tess_v01_llc.fits' % (sec, s[:4], s[4:8], s[8:12], s[12:], sec, s)


def get(url, rng=None):
    s = getattr(_loc, 's', None)
    if s is None: s = _loc.s = requests.Session()
    for i in range(5):
        try:
            r = s.get(url, timeout=60, headers={'Range': rng} if rng else {})
            if r.status_code in (200, 206): return r.content
            if r.status_code in (403, 404): return None
        except Exception:
            time.sleep(1 + i)
    return None


def load(tic, sec):
    b = get(B + key(tic, sec))
    if b is None: return None
    h = fits.open(io.BytesIO(b), memmap=False); d = h[1].data; h0 = h[0].header
    return h0, dict(t=np.array(d['TIME'], float), f=np.array(d['SAP_FLUX'], float), q=np.array(d['QUALITY'], int),
                    bkg=np.array(d['SAP_BKG'], float), c1=np.array(d['SAP_X'], float), c2=np.array(d['SAP_Y'], float))


def process(job):
    tic, sec = job
    k = key(tic, sec)
    hb = get(B + k, 'bytes=0-2879')
    if hb is None: return dict(key=k, tic=tic, sector=sec, err='download')
    try:
        h0 = fits.Header.fromstring(hb[:2880].decode('ascii', 'replace'))
    except Exception:
        return dict(key=k, tic=tic, sector=sec, err='header')
    tm, rad, logg = h0.get('TESSMAG'), h0.get('RADIUS'), h0.get('LOGG')
    def bad(x): return x is None or (isinstance(x, float) and (not np.isfinite(x) or x < 0))
    if tm is None or not (TMIN <= tm <= TMAX) or (not bad(rad) and rad > 2.5) or (not bad(logg) and logg < 3.8):
        return dict(key=k, tic=tic, sector=sec, skip=1)
    try:
        L = load(tic, sec)
        if L is None: return dict(key=k, tic=tic, sector=sec, err='download')
        h0, d = L
        meta = dict(key=k, tic=tic, sector=sec, cam=int(h0['CAMERA']), ccd=int(h0['CCD']), tmag=tm,
                    ra=h0.get('RA_OBJ'), dec=h0.get('DEC_OBJ'), rad=None if bad(rad) else rad,
                    teff=h0.get('TEFF'), logg=None if bad(logg) else logg)
        t, f, q = d['t'], d['f'], d['q']
        cad = float(np.nanmedian(np.diff(t)))
        if os.environ.get('NULLRUN') == '1':
            f = 2 * np.nanmedian(f) - f
        out = S.run_one(t, f, q, d['bkg'], d['c1'], d['c2'], cad)
        if out is None: return dict(meta, err='wenig Daten')
        evs = []
        for (snr, t0, D, dep, jj, di) in out['ev']:
            e = dict(snr=round(float(snr), 2), t0=round(float(t0), 4), dur_h=float(D), depth=float(dep))
            e.update(S.event_metrics(t0, D, t, q, out['tb'], out['r'], out['bb'], out['c1b'], out['c2b']))
            evs.append(e)
        meta.update(ev=evs, null=round(float(out['null']), 2), sig_ppm=round(out['sig'] * 1e6, 1),
                    npts=int(len(out['tb'])), cad_min=round(cad * 1440, 2))
        seed = zlib.crc32(k.encode())
        if seed % 100 < 6 and os.environ.get('NULLRUN') != '1':
            rng = np.random.default_rng(seed)
            fi, inj = S.inject(t, f, q, rng)
            oi = S.run_one(t, fi, q, d['bkg'], d['c1'], d['c2'], cad)
            if oi is not None and oi['ev']:
                hit = [e for e in oi['ev'] if abs(e[1] - inj['t0']) < max(0.5 * inj['dur_h'] / 24, 0.1)]
                if hit:
                    e0 = hit[0]
                    em = dict(snr=float(e0[0]), t0=float(e0[1]), dur_h=float(e0[2]), depth=float(e0[3]))
                    em.update(S.event_metrics(e0[1], e0[2], t, q, oi['tb'], oi['r'], oi['bb'], oi['c1b'], oi['c2b']))
                    inj.update(rec_snr=em['snr'], rec_rank=int(oi['ev'].index(e0)), rec_ev=em)
                else:
                    inj.update(rec_snr=0., rec_rank=-1)
            meta['inj'] = inj
        return meta
    except Exception as ex:
        return dict(key=k, tic=tic, sector=sec, err=repr(ex)[:200])


if __name__ == '__main__':
    jf, outp = sys.argv[1], sys.argv[2]
    npr = int(sys.argv[3]) if len(sys.argv) > 3 else 24
    jobs = [tuple(map(int, l.split())) for l in open(jf) if l.strip()]
    done = set()
    if os.path.exists(outp + '.jsonl'):
        for l in open(outp + '.jsonl'):
            try:
                j = json.loads(l); done.add((j['tic'], j['sector']))
            except Exception: pass
    jobs = [j for j in jobs if j not in done]
    print('zu tun', len(jobs), 'bereits', len(done), flush=True)
    t0 = time.time()
    with Pool(npr) as p, open(outp + '.jsonl', 'a') as fo:
        for i, r in enumerate(p.imap(process, jobs, chunksize=8)):
            fo.write(json.dumps(r) + '\n')
            if i % 5000 == 0:
                fo.flush(); print(i, round(time.time() - t0), flush=True)
    print('fertig', time.time() - t0, flush=True)
