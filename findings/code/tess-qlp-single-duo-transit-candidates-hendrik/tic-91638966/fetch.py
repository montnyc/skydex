"""Alle verfügbaren FFI-Lichtkurven (QLP, TGLC, GSFC-eleanor-lite, TESS-SPOC) und
SPOC-2-min-Lichtkurven eines TIC-Sterns über MAST holen und einheitlich einlesen."""
import os, io, re, time
import numpy as np
import requests
from astropy.io import fits

CACHE = os.environ.get('STCACHE', './cache')
PROV = ['QLP', 'TGLC', 'GSFC-ELEANOR-LITE', 'TESS-SPOC', 'SPOC']
DL = 'https://mast.stsci.edu/api/v0.1/Download/file?uri='


def products(tic):
    from astroquery.mast import Observations
    for a in range(4):
        try:
            obs = Observations.query_criteria(target_name=str(tic), provenance_name=PROV)
            if len(obs) == 0:
                return []
            pr = Observations.get_product_list(obs)
            break
        except Exception as e:
            time.sleep(5 + 10 * a)
    else:
        return []
    out = []
    for r in pr:
        fn = str(r['productFilename'])
        if not fn.endswith('.fits'):
            continue
        ok = (fn.endswith('_llc.fits') or fn.endswith('_lc.fits') or fn.endswith('_tp.fits')
              or fn.endswith('_tess_v1.0_lc.fits'))
        if not ok or 'dvt' in fn or '_fast-' in fn:
            continue
        out.append((fn, str(r['dataURI'])))
    return sorted(set(out))


def get(fn, uri, tic):
    d = os.path.join(CACHE, str(tic))
    os.makedirs(d, exist_ok=True)
    p = os.path.join(d, fn)
    if not os.path.exists(p):
        for a in range(4):
            try:
                r = requests.get(DL + uri, timeout=120)
                if r.ok:
                    open(p + '.tmp', 'wb').write(r.content)
                    os.replace(p + '.tmp', p)
                    break
            except Exception:
                pass
            time.sleep(3 + 5 * a)
    return p if os.path.exists(p) else None


def read_any(p):
    """-> dict(pipe, sector, t, f, q) ; f normiert (Median 1) je Datei."""
    fn = os.path.basename(p)
    with fits.open(p, memmap=False) as h:
        hd = h[0].header
        d = h[1].data
        sec = hd.get('SECTOR')
        if sec is None:
            m = re.search(r'-s(\d{4})', fn)
            sec = int(m.group(1)) if m else -1
        if fn.startswith('hlsp_qlp'):
            t, f, q = d['TIME'], d['SAP_FLUX'], d['QUALITY'] != 0
            pipe = 'QLP'
        elif fn.startswith('hlsp_tglc'):
            t = d['time']
            f = d['cal_aper_flux']
            q = (d['TESS_flags'] != 0) | (d['TGLC_flags'] != 0)
            pipe = 'TGLC'
            t = t  # TGLC: BTJD
        elif fn.startswith('hlsp_gsfc-eleanor-lite'):
            t, f, q = d['TIME'], d['CORR_FLUX'], d['QUALITY'] != 0
            pipe = 'eleanor-lite'
        elif fn.startswith('hlsp_tess-spoc'):
            t, f, q = d['TIME'], d['PDCSAP_FLUX'], d['QUALITY'] != 0
            pipe = 'TESS-SPOC'
        elif fn.startswith('tess') and fn.endswith('_lc.fits'):
            t, f, q = d['TIME'], d['PDCSAP_FLUX'], d['QUALITY'] != 0
            pipe = 'SPOC-2min'
        else:
            return None
    t = np.array(t, float); f = np.array(f, float); q = np.array(q, bool)
    m = np.isfinite(t) & np.isfinite(f) & ~q & (f > 0) if np.nanmedian(f) > 0 else np.isfinite(t) & np.isfinite(f) & ~q
    t, f = t[m], f[m]
    if len(t) < 50:
        return None
    f = f / np.nanmedian(f)
    return dict(pipe=pipe, sector=int(sec), t=t, f=f, file=fn)


def _sector_of(fn):
    m = re.search(r'-s(\d{4})', fn) or re.search(r'_s(\d{4})', fn)
    if m:
        return int(m.group(1))
    m = re.search(r'tess\d{13}-s(\d{4})', fn)
    return int(m.group(1)) if m else -1


def all_lcs(tic, tp=False, sectors_other=None):
    """sectors_other: wenn gesetzt, werden Nicht-QLP-Dateien nur für diese Sektoren geladen."""
    out = []
    for fn, uri in products(tic):
        if fn.endswith('_tp.fits') != tp:
            continue
        if sectors_other is not None and not fn.startswith('hlsp_qlp') and _sector_of(fn) not in sectors_other:
            continue
        p = get(fn, uri, tic)
        if p is None:
            continue
        if tp:
            out.append(p)
            continue
        try:
            x = read_any(p)
        except Exception:
            x = None
        if x is not None:
            out.append(x)
    return out
