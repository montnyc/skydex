"""Pruefung einzelner Ereignisse: zweite/dritte Pipeline, eigene Pixelphotometrie, Gaia.

Funktionen:
  spoc(key)                         -> SPOC-FFI-Lichtkurve (t, f, q, bkg, c1, c2)
  qlp(tic, sector)                  -> QLP (t, f) [KSPSAP_FLUX, QUALITY==0]
  tglc(gaia, sector, cam, ccd)      -> TGLC (t, f) [cal_aper_flux, TGLC_flags==0]
  tesscut(ra, dec, sector)          -> eigene Photometrie + Differenzbild
  gaia_cone(ra, dec, r)             -> Gaia-DR3-Nachbarn, RUWE, NSS, Variabilitaet
  plot_event(...)                   -> PNG: ganze Lichtkurve + Ausschnitt aller Pipelines + Pixelbild
"""
import io, os, zipfile, glob, json, numpy as np, requests
from astropy.io import fits
from astropy.wcs import WCS
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

S3 = 'https://stpubdata.s3.amazonaws.com/'
SES = requests.Session()


def _get(url, **kw):
    for i in range(4):
        try:
            r = SES.get(url, timeout=120, **kw)
            if r.status_code == 200: return r.content
            if r.status_code in (403, 404): return None
        except Exception:
            pass
    return None


def spoc(key):
    b = _get(S3 + 'mast/hlsp/tess-spoc/' + key)
    h = fits.open(io.BytesIO(b)); d = h[1].data
    out = {k: np.array(d[k], float) for k in ['TIME', 'PDCSAP_FLUX', 'SAP_FLUX', 'SAP_BKG', 'MOM_CENTR1', 'MOM_CENTR2']}
    out['QUALITY'] = np.array(d['QUALITY'], int); out['hdr'] = dict(h[0].header)
    out['ap'] = np.array(h[2].data)
    return out


def qlp_full(key):
    """QLP-Datei als Hauptlichtkurve im selben Format wie spoc() (SAP_FLUX statt PDCSAP, SAP_X/Y als Zentroid)"""
    b = _get(S3 + 'mast/hlsp/qlp/' + key)
    h = fits.open(io.BytesIO(b)); d = h[1].data
    out = dict(TIME=np.array(d['TIME'], float), PDCSAP_FLUX=np.array(d['SAP_FLUX'], float),
               SAP_FLUX=np.array(d['SAP_FLUX'], float), SAP_BKG=np.array(d['SAP_BKG'], float),
               MOM_CENTR1=np.array(d['SAP_X'], float), MOM_CENTR2=np.array(d['SAP_Y'], float),
               DET_FLUX=np.array(d['DET_FLUX'], float), QUALITY=np.array(d['QUALITY'], int))
    out['hdr'] = dict(h[0].header); out['name'] = 'QLP SAP'
    return out


def qlp(tic, sector):
    s = '%016d' % tic
    k = 'mast/hlsp/qlp/s%04d/%s/%s/%s/%s/hlsp_qlp_tess_ffi_s%04d-%s_tess_v01_llc.fits' % (
        sector, s[:4], s[4:8], s[8:12], s[12:], sector, s)
    b = _get(S3 + k)
    if b is None: return None
    d = fits.open(io.BytesIO(b))[1].data
    col = 'KSPSAP_FLUX' if 'KSPSAP_FLUX' in d.columns.names else 'SAP_FLUX'
    t = np.array(d['TIME'], float); f = np.array(d[col], float); q = np.array(d['QUALITY'], int)
    m = np.isfinite(t) & np.isfinite(f) & (q == 0)
    return t[m], f[m] / np.nanmedian(f[m])


def tglc(gaia, sector, cam, ccd):
    g = '%021d' % int(gaia)
    k = 'mast/hlsp/tglc/s%04d/cam%d-ccd%d/%s/%s/%s/%s/hlsp_tglc_tess_ffi_gaiaid-%d-s%04d-cam%d-ccd%d_tess_v1_llc.fits' % (
        sector, cam, ccd, g[:4], g[4:8], g[8:12], g[12:16], int(gaia), sector, cam, ccd)
    b = _get(S3 + k)
    if b is None: return None
    d = fits.open(io.BytesIO(b))[1].data
    t = np.array(d['time'], float)
    out = {}
    for col in ['cal_aper_flux', 'cal_psf_flux']:
        f = np.array(d[col], float)
        m = np.isfinite(t) & np.isfinite(f) & (np.array(d['TGLC_flags']) == 0)
        out[col] = (t[m], f[m] / np.nanmedian(f[m]))
    return out


def tesscut(ra, dec, sector, size=13, cache='tc'):
    os.makedirs(cache, exist_ok=True)
    fn = glob.glob(f'{cache}/tess-s{sector:04d}-*_{ra:.6f}_{dec:.6f}_*.fits')
    if not fn:
        u = f'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={ra}&dec={dec}&y={size}&x={size}&sector={sector}'
        r = requests.get(u, timeout=600, allow_redirects=True)
        zipfile.ZipFile(io.BytesIO(r.content)).extractall(cache)
        fn = glob.glob(f'{cache}/tess-s{sector:04d}-*_{ra:.6f}_{dec:.6f}_*.fits')
    h = fits.open(fn[0])
    d = h[1].data
    w = WCS(h[2].header)
    return dict(t=np.array(d['TIME'], float), flux=np.array(d['FLUX'], float), q=np.array(d['QUALITY'], int), wcs=w)


def pixel_test(tc, ra, dec, t0, dur_h, nb=None):
    """Differenzbild (ausserhalb minus innerhalb), eigene Aperturphotometrie, Zentroid des Differenzbilds."""
    t, F, q = tc['t'], tc['flux'], tc['q']
    ok = np.isfinite(t) & (q == 0) & np.all(np.isfinite(F.reshape(len(t), -1)), axis=1)
    t, F = t[ok], F[ok]
    D = dur_h / 24
    inn = np.abs(t - t0) < 0.4 * D
    out = (np.abs(t - t0) > 0.7 * D) & (np.abs(t - t0) < 0.7 * D + max(0.5, D))
    x0, y0 = tc['wcs'].world_to_pixel_values(ra, dec)
    ny, nx = F.shape[1:]
    yy, xx = np.mgrid[:ny, :nx]
    res = dict(x0=float(x0), y0=float(y0), n_in=int(inn.sum()))
    if inn.sum() < 1 or out.sum() < 4:
        return res
    # lokaler Trend je Pixel: lineare Anpassung an das Aussenfenster
    win = np.abs(t - t0) < 0.7 * D + max(0.5, D)
    Fo = F[out]; to = t[out]
    A = np.vstack([np.ones_like(to), to - t0]).T
    coef, *_ = np.linalg.lstsq(A, Fo.reshape(len(to), -1), rcond=None)
    model_in = coef[0].reshape(ny, nx)  # Wert bei t0
    diff = model_in - np.median(F[inn], axis=0)  # positiv = Fluss fehlt im Transit
    oot = model_in
    res['diff'] = diff; res['oot'] = oot
    # Aperturen: 3x3 um Ziel; eigene Lichtkurve (ganzer Sektor)
    ap = (np.abs(xx - x0) <= 1.0) & (np.abs(yy - y0) <= 1.0)
    bgm = (np.abs(xx - x0) >= 4) | (np.abs(yy - y0) >= 4)
    lc = F[:, ap].sum(1) - np.median(F[:, bgm], axis=1) * ap.sum()
    res['own_t'] = t; res['own_f'] = lc / np.nanmedian(lc)
    # Zentroid des Differenzbilds (nur positive Pixel in 5x5 um Maximum)
    dpos = np.clip(diff, 0, None)
    if dpos.sum() > 0:
        iy, ix = np.unravel_index(np.argmax(dpos), dpos.shape)
        m = (np.abs(xx - ix) <= 2) & (np.abs(yy - iy) <= 2)
        cx = (dpos * xx * m).sum() / (dpos * m).sum(); cy = (dpos * yy * m).sum() / (dpos * m).sum()
        res['diff_cx'] = float(cx); res['diff_cy'] = float(cy)
        res['diff_off_px'] = float(np.hypot(cx - x0, cy - y0))
        res['diff_peak_pix_off'] = float(np.hypot(ix - x0, iy - y0))
    # Tiefe in Zielapertur aus Differenzbild
    res['ap_depth'] = float(diff[ap].sum() / oot[ap].sum()) if oot[ap].sum() > 0 else None
    return res


def gaia_cone(ra, dec, r_arcsec=63.):
    q = f"""SELECT g.source_id, g.ra, g.dec, g.phot_g_mean_mag AS g, g.bp_rp, g.ruwe, g.non_single_star,
    g.parallax, g.phot_variable_flag, DISTANCE(POINT(g.ra,g.dec),POINT({ra},{dec}))*3600 AS sep
    FROM gaiadr3.gaia_source AS g WHERE 1=CONTAINS(POINT(g.ra,g.dec),CIRCLE({ra},{dec},{r_arcsec/3600}))
    ORDER BY g.phot_g_mean_mag"""
    r = SES.get('https://gea.esac.esa.int/tap-server/tap/sync', params=dict(
        REQUEST='doQuery', LANG='ADQL', FORMAT='json', QUERY=q), timeout=120)
    j = r.json()
    cols = [c['name'] for c in j['metadata']]
    return [dict(zip(cols, row)) for row in j['data']]


def gaia_extra(source_id):
    out = {}
    for tab, col in [('gaiadr3.nss_two_body_orbit', 'nss_solution_type'), ('gaiadr3.vari_classifier_result', 'best_class_name'),
                     ('gaiadr3.vari_eclipsing_binary', 'global_ranking')]:
        q = f"SELECT {col} FROM {tab} WHERE source_id={source_id}"
        try:
            r = SES.get('https://gea.esac.esa.int/tap-server/tap/sync', params=dict(
                REQUEST='doQuery', LANG='ADQL', FORMAT='json', QUERY=q), timeout=120).json()
            out[tab.split('.')[1]] = [x[0] for x in r['data']]
        except Exception as e:
            out[tab.split('.')[1]] = 'Abfrage fehlgeschlagen'
    return out


def binlc(t, f, w):
    if len(t) == 0: return t, f
    idx = np.floor((t - t.min()) / w).astype(int)
    u, inv, c = np.unique(idx, return_inverse=True, return_counts=True)
    return np.bincount(inv, t) / c, np.bincount(inv, f) / c


def detr(t, f, t0, D, win=1.0):
    """einfacher lokaler Trend fuer Darstellung: Polynom 2. Grades ausserhalb des Transits im Fenster +-win"""
    m = np.abs(t - t0) < win + D
    o = m & (np.abs(t - t0) > 0.6 * D)
    if o.sum() < 5: return t[m], f[m] / np.nanmedian(f[m])
    p = np.polyfit(t[o] - t0, f[o], 2)
    return t[m], f[m] / np.polyval(p, t[m] - t0)


def plot_event(title, spo, t0, dur_h, depth, others, pix, fn, zoom=1.2):
    """others: dict name -> (t, f) Rohlichtkurven anderer Pipelines"""
    D = dur_h / 24
    fig = plt.figure(figsize=(13, 9))
    gs = fig.add_gridspec(3, 3, height_ratios=[1, 1.4, 1])
    ax = fig.add_subplot(gs[0, :])
    t = spo['TIME']; f = spo['PDCSAP_FLUX']; q = spo['QUALITY']
    m = np.isfinite(t) & np.isfinite(f) & (q == 0)
    ax.plot(t[m], f[m] / np.nanmedian(f[m]), ',', color='0.6')
    tb, fb = binlc(t[m], f[m] / np.nanmedian(f[m]), 1 / 24.)
    ax.plot(tb, fb, '.', ms=2, color='k')
    ax.axvline(t0, color='r', alpha=0.4)
    dmp = t[(q & 32) > 0]
    for x in dmp: ax.axvline(x, color='orange', lw=0.5, alpha=0.6)
    ax.set_title(title, fontsize=10); ax.set_xlabel('BTJD'); ax.set_ylabel(spo.get('name', 'SPOC PDCSAP') + ' (norm.)')
    # Ausschnitt mit allen Pipelines, versetzt
    ax2 = fig.add_subplot(gs[1, :2])
    off = 0
    step = max(3 * depth, 0.004)
    series = [(spo.get('name', 'SPOC PDCSAP'), t[m], f[m])] + [(k, v[0], v[1]) for k, v in others.items() if v is not None]
    for i, (name, tt, ff) in enumerate(series):
        tt2, ff2 = detr(tt, ff, t0, D, zoom)
        cad = np.nanmedian(np.diff(tt2)) if len(tt2) > 2 else 0.02
        ax2.plot(tt2 - t0, ff2 - off, '.', ms=2, color='0.65')
        if cad < 0.019:
            b1, b2 = binlc(tt2, ff2, 0.0208)
            ax2.plot(b1 - t0, b2 - off, 'o', ms=3)
        ax2.text(-zoom - D, 1 - off + step * 0.25, name, fontsize=8)
        off += step
    ax2.axvspan(-D / 2, D / 2, color='r', alpha=0.08)
    ax2.set_xlim(-zoom - D, zoom + D); ax2.set_xlabel('Zeit seit Transitmitte [d]'); ax2.set_ylabel('rel. Fluss (versetzt)')
    # Hintergrund und Zentroid
    ax3 = fig.add_subplot(gs[2, :2])
    w = m & (np.abs(t - t0) < zoom + D)
    for k, c in [('SAP_BKG', 'C0'), ('MOM_CENTR1', 'C1'), ('MOM_CENTR2', 'C2')]:
        v = spo[k][w]
        if np.isfinite(v).sum() > 3:
            ax3.plot(t[w] - t0, (v - np.nanmedian(v)) / (np.nanstd(v) + 1e-9), '.', ms=2, color=c, label=k)
    ax3.axvspan(-D / 2, D / 2, color='r', alpha=0.08); ax3.legend(fontsize=7); ax3.set_ylabel('normiert')
    ax3.set_xlabel('Zeit seit Transitmitte [d]')
    # Pixel
    if pix is not None and 'diff' in pix:
        a4 = fig.add_subplot(gs[1, 2]); a4.imshow(pix['oot'], origin='lower', cmap='gray'); a4.set_title('Pixel ausserhalb', fontsize=8)
        a4.plot(pix['x0'], pix['y0'], 'r+', ms=12)
        for n in pix.get('nb', []): a4.plot(n[0], n[1], 'c.', ms=4)
        a5 = fig.add_subplot(gs[2, 2]); a5.imshow(pix['diff'], origin='lower', cmap='viridis')
        a5.plot(pix['x0'], pix['y0'], 'r+', ms=12)
        if 'diff_cx' in pix: a5.plot(pix['diff_cx'], pix['diff_cy'], 'wx', ms=10)
        a5.set_title('Differenz (aus - in); + Ziel, x Schwerpunkt', fontsize=8)
    fig.tight_layout(); fig.savefig(fn, dpi=90); plt.close(fig)
