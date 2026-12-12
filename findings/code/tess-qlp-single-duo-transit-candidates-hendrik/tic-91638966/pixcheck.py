"""Pixelprüfung mit TESScut: Differenzbild (außerhalb − innerhalb Transit), Zentroid des
Differenzbildes relativ zum Ziel und zu Gaia-Nachbarn, eigene Aperturphotometrie.

pixcheck(ra, dec, sector, tc, dur, neighbours=[(ra,dec,G),...]) -> dict, arrays für Abbildung
"""
import io, os, time, zipfile
import numpy as np
import requests
from astropy.io import fits
from astropy.wcs import WCS

TC = 'https://mast.stsci.edu/tesscut/api/v0.1/astrocut'
CACHE = os.environ.get('STCACHE', './cache')


def cutout(ra, dec, sector, size=15):
    p = os.path.join(CACHE, 'tesscut', f'{ra:.5f}_{dec:.5f}_s{sector}_{size}.fits')
    os.makedirs(os.path.dirname(p), exist_ok=True)
    if not os.path.exists(p):
        for a in range(4):
            try:
                r = requests.get(TC, params=dict(ra=ra, dec=dec, x=size, y=size, sector=sector), timeout=300)
                if r.ok and len(r.content) > 1000:
                    z = zipfile.ZipFile(io.BytesIO(r.content))
                    names = [n for n in z.namelist() if n.endswith('.fits')]
                    if names:
                        open(p, 'wb').write(z.read(names[0]))
                        break
            except Exception:
                pass
            time.sleep(5 + 10 * a)
    if not os.path.exists(p):
        return None
    h = fits.open(p, memmap=False)
    d = h[1].data
    w = WCS(h[2].header)
    t = np.array(d['TIME'], float)
    fl = np.array(d['FLUX'], float)
    q = np.array(d['QUALITY'], int)
    return t, fl, q, w


def pixcheck(ra, dec, sector, tc, dur, neighbours=()):
    c = cutout(ra, dec, sector)
    if c is None:
        return None
    t, fl, q, w = c
    # Momentum-Dumps (Qualitätsbit 32 bzw. 5 = 'Reaction wheel desaturation') und Streulicht-Bit 2048
    tdump = t[(q & 32) > 0]
    dump_dist = float(np.min(np.abs(tdump - tc))) if len(tdump) else np.inf
    win = np.abs(t - tc) < dur
    stray_frac = float(np.mean((q[win] & 2048) > 0)) if win.any() else np.nan
    good = (q == 0) & np.isfinite(t) & np.all(np.isfinite(fl.reshape(len(t), -1)), axis=1)
    t, fl = t[good], fl[good]
    ny, nx = fl.shape[1:]
    # Hintergrund: Median der 30 % dunkelsten Pixel je Bild
    flat = fl.reshape(len(t), -1)
    bk = np.array([np.median(np.sort(f)[:int(0.3 * len(f))]) for f in flat])
    fl = fl - bk[:, None, None]
    x0, y0 = w.world_to_pixel_values(ra, dec)
    inn = np.abs(t - tc) < 0.4 * dur
    oo = (np.abs(t - tc) > 0.75 * dur) & (np.abs(t - tc) < 0.75 * dur + max(0.5, dur))
    bk_in = float(np.mean(bk[inn])) if inn.any() else np.nan
    bk_oot = float(np.median(bk[oo])) if oo.any() else np.nan
    bk_sd = float(np.std(bk[oo])) if oo.sum() > 3 else np.nan
    oot = (np.abs(t - tc) > 0.75 * dur) & (np.abs(t - tc) < 0.75 * dur + max(0.5, dur))
    if inn.sum() < 2 or oot.sum() < 4:
        return None
    mean_oot = np.median(fl[oot], axis=0)
    diff = mean_oot - np.mean(fl[inn], axis=0)
    # Rauschen des Differenzbildes aus Streuung außerhalb
    sig = np.std(fl[oot], axis=0) * np.sqrt(1 / inn.sum() + 1 / oot.sum())
    snrimg = diff / np.where(sig > 0, sig, np.inf)
    # eigene Photometrie: Apertur = 3x3 um Zielpixel (bzw. hellste Pixel nahe Ziel)
    yy, xx = np.mgrid[0:ny, 0:nx]
    rr = np.hypot(xx - x0, yy - y0)
    ap = rr < 1.6
    lc = fl[:, ap].sum(axis=1)
    lcn = lc / np.median(lc[oot]) if np.median(lc[oot]) > 0 else lc
    # Zentroid des Differenzbildes (nur positiver Teil, 5x5 um Maximum nahe Ziel)
    m = (rr < 4)
    dpos = np.where(m & (diff > 0), diff, 0)
    if dpos.sum() > 0:
        cx = float((dpos * xx).sum() / dpos.sum()); cy = float((dpos * yy).sum() / dpos.sum())
    else:
        cx = cy = np.nan
    # Zentroid des mittleren Bildes (Referenz, gleiche Gewichtung)
    mo = np.where(m & (mean_oot > 0), mean_oot, 0)
    ox = float((mo * xx).sum() / mo.sum()); oy = float((mo * yy).sum() / mo.sum())
    nb = []
    for (r_, d_, G) in neighbours:
        px, py = w.world_to_pixel_values(r_, d_)
        nb.append((float(px), float(py), G))
    # Pixel mit maximalem Differenz-SNR
    iy, ix = np.unravel_index(np.nanargmax(np.where(rr < 4, snrimg, -np.inf)), snrimg.shape)
    res = dict(sector=int(sector), x0=float(x0), y0=float(y0), diff_cx=cx, diff_cy=cy, img_cx=ox, img_cy=oy,
               offset_px=float(np.hypot(cx - ox, cy - oy)), offset_target_px=float(np.hypot(cx - x0, cy - y0)), max_pix=(int(ix), int(iy)),
               max_pix_dist=float(np.hypot(ix - x0, iy - y0)), max_pix_snr=float(snrimg[iy, ix]),
               ap_depth=float(1 - np.mean(lcn[np.abs(t - tc) < 0.4 * dur])),
               n_in=int(inn.sum()), dump_dist_d=dump_dist, stray_frac=stray_frac,
               bkg_in=bk_in, bkg_oot=bk_oot, bkg_z=float((bk_in - bk_oot) / bk_sd) if bk_sd and bk_sd > 0 else np.nan)
    arr = dict(mean=mean_oot, diff=diff, snr=snrimg, t=t, lc=lcn, nb=nb)
    return res, arr


def plot_pix(res, arr, ax3, title=''):
    import matplotlib.pyplot as plt
    a, b, c = ax3
    a.imshow(np.log10(np.clip(arr['mean'], 1, None)), origin='lower', cmap='gray')
    a.set_title('Mittelbild S%d (log)' % res['sector'], fontsize=8)
    v = np.nanpercentile(np.abs(arr['snr']), 99)
    b.imshow(arr['snr'], origin='lower', cmap='RdBu_r', vmin=-v, vmax=v)
    b.set_title('Differenz außerhalb−innerhalb (SNR)', fontsize=8)
    for axx in (a, b):
        axx.plot(res['x0'], res['y0'], 'x', color='lime', ms=9, mew=2)
        for (px, py, G) in arr['nb']:
            if 0 <= px < arr['mean'].shape[1] and 0 <= py < arr['mean'].shape[0]:
                axx.plot(px, py, 'o', mfc='none', color='orange', ms=max(2, 14 - G * 0.7))
        axx.set_xticks([]); axx.set_yticks([])
    b.plot(res['diff_cx'], res['diff_cy'], '+', color='k', ms=12, mew=2)
    t, lc = arr['t'], arr['lc']
    c.plot(t, lc, '.', ms=2, color='#ff7f0e')
    c.set_title('eigene Apertur-Photometrie (TESScut)', fontsize=8)
    c.set_xlabel('BTJD')
