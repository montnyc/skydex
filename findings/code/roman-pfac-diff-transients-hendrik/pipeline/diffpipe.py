"""Difference-image transient search for Roman WFI program 1042 (NEP field).

One "slot" = same pointing + filter + detector observed at several epochs.
For every slot:
  * download data+dq (first ~76 MB of the cal file, kept in RAM only)
  * align all epochs onto the pixel grid of the first epoch (WCS + star-based shift
    refinement, bicubic), match flux scale on bright stars, subtract local background
  * per epoch: D = I - median(refs), refs = epochs of the slot with |dt| > 3 d
    control: 11-06 02h minus 11-06 16h (14 h apart, no SN-like change expected)
  * matched-filter S/N image, peaks |S/N|>=5, shape/DQ measurements, north-up stamps
  * the same is repeated after injecting artificial point sources (empirical PSF of the
    image) into the raw frames BEFORE alignment ("inj" run) -> completeness
usage: diffpipe.py visits.json outdir slot_index[,slot_index...] | all  [NWORK]
"""
import sys, os, io, json, subprocess, time, warnings, traceback
import numpy as np
from scipy import ndimage as ndi
warnings.filterwarnings('ignore')

BAD = (1 | 2 | 8 | 16 | 32 | 64 | 128 | 512 | 1024 | 2048 | 4096 | 8192 | 32768 | 65536 |
       131072 | 262144 | 524288 | 1048576 | 2097152 | 4194304 | 8388608 | 16777216 |
       33554432 | 268435456 | 1073741824 | 2147483648)
URL = 'https://stpubdata.s3.amazonaws.com/'
FWHM = {'f062': 1.9, 'f146': 2.2, 'f184': 2.4}   # px, approximate (0.11"/px)
DT_MIN = 3.0
EDGE = 24
FP8 = np.ones((3, 3), bool); FP8[1, 1] = False
STAMP = 80      # north-up stamp size (0.11"/px)


def fetch(key, nbytes=76_000_000):
    import asdf
    for nb in (nbytes, 112_000_000, None):
        for att in range(4):
            cmd = ['curl', '-sf', '--retry', '3']
            if nb: cmd += ['-r', f'0-{nb}']
            p = subprocess.run(cmd + [URL + key], capture_output=True)
            if p.returncode == 0 and len(p.stdout) > 1e6: break
            time.sleep(2 + att * 3)
        else:
            raise RuntimeError('download failed ' + key)
        try:
            af = asdf.open(io.BytesIO(p.stdout), lazy_load=True, memmap=False)
            r = af['roman']
            d = np.array(r['data'], dtype=np.float32)
            q = np.array(r['dq'], dtype=np.uint32)
            m = r['meta']
            out = dict(data=d, dq=q, wcs=m['wcs'], start=str(m['exposure']['start_time']),
                       conv=float(m['photometry']['conversion_megajanskys']),
                       pixar=float(m['photometry']['pixel_area']),
                       texp=float(m['exposure']['exposure_time']))
            af.close(); del p
            return out
        except Exception:
            continue
    raise RuntimeError('could not parse ' + key)


def background(img, mask, box=64):
    """block median (sigma-clipped) background, smooth upsampled."""
    n = img.shape[0] // box
    a = np.where(mask, np.nan, img)[:n * box, :n * box].reshape(n, box, n, box).transpose(0, 2, 1, 3).reshape(n, n, -1)
    med = np.nanmedian(a, -1)
    mad = np.nanmedian(np.abs(a - med[..., None]), -1) * 1.4826
    a = np.where(np.abs(a - med[..., None]) < 2.5 * mad[..., None], a, np.nan)
    med = np.nanmedian(a, -1)
    med = np.where(np.isfinite(med), med, np.nanmedian(med))
    med = ndi.median_filter(med, 3)
    bg = ndi.zoom(med, img.shape[0] / n, order=1)
    return bg[:img.shape[0], :img.shape[1]]


def find_stars(img, bad, sig, nmax=400, lo=80, hi=None):
    s = ndi.gaussian_filter(img, 1.0)
    mx = ndi.maximum_filter(s, 9)
    pk = (s == mx) & (s > lo * sig) & ~ndi.binary_dilation(bad, iterations=4)
    if hi is not None: pk &= img < hi
    y, x = np.nonzero(pk)
    keep = (x > 30) & (y > 30) & (x < img.shape[1] - 30) & (y < img.shape[0] - 30)
    y, x = y[keep], x[keep]
    o = np.argsort(-s[y, x])[:nmax]
    return x[o], y[o]


def centroid(img, x, y, r=3):
    xs, ys = [], []
    for xi, yi in zip(x, y):
        s = img[yi - r:yi + r + 1, xi - r:xi + r + 1]
        s = s - np.median(img[yi - 8:yi + 9, xi - 8:xi + 9])
        s = np.clip(s, 0, None); t = s.sum()
        if t <= 0: xs.append(np.nan); ys.append(np.nan); continue
        g = np.arange(-r, r + 1)
        xs.append(xi + (s.sum(0) @ g) / t); ys.append(yi + (s.sum(1) @ g) / t)
    return np.array(xs), np.array(ys)


def aper(img, x, y, r=3.0, r1=6, r2=10):
    out = []
    for xi, yi in zip(x, y):
        if not (np.isfinite(xi) and np.isfinite(yi)): out.append(np.nan); continue
        X0, Y0 = int(round(xi)) - r2 - 1, int(round(yi)) - r2 - 1
        s = img[Y0:Y0 + 2 * r2 + 3, X0:X0 + 2 * r2 + 3]
        if s.shape != (2 * r2 + 3, 2 * r2 + 3): out.append(np.nan); continue
        Y, X = np.mgrid[Y0:Y0 + 2 * r2 + 3, X0:X0 + 2 * r2 + 3]
        R = np.hypot(X - xi, Y - yi)
        bg = np.nanmedian(s[(R > r1) & (R <= r2)])
        out.append(np.nansum((s - bg)[R <= r]))
    return np.array(out)


def empirical_psf(img, bad, sig, size=25):
    """median stack of bright isolated unsaturated stars (peak 40-1500 sigma), centred with sub-pixel shifts."""
    x, y = find_stars(img, bad, sig, nmax=3000, lo=40)
    if len(x) < 5: return None
    pk = img[y, x]
    from scipy.spatial import cKDTree
    t = cKDTree(np.c_[x, y]); iso = np.array([len(t.query_ball_point((a, b), 15)) == 1 for a, b in zip(x, y)])
    sel = iso & (pk < 1500 * sig)
    x, y = x[sel][:120], y[sel][:120]
    cx, cy = centroid(img, x, y)
    h = size // 2; st = []
    for xi, yi, cxi, cyi in zip(x, y, cx, cy):
        if not np.isfinite(cxi): continue
        s = img[yi - h - 2:yi + h + 3, xi - h - 2:xi + h + 3].astype(np.float64)
        bb = bad[yi - h - 2:yi + h + 3, xi - h - 2:xi + h + 3]
        if s.shape != (size + 4, size + 4) or bb[h - 1:h + 6, h - 1:h + 6].any() or bb.mean() > 0.02: continue
        s = np.where(bb, 0, s)
        s = s - np.median(np.r_[s[0], s[-1], s[:, 0], s[:, -1]])
        s = ndi.shift(s, (yi - cyi, xi - cxi), order=3, mode='nearest')[2:-2, 2:-2]
        tot = s.sum()
        if tot <= 0: continue
        st.append(s / tot)
    if len(st) < 5: return None
    p = np.median(st, 0); p = np.clip(p, 0, None); p /= p.sum()
    return p


def inject(img, psf, xs, ys, fluxes, alpha, rng):
    h = psf.shape[0] // 2
    for x, y, f in zip(xs, ys, fluxes):
        ix, iy = int(round(x)), int(round(y))
        if ix < h + 2 or iy < h + 2 or ix >= img.shape[1] - h - 2 or iy >= img.shape[0] - h - 2: continue
        p = ndi.shift(np.pad(psf, 2), (y - iy, x - ix), order=3)[2:-2, 2:-2]
        p = np.clip(p, 0, None); p /= p.sum()
        add = f * p
        add = add + rng.normal(0, 1, add.shape) * np.sqrt(np.clip(add, 0, None) * alpha)
        img[iy - h:iy + h + 1, ix - h:ix + h + 1] += add.astype(np.float32)


def mapping(ref_wcs, w):
    n = 4088
    g = np.linspace(0, n - 1, 33)
    gy, gx = np.meshgrid(g, g, indexing='ij')
    ra, dec = ref_wcs(gx, gy)
    ox, oy = w.invert(ra, dec)
    A = np.c_[np.ones(gx.size), gx.ravel(), gy.ravel(), gx.ravel() ** 2, gx.ravel() * gy.ravel(), gy.ravel() ** 2]
    ok = np.isfinite(ox.ravel()) & np.isfinite(oy.ravel())
    cx = np.linalg.lstsq(A[ok], ox.ravel()[ok], rcond=None)[0]
    cy = np.linalg.lstsq(A[ok], oy.ravel()[ok], rcond=None)[0]
    f = lambda X, Y, c: c[0] + c[1] * X + c[2] * Y + c[3] * X * X + c[4] * X * Y + c[5] * Y * Y
    return lambda X, Y: (f(X, Y, cx), f(X, Y, cy))


def warp_to(ref_wcs, w, img, bad, dxy=(0., 0.)):
    """map img (in its own frame, wcs w) onto pixel grid of ref_wcs. 2nd-order polynomial mapping."""
    n = img.shape[0]
    g = np.linspace(0, n - 1, 33)
    gy, gx = np.meshgrid(g, g, indexing='ij')
    ra, dec = ref_wcs(gx, gy)
    ox, oy = w.invert(ra, dec)
    A = np.c_[np.ones(gx.size), gx.ravel(), gy.ravel(), gx.ravel() ** 2, gx.ravel() * gy.ravel(), gy.ravel() ** 2] / 1.0
    ok = np.isfinite(ox.ravel()) & np.isfinite(oy.ravel())
    cx = np.linalg.lstsq(A[ok], ox.ravel()[ok], rcond=None)[0]
    cy = np.linalg.lstsq(A[ok], oy.ravel()[ok], rcond=None)[0]
    Y, X = np.mgrid[0:n, 0:n].astype(np.float32)
    MX = (cx[0] + cx[1] * X + cx[2] * Y + cx[3] * X * X + cx[4] * X * Y + cx[5] * Y * Y + dxy[0]).astype(np.float32)
    MY = (cy[0] + cy[1] * X + cy[2] * Y + cy[3] * X * X + cy[4] * X * Y + cy[5] * Y * Y + dxy[1]).astype(np.float32)
    del X, Y
    f = np.where(bad, 0, img).astype(np.float32)
    out = ndi.map_coordinates(f, [MY, MX], order=3, mode='constant', cval=np.nan, prefilter=True).astype(np.float32)
    ob = ndi.map_coordinates(bad.astype(np.uint8), [MY, MX], order=0, mode='constant', cval=1).astype(bool)
    ob = ndi.binary_dilation(ob, iterations=1)
    return out, ob, (MX, MY)


def robust_sig(a):
    a = a[np.isfinite(a)]
    if a.size == 0: return np.nan
    m = np.median(a); return 1.4826 * np.median(np.abs(a - m))


def ab_zp(conv, pixar):
    return -2.5 * np.log10(conv * 1e6 * pixar / 3631.0)


def northup_stamp(arrs, ref_wcs, ra, dec, xi, yi, size=STAMP):
    """sample arrays (on ref grid) onto a north-up, east-left grid of 0.11"/px around ra,dec
    (local affine from the WCS, crop of +-70 px)."""
    e = 1.0 / 3600
    x0, y0 = ref_wcs.invert(ra, dec)
    xn, yn = ref_wcs.invert(ra, dec + e)                      # 1" north
    xe, ye = ref_wcs.invert(ra + e / np.cos(np.radians(dec)), dec)  # 1" east
    s = 0.11
    k = (np.arange(size) - size / 2 + 0.5) * s
    yy, xx = np.meshgrid(k[::-1], -k, indexing='ij')   # row0 = north, col0 = east
    px = x0 + yy * (xn - x0) + xx * (xe - x0)
    py = y0 + yy * (yn - y0) + xx * (ye - y0)
    h = 72; X0, Y0 = int(xi) - h, int(yi) - h
    out = []
    for a in arrs:
        c = np.full((2 * h + 1, 2 * h + 1), np.nan, np.float32)
        ys, xs = max(0, Y0), max(0, X0); ye_, xe_ = min(a.shape[0], Y0 + 2 * h + 1), min(a.shape[1], X0 + 2 * h + 1)
        c[ys - Y0:ye_ - Y0, xs - X0:xe_ - X0] = a[ys:ye_, xs:xe_]
        out.append(ndi.map_coordinates(np.nan_to_num(c), [py - Y0, px - X0], order=1, cval=np.nan).astype(np.float32))
    return out


def process_slot(slot, outdir, fakes):
    t0 = time.time()
    files = slot['files']           # list of dicts: key, ep, start, filt
    filt = slot['filt']
    ims = []
    for f in files:
        o = fetch(f['key']); o.update(f); ims.append(o)
    ims.sort(key=lambda o: o['start'])
    ref = ims[0]; rw = ref['wcs']
    import zlib; rng = np.random.default_rng(zlib.crc32(slot['name'].encode()))
    # per-image prep (own frame): bad mask, background, noise, PSF, injection copy
    for o in ims:
        o['bad'] = (o['dq'] & BAD) > 0
        o['bad'] |= ~np.isfinite(o['data'])
        bg = background(o['data'], o['bad'])
        o['data'] -= bg
        o['sig'] = robust_sig(o['data'][::7, ::7][~o['bad'][::7, ::7]])
        o['alpha'] = 1.0 / (1.8 * o['texp'])   # DN/s -> var per DN/s (gain ~1.8 e/DN assumed)
        o['psf'] = empirical_psf(o['data'], o['bad'], o['sig'])
        o['zp'] = ab_zp(o['conv'], o['pixar'])
        # fakes belonging to this epoch
        o['inj'] = None; o['fk'] = []
        if o['psf'] is not None and slot['det'] % 3 == 1:   # injection on 6 of 18 detectors
            F = [k for k in fakes if k['ep'] == o['ep']]
            if F:
                ra = np.array([k['ra'] for k in F]); dec = np.array([k['dec'] for k in F])
                x, y = o['wcs'].invert(ra, dec)
                x = np.asarray(x, float); y = np.asarray(y, float)
                ok = np.isfinite(x) & (x > EDGE) & (y > EDGE) & (x < 4088 - EDGE) & (y < 4088 - EDGE)
                if ok.any():
                    ix = np.clip(np.round(x).astype(int), 0, 4087); iy = np.clip(np.round(y).astype(int), 0, 4087)
                    ok &= ~o['bad'][iy, ix]
                sel = np.nonzero(ok)[0]
                if len(sel):
                    mags = np.array([F[i]['mag'] for i in sel])
                    fl = 10 ** (-0.4 * (mags - o['zp']))
                    o['inj'] = o['data'].copy()
                    inject(o['inj'], o['psf'], x[sel], y[sel], fl, o['alpha'], rng)
                    o['fk'] = [dict(fid=F[i]['fid'], x=float(x[i]), y=float(y[i])) for i in sel]
        del o['dq']
    # alignment: warp everything (except ref) to ref grid; refine shift with stars
    sx, sy = find_stars(ref['data'], ref['bad'], ref['sig'], nmax=300, lo=40, hi=200)
    rcx, rcy = centroid(ref['data'], sx, sy)
    rfl = aper(ref['data'], rcx, rcy, r=4)
    for o in ims:
        if o is ref:
            o['A'] = o['data']; o['Ab'] = o['bad']; o['Ainj'] = o['inj'] if o['inj'] is not None else o['data']
            o['dxy'] = (0.0, 0.0); o['scale'] = 1.0; continue
        # predicted star positions in the source frame; measured centroids there -> residual offset
        mp = mapping(rw, o['wcs'])
        px_, py_ = mp(rcx, rcy)
        okp = np.isfinite(px_) & (px_ > 30) & (py_ > 30) & (px_ < 4058) & (py_ < 4058)
        mcx, mcy = centroid(o['data'], np.round(px_[okp]).astype(int), np.round(py_[okp]).astype(int))
        o['d'] = (float(np.nanmedian(mcx - px_[okp])), float(np.nanmedian(mcy - py_[okp])))
        if not np.isfinite(o['d'][0]): o['d'] = (0.0, 0.0)
        a, b, M = warp_to(rw, o['wcs'], o['data'], o['bad'], dxy=o['d'])
        cx, cy = centroid(np.nan_to_num(a), sx, sy)
        o['dxy'] = (float(np.nanmedian(cx - rcx)), float(np.nanmedian(cy - rcy)))
        fl = aper(np.nan_to_num(a), cx, cy, r=4)
        rat = rfl / fl
        good = np.isfinite(rat) & (rfl > 0) & (fl > 0)
        o['scale'] = float(np.nanmedian(rat[good])) if good.sum() > 10 else 1.0
        o['A'] = a * o['scale']; o['Ab'] = b
        if o['inj'] is not None:
            ai, _, _ = warp_to(rw, o['wcs'], o['inj'], o['bad'], dxy=o['d'])
            o['Ainj'] = ai * o['scale']
        else:
            o['Ainj'] = o['A']
        del M
    tl = time.time() - t0
    # differences
    import pandas as pd
    rows, stamps = [], {}
    meta = dict(slot=slot['name'], filt=filt, det=slot['det'], ptg=slot['ptg'],
                eps=[int(o['ep']) for o in ims], nfake=[len(o['fk']) for o in ims], dxy=[o['dxy'] for o in ims], scale=[o['scale'] for o in ims],
                sig=[float(o['sig']) for o in ims], psf_ok=[o['psf'] is not None for o in ims])
    tasks = []
    for i, o in enumerate(ims):
        refs = [p for p in ims if abs(p['t'] - o['t']) > DT_MIN]
        if refs: tasks.append(('sci', i, refs))
        ctl = [p for p in ims if p is not o and abs(p['t'] - o['t']) < 1.0]
        if ctl: tasks.append(('ctl', i, ctl))
    sigpsf = FWHM[filt] / 2.355
    G = np.outer(*(2 * [np.exp(-0.5 * (np.arange(-6, 7) / sigpsf) ** 2)])); G /= G.sum()
    fk_tab = []
    for run in ('sci', 'inj'):
        for kind, i, refs in tasks:
            if run == 'inj' and (kind == 'ctl' or not any(p_['fk'] for p_ in ims)): continue
            o = ims[i]
            key = 'Ainj' if run == 'inj' else 'A'
            I = o[key]
            rl = [np.nan_to_num(p[key] if run == 'sci' else p['A']) for p in refs]
            R = rl[0] if len(rl) == 1 else (0.5 * (rl[0] + rl[1]) if len(rl) == 2 else np.median(np.stack(rl), 0)); del rl
            bad = o['Ab'].copy()
            for p in refs: bad |= p['Ab']
            D = I - R
            D[bad] = 0.0
            nref = len(refs)
            kref = (1.0 if nref == 1 else (0.5 if nref == 2 else np.pi / 2 / nref))
            # 1) remove row/channel (1/f) offsets: median per row in 128-px amplifier channels
            Dp = np.pad(D, ((0, 0), (4, 4)))
            rm = np.median(Dp.reshape(D.shape[0], 32, 128), axis=2)
            D -= np.repeat(rm, 128, axis=1)[:, 4:-4]; del Dp
            D[bad] = 0.0
            # 2) single-pixel outliers (residual CR, RTS/noisy pixels): not PSF-like -> replace by neighbour median
            sp_ = robust_sig(D[::3, ::3][~bad[::3, ::3]])
            sgn = np.sign(D)
            side = np.maximum.reduce([np.roll(D, 1, 0) * sgn, np.roll(D, -1, 0) * sgn, np.roll(D, 1, 1) * sgn, np.roll(D, -1, 1) * sgn])
            out = (np.abs(D) > 5 * sp_) & (np.abs(D) > 5 * np.maximum(side, 0.5 * sp_))
            del sgn, side
            D[out] = 0.0; bad = bad | out
            # 3) matched filter; noise = local empirical background term + Poisson term of I and R
            F = ndi.gaussian_filter(D, sigpsf, truncate=3.0)
            n = 4088 // 128
            Fb = np.where(bad | (np.abs(R) > 3 * o['sig']), np.nan, F)[:n * 128, :n * 128].reshape(n, 128, n, 128).transpose(0, 2, 1, 3).reshape(n, n, -1)
            sb = 1.4826 * np.nanmedian(np.abs(Fb - np.nanmedian(Fb, -1)[..., None]), -1)
            sb = np.where(np.isfinite(sb), sb, np.nanmedian(sb))
            sbF = ndi.zoom(ndi.median_filter(sb, 3), 4088 / n, order=1)[:4088, :4088]
            pois = o['alpha'] * ndi.gaussian_filter(np.clip(I, 0, None) + kref * np.clip(R, 0, None), sigpsf / np.sqrt(2), truncate=3.0) / (4 * np.pi * sigpsf ** 2)
            VF = sbF ** 2 + pois
            SN = F / np.sqrt(VF)
            SN[~np.isfinite(SN)] = 0
            nrm = 1.0
            var = VF
            badd = ndi.binary_dilation(bad, iterations=3)
            mx = ndi.maximum_filter(np.abs(SN), 7)
            pk = (np.abs(SN) == mx) & (np.abs(SN) >= 5) & ~badd
            pk[:EDGE] = pk[-EDGE:] = False; pk[:, :EDGE] = pk[:, -EDGE:] = False
            y, x = np.nonzero(pk)
            In = np.nan_to_num(I); Rn = np.nan_to_num(R)
            if os.environ.get('DEBUG'):
                np.savez(f"{outdir}/dbg_{slot['name']}_{run}_{kind}_{o['ep']}.npz", I=In[1500:2500,1500:2500], R=Rn[1500:2500,1500:2500], D=D[1500:2500,1500:2500], SN=SN[1500:2500,1500:2500], var=var[1500:2500,1500:2500], nrm=nrm, sig=o['sig'])
                raise SystemExit('debug')
            # bright-star proximity map: max of reference within 12 px
            for xi, yi in zip(x, y):
                sn = float(SN[yi, xi])
                s3 = D[yi - 1:yi + 2, xi - 1:xi + 2]
                s7 = D[yi - 3:yi + 4, xi - 3:xi + 4]
                cen = float(D[yi, xi])
                frac = cen / (s3.sum() + 1e-12)                  # ~0.2-0.35 for PSF, ->1 for hot/CR
                f3 = float(aper(D, [xi], [yi], r=3)[0])
                fI = float(aper(In, [xi], [yi], r=3)[0])
                fR = float(aper(Rn, [xi], [yi], r=3)[0])
                rmax = float(np.nanmax(R[max(0, yi - 15):yi + 16, max(0, xi - 15):xi + 16]))
                # second moments of |D| in 7x7
                sa = np.clip(s7 * np.sign(sn), 0, None); tt = sa.sum() + 1e-12
                gg = np.arange(-3, 4); mxx = (sa.sum(0) @ gg ** 2) / tt; myy = (sa.sum(1) @ gg ** 2) / tt
                # number of opposite-sign pixels around (dipole)
                opp = float(np.clip(-s7 * np.sign(sn), 0, None).sum() / (np.abs(s7).sum() + 1e-12))
                ra, dec = 0.0, 0.0
                rows.append(dict(run=run, kind=kind, slot=slot['name'], filt=filt, det=slot['det'], ptg=slot['ptg'],
                                 ep=o['ep'], t=o['t'], refeps=','.join(str(p['ep']) for p in refs),
                                 x=int(xi), y=int(yi), ra=float(ra), dec=float(dec), sn=sn, frac=float(frac),
                                 f3=f3, fI=fI, fR=fR, rmax=rmax, mxx=float(mxx), myy=float(myy), opp=opp,
                                 mag=float(o['zp'] - 2.5 * np.log10(abs(f3))) if f3 != 0 else np.nan,
                                 sig=o['sig']))
            if len(x):
                ra_, dec_ = rw(x.astype(float), y.astype(float))
                for j, (a_, b_) in enumerate(zip(np.atleast_1d(ra_), np.atleast_1d(dec_))):
                    rows[len(rows) - len(x) + j]['ra'] = float(a_); rows[len(rows) - len(x) + j]['dec'] = float(b_)
            if run == 'inj':
                # completeness bookkeeping for fakes injected in this epoch
                for k in o['fk']:
                    rx, ry = rw.invert(*o['wcs'](k['x'], k['y']))
                    rx, ry = float(rx), float(ry)
                    ix, iy = int(round(rx)), int(round(ry))
                    if not (EDGE <= ix < 4088 - EDGE and EDGE <= iy < 4088 - EDGE): continue
                    if badd[iy, ix]: continue
                    loc = SN[iy - 2:iy + 3, ix - 2:ix + 3]
                    fk_tab.append(dict(fid=k['fid'], slot=slot['name'], filt=filt, det=slot['det'], ep=o['ep'],
                                       x=rx, y=ry, snmax=float(loc.max()), rmax=float(np.nanmax(R[max(0, iy - 15):iy + 16, max(0, ix - 15):ix + 16]))))
            del D, F, VF, SN, R, pois, sbF
    pd.DataFrame(rows).to_parquet(f"{outdir}/det_{slot['name']}.parquet")
    pd.DataFrame(fk_tab).to_parquet(f"{outdir}/fk_{slot['name']}.parquet")
    if stamps: np.savez_compressed(f"{outdir}/st_{slot['name']}.npz", **stamps)
    meta['sec'] = time.time() - t0; meta['t_load_align'] = tl; meta['ndet'] = len(rows)
    json.dump(meta, open(f"{outdir}/meta_{slot['name']}.json", 'w'))
    return meta


def build_slots(visits):
    from datetime import datetime
    S = {}
    for v in visits:
        for det in range(1, 19):
            name = f"p{v['ptg']:02d}_{v['filt']}_d{det:02d}"
            s = S.setdefault(name, dict(name=name, filt=v['filt'], det=det, ptg=v['ptg'], files=[]))
            t = datetime.fromisoformat(v['start'])
            s['files'].append(dict(key=f"roman/public/1042/L2/r{v['visit']}_0001_wfi{det:02d}_{v['filt']}_cal.asdf",
                                   ep=v['ep'], t=(t - datetime(2026, 10, 1)).total_seconds() / 86400, filt=v['filt']))
    return [s for s in S.values() if len(s['files']) >= 2]


def make_fakes(seed=42):
    """global artificial-source list: sky positions, one epoch each, mags 20.5-26.5 (flat in mag)."""
    rng = np.random.default_rng(seed)
    out = []; fid = 0
    for ep in range(10):
        n = 6000
        ra = rng.uniform(266.6, 270.4, n); dec = rng.uniform(63.45, 65.0, n)
        mag = rng.uniform(20.5, 26.5, n)
        for a, b, m in zip(ra, dec, mag):
            out.append(dict(fid=fid, ep=ep, ra=float(a), dec=float(b), mag=float(m))); fid += 1
    return out


if __name__ == '__main__':
    visits = json.load(open(sys.argv[1])); outdir = sys.argv[2]; os.makedirs(outdir, exist_ok=True)
    slots = build_slots(visits)
    fakes = make_fakes()
    json.dump(fakes, open(f'{outdir}/fakes.json', 'w'))
    sel = sys.argv[3]
    todo = slots if sel == 'all' else [slots[int(i)] for i in sel.split(',')]
    todo = [s for s in todo if not os.path.exists(f"{outdir}/meta_{s['name']}.json")]
    nw = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    print(len(slots), 'slots;', len(todo), 'to do', flush=True)

    def run(s):
        try:
            m = process_slot(s, outdir, fakes)
            print(s['name'], 'ok', round(m['sec']), 's', m['ndet'], 'dets', 'dxy', m['dxy'], flush=True)
        except Exception as e:
            print(s['name'], 'FAIL', repr(e), traceback.format_exc()[-600:], flush=True)

    if nw == 1:
        for s in todo: run(s)
    else:
        from multiprocessing import Pool
        with Pool(nw) as p: p.map(run, todo, chunksize=1)
