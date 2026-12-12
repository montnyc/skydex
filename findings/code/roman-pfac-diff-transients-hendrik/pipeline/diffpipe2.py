"""Generalised difference-image search (extends new_fields/tools/diffpipe.py to arbitrary overlaps and all filters).

slot = anchor pixel grid (one cal file) + member cal files of the same filter that overlap it (any pointing/detector/program).
All members are warped onto the anchor grid (WCS polynomial + star-centroid shift refinement, flux scale on stars).
tasks (from the slot list): ('sci', target, [refs])  -> D = target - nanmedian(refs)   (refs |dt| > 3 d)
                            ('ctl', target, [refs])  -> same, refs from the same day (null test)
Injection: on slots with inj=True, 40 artificial point sources (empirical PSF of the image, 20.5-26.5 mag flat) are put
into every sci target's raw frame before warping; the 'inj' run repeats the sci tasks with them.
Peaks |S/N|>=5 of the matched filter -> det_<slot>.parquet (same columns as diffpipe.py), fk_<slot>.parquet.
usage: diffpipe2.py slots.json outdir all|i,j,.. NWORK
"""
import sys, os, json, time, traceback, zlib, warnings
import numpy as np
from scipy import ndimage as ndi
warnings.filterwarnings('ignore')
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'new_fields', 'tools'))
import diffpipe as dp
from diffpipe import fetch, background, find_stars, centroid, aper, empirical_psf, inject, mapping, warp_to, robust_sig, ab_zp

FWHM = {'f062': 1.9, 'f087': 1.9, 'f106': 2.0, 'f129': 2.1, 'f146': 2.2, 'f158': 2.2, 'f184': 2.4, 'f213': 2.6}
EDGE = dp.EDGE
NFAKE = 40


def prep(o, rng, do_inj):
    o['bad'] = ((o['dq'] & dp.BAD) > 0) | ~np.isfinite(o['data'])
    o['data'] -= background(o['data'], o['bad'])
    o['sig'] = robust_sig(o['data'][::7, ::7][~o['bad'][::7, ::7]])
    o['alpha'] = 1.0 / (1.8 * o['texp'])
    o['zp'] = ab_zp(o['conv'], o['pixar'])
    o['psf'] = empirical_psf(o['data'], o['bad'], o['sig']) if do_inj else None
    del o['dq']


def process_slot(slot, outdir):
    t0 = time.time()
    filt = slot['filt']; mem = slot['members']
    rng = np.random.default_rng(zlib.crc32(slot['name'].encode()))
    targets = {t[1] for t in slot['tasks'] if t[0] == 'sci'}
    ims = []
    anc = fetch(slot['anchor']); prep(anc, rng, False)
    rw = anc['wcs']
    sx, sy = find_stars(anc['data'], anc['bad'], anc['sig'], nmax=300, lo=40, hi=200)
    rcx, rcy = centroid(anc['data'], sx, sy); rfl = aper(anc['data'], rcx, rcy, r=4)
    asig = anc['sig']
    for i, f in enumerate(mem):
        if f['key'] == slot['anchor']:
            o = anc; o.update(f)
            if slot.get('inj') and i in targets and o.get('psf') is None:
                o['psf'] = empirical_psf(o['data'], o['bad'], o['sig'])
        else:
            o = fetch(f['key']); o.update(f); prep(o, rng, slot.get('inj') and i in targets)
        o['fk'] = []; inj = None
        if slot.get('inj') and i in targets and o['psf'] is not None:
            FK = [k for k in slot['fakes'] if k['ep'] == o['ep']]
            if FK:
                ra = np.array([k['ra'] for k in FK]); dec = np.array([k['dec'] for k in FK])
                x, y = o['wcs'].invert(ra, dec); x = np.asarray(x, float); y = np.asarray(y, float)
                ok = np.isfinite(x) & (x > EDGE) & (y > EDGE) & (x < 4088 - EDGE) & (y < 4088 - EDGE)
                ix = np.clip(np.nan_to_num(np.round(x)).astype(int), 0, 4087); iy = np.clip(np.nan_to_num(np.round(y)).astype(int), 0, 4087)
                ok &= ~o['bad'][iy, ix]
                sel = np.nonzero(ok)[0]
                if len(sel):
                    fl = 10 ** (-0.4 * (np.array([FK[j]['mag'] for j in sel]) - o['zp']))
                    inj = o['data'].copy(); inject(inj, o['psf'], x[sel], y[sel], fl, o['alpha'], rng)
                    o['fk'] = [dict(fid=FK[j]['fid'], ra=float(ra[j]), dec=float(dec[j]), mag=FK[j]['mag']) for j in sel]
        if o is anc:
            o['A'] = o['data']; o['Ab'] = o['bad']; o['Ainj'] = inj
            o['dxy'] = (0.0, 0.0); o['scale'] = 1.0
            ims.append(o); continue
        mp = mapping(rw, o['wcs']); px_, py_ = mp(rcx, rcy)
        okp = np.isfinite(px_) & (px_ > 30) & (py_ > 30) & (px_ < 4058) & (py_ < 4058)
        d = (0.0, 0.0)
        if okp.sum() >= 5:
            mcx, mcy = centroid(o['data'], np.round(px_[okp]).astype(int), np.round(py_[okp]).astype(int))
            dd = (float(np.nanmedian(mcx - px_[okp])), float(np.nanmedian(mcy - py_[okp])))
            if np.isfinite(dd[0]) and abs(dd[0]) < 5 and abs(dd[1]) < 5: d = dd
        a, b, M = warp_to(rw, o['wcs'], o['data'], o['bad'], dxy=d); del M
        b |= ~np.isfinite(a)
        cx, cy = centroid(np.nan_to_num(a), sx, sy)
        fl = aper(np.nan_to_num(a), cx, cy, r=4); rat = rfl / fl
        # anchor 'stars' include cosmic rays / hot pixels of the single anchor exposure -> keep plausible ratios only
        zr = 10 ** (-0.4 * (anc['zp'] - o['zp']))
        good = np.isfinite(rat) & (rfl > 0) & (fl > 0) & ~b[np.clip(sy, 0, 4087), np.clip(sx, 0, 4087)] & (rat > 0.33 * zr) & (rat < 3 * zr)
        o['scale'] = float(np.nanmedian(rat[good])) if good.sum() > 10 else float(10 ** (-0.4 * (anc['zp'] - o['zp'])))
        o['nscale'] = int(good.sum())
        o['dxy'] = (float(np.nanmedian((cx - rcx)[good])), float(np.nanmedian((cy - rcy)[good]))) if good.sum() else (np.nan, np.nan)
        o['A'] = (a * o['scale']).astype(np.float32); o['Ab'] = b
        o['Ainj'] = None
        if inj is not None:
            ai, _, M = warp_to(rw, o['wcs'], inj, o['bad'], dxy=d); del M
            o['Ainj'] = (ai * o['scale']).astype(np.float32)
        o['zp'] = anc['zp']           # after scaling everything is on the anchor's photometric scale
        o['sig'] = o['sig'] * o['scale']; o['alpha'] = o['alpha'] * o['scale']
        del o['data'], o['bad']
        ims.append(o)
    tl = time.time() - t0
    import pandas as pd
    rows, fk_tab = [], []
    sigpsf = FWHM[filt] / 2.355
    for run in ('sci', 'inj'):
        for kind, i, refl in slot['tasks']:
            o = ims[i]
            if run == 'inj' and (kind == 'ctl' or o['Ainj'] is None): continue
            I = o['Ainj'] if run == 'inj' else o['A']
            refs = [ims[j] for j in refl]
            st = np.stack([np.where(p['Ab'], np.nan, p['A']) for p in refs])
            nvalid = np.isfinite(st).sum(0)
            R = st[0] if len(refs) == 1 else np.nanmedian(st, 0); del st
            bad = o['Ab'] | (nvalid == 0)
            covfrac = 1 - bad[EDGE:-EDGE, EDGE:-EDGE].mean()
            if covfrac < 0.02: continue
            R = np.where(bad, 0, R).astype(np.float32)
            D = np.where(bad, 0, I - R).astype(np.float32)
            kref = np.where(nvalid <= 1, 1.0, np.where(nvalid == 2, 0.5, np.pi / 2 / np.maximum(nvalid, 1))).astype(np.float32)
            Dp = np.pad(D, ((0, 0), (4, 4)))
            rm = np.median(Dp.reshape(D.shape[0], 32, 128), axis=2)
            D -= np.repeat(rm, 128, axis=1)[:, 4:-4]; del Dp
            D[bad] = 0.0
            sp_ = robust_sig(D[::3, ::3][~bad[::3, ::3]])
            sgn = np.sign(D)
            side = np.maximum.reduce([np.roll(D, 1, 0) * sgn, np.roll(D, -1, 0) * sgn, np.roll(D, 1, 1) * sgn, np.roll(D, -1, 1) * sgn])
            out = (np.abs(D) > 5 * sp_) & (np.abs(D) > 5 * np.maximum(side, 0.5 * sp_)); del sgn, side
            D[out] = 0.0; bad = bad | out
            F = ndi.gaussian_filter(D, sigpsf, truncate=3.0)
            n = 4088 // 128
            Fb = np.where(bad | (np.abs(R) > 3 * o['sig']), np.nan, F)[:n * 128, :n * 128].reshape(n, 128, n, 128).transpose(0, 2, 1, 3).reshape(n, n, -1)
            sb = 1.4826 * np.nanmedian(np.abs(Fb - np.nanmedian(Fb, -1)[..., None]), -1); del Fb
            sb = np.where(np.isfinite(sb), sb, np.nanmedian(sb))
            sbF = ndi.zoom(ndi.median_filter(sb, 3), 4088 / n, order=1)[:4088, :4088]
            pois = o['alpha'] * ndi.gaussian_filter(np.clip(np.nan_to_num(I), 0, None) + kref * np.clip(R, 0, None), sigpsf / np.sqrt(2), truncate=3.0) / (4 * np.pi * sigpsf ** 2)
            SN = F / np.sqrt(sbF ** 2 + pois); SN[~np.isfinite(SN)] = 0
            del pois, kref
            badd = ndi.binary_dilation(bad, iterations=3)
            mx = ndi.maximum_filter(np.abs(SN), 7)
            pk = (np.abs(SN) == mx) & (np.abs(SN) >= 5) & ~badd
            pk[:EDGE] = pk[-EDGE:] = False; pk[:, :EDGE] = pk[:, -EDGE:] = False
            y, x = np.nonzero(pk)
            In = np.nan_to_num(I)
            n0 = len(rows)
            for xi, yi in zip(x, y):
                sn = float(SN[yi, xi])
                s3 = D[yi - 1:yi + 2, xi - 1:xi + 2]; s7 = D[yi - 3:yi + 4, xi - 3:xi + 4]
                frac = float(D[yi, xi]) / (s3.sum() + 1e-12)
                f3 = float(aper(D, [xi], [yi], r=3)[0])
                fI = float(aper(In, [xi], [yi], r=3)[0]); fR = float(aper(R, [xi], [yi], r=3)[0])
                rmax = float(np.nanmax(R[max(0, yi - 15):yi + 16, max(0, xi - 15):xi + 16]))
                sa = np.clip(s7 * np.sign(sn), 0, None); tt = sa.sum() + 1e-12
                gg = np.arange(-3, 4); mxx = (sa.sum(0) @ gg ** 2) / tt; myy = (sa.sum(1) @ gg ** 2) / tt
                opp = float(np.clip(-s7 * np.sign(sn), 0, None).sum() / (np.abs(s7).sum() + 1e-12))
                rows.append(dict(run=run, kind=kind, slot=slot['name'], filt=filt, prog=o.get('prog'), key=o['key'],
                                 pix=o['pix'], ep=o['ep'], t=o['t'], refeps=','.join(sorted({str(p['ep']) for p in refs})),
                                 nref=int(nvalid[yi, xi]), x=int(xi), y=int(yi), ra=0.0, dec=0.0, sn=sn, frac=frac,
                                 f3=f3, fI=fI, fR=fR, rmax=rmax, mxx=float(mxx), myy=float(myy), opp=opp,
                                 mag=float(o['zp'] - 2.5 * np.log10(abs(f3))) if f3 != 0 else np.nan, sig=o['sig']))
            if len(x):
                ra_, dec_ = rw(x.astype(float), y.astype(float))
                for j, (a_, b_) in enumerate(zip(np.atleast_1d(ra_), np.atleast_1d(dec_))):
                    rows[n0 + j]['ra'] = float(a_); rows[n0 + j]['dec'] = float(b_)
            if run == 'inj':
                for k in o['fk']:
                    rx, ry = rw.invert(k['ra'], k['dec']); rx, ry = float(rx), float(ry)
                    if not (np.isfinite(rx) and np.isfinite(ry)): continue
                    ix, iy = int(round(rx)), int(round(ry))
                    if not (EDGE <= ix < 4088 - EDGE and EDGE <= iy < 4088 - EDGE) or badd[iy, ix]: continue
                    loc = SN[iy - 2:iy + 3, ix - 2:ix + 3]
                    fk_tab.append(dict(fid=k['fid'], slot=slot['name'], filt=filt, key=o['key'], pix=o['pix'], ep=o['ep'], ra=k['ra'], dec=k['dec'],
                                       mag=k['mag'], snmax=float(loc.max()), rmax=float(np.nanmax(R[max(0, iy - 15):iy + 16, max(0, ix - 15):ix + 16]))))
            del D, F, SN, R, sbF, badd, mx, pk, In
    pd.DataFrame(rows).to_parquet(f"{outdir}/det_{slot['name']}.parquet")
    pd.DataFrame(fk_tab).to_parquet(f"{outdir}/fk_{slot['name']}.parquet")
    meta = dict(slot=slot['name'], filt=filt, n=len(ims), dxy=[o['dxy'] for o in ims], scale=[o['scale'] for o in ims],
                sec=time.time() - t0, t_load_align=tl, ndet=len(rows), nfake=sum(len(o['fk']) for o in ims))
    json.dump(meta, open(f"{outdir}/meta_{slot['name']}.json", 'w'))
    return meta


if __name__ == '__main__':
    slots = json.load(open(sys.argv[1])); outdir = sys.argv[2]; os.makedirs(outdir, exist_ok=True)
    sel = sys.argv[3]
    todo = slots if sel == 'all' else [slots[int(i)] for i in sel.split(',')]
    todo = [s for s in todo if not os.path.exists(f"{outdir}/meta_{s['name']}.json")]
    nw = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    print(len(slots), 'slots;', len(todo), 'to do', flush=True)

    def run(s):
        if os.path.exists(f"{outdir}/meta_{s['name']}.json") or os.path.exists(f"{outdir}/busy_{s['name']}"): return
        open(f"{outdir}/busy_{s['name']}", 'w').close()
        try:
            m = process_slot(s, outdir)
            print(s['name'], 'ok', round(m['sec']), 's', m['ndet'], 'dets', flush=True)
        except Exception as e:
            print(s['name'], 'FAIL', repr(e), traceback.format_exc()[-800:], flush=True)

    if nw == 1:
        for s in todo: run(s)
    else:
        from multiprocessing import Pool
        with Pool(nw, maxtasksperchild=4) as p: p.map(run, todo, chunksize=1)
