"""Forced photometry + north-up stamps at candidate positions in every exposure (hdr json) that covers them.
Each cal file is downloaded once (first ~76 MB, RAM only) and measured for all candidates on it.
Stamp: 81x81 px at 0.11"/px, north up, east left, sampled through the file's own WCS (bilinear), local
background = median of the annulus 8-14 px. Flux: aperture r=3 px, in uJy (conversion_megajanskys * pixel_area),
error from the annulus scatter. DQ: any bad-flagged pixel within 3 px -> bad_near.
usage: mf_lc.py hdr.json cands.json outdir [NTHR]
cands.json: [{"name","ra","dec"}, ...]"""
import sys, os, json, warnings
import numpy as np
from scipy import ndimage as ndi
from concurrent.futures import ThreadPoolExecutor
from matplotlib.path import Path
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'new_fields', 'tools'))
import diffpipe as dp
warnings.filterwarnings('ignore')
HDR, CF, OUT = sys.argv[1:4]; NT = int(sys.argv[4]) if len(sys.argv) > 4 else 4
os.makedirs(OUT, exist_ok=True)
H = [h for h in json.load(open(HDR)) if len(h['poly']) == 8 and h['start']]
C = json.load(open(CF))
S = int(os.environ.get("STAMP", "81")); s = 0.11 / 3600   # STAMP: stamp size in px (odd)


def inside(h, ra, dec):
    xs = (np.array(h['poly'][0::2]) - ra) * np.cos(np.radians(dec)) * 3600; ys = (np.array(h['poly'][1::2]) - dec) * 3600
    return Path(np.c_[xs, ys]).contains_point((0, 0), radius=-4)   # >= 2" inside the footprint


jobs = {}
for c in C:
    for h in H:
        if abs(h['poly'][1] - c['dec']) < 0.3 and inside(h, c['ra'], c['dec']): jobs.setdefault(h['key'], []).append(c)
MAXPER = int(os.environ.get('MAXPER', '0'))
if MAXPER:   # at most MAXPER exposures per (candidate, filter), spread over time
    per = {}
    for k, cs in jobs.items():
        h = next(x for x in H if x['key'] == k)
        for c in cs: per.setdefault((c['name'], h['filt']), []).append((h['start'], k))
    keep = {}
    for (n, f), l in per.items():
        l.sort(); idx = np.unique(np.linspace(0, len(l) - 1, min(MAXPER, len(l))).round().astype(int))
        for i in idx: keep.setdefault(l[i][1], set()).add(n)
    jobs = {k: [c for c in jobs[k] if c['name'] in keep[k]] for k in keep}
MAXBASE = int(os.environ.get('MAXBASE', '0'))
if MAXBASE:   # per candidate with 'day' (MM-DD) and 'filts': all exposures of that day in those filters + MAXBASE others spread in time
    keep = {}
    hk = {x['key']: x for x in H}
    for c in C:
        if 'day' not in c: continue
        fs = c['filts'].split(',')
        l = sorted((hk[k]['start'], k) for k, cs in jobs.items() if c in cs and hk[k]['filt'].lower() in fs)
        on = [k for t, k in l if t[5:10] == c['day']]; off = [(t, k) for t, k in l if t[5:10] != c['day']]
        idx = np.unique(np.linspace(0, len(off) - 1, min(MAXBASE, len(off))).round().astype(int)) if off else []
        for k in on + [off[i][1] for i in idx]: keep.setdefault(k, []).append(c)
    jobs = keep
print(len(jobs), 'files for', len(C), 'candidates', flush=True)
k_ = (np.arange(S) - S // 2) * s
YY, XX = np.meshgrid(k_[::-1], -k_, indexing='ij')     # row 0 = north, col 0 = east
R = np.hypot(*np.meshgrid(np.arange(S) - S // 2, np.arange(S) - S // 2))


def one(key):
    try:
        o = dp.fetch(key)
    except Exception as e:
        return [dict(key=key, error=repr(e))]
    w = o['wcs']; d = o['data']; bad = ((o['dq'] & dp.BAD) > 0) | ~np.isfinite(d)
    h = next(x for x in H if x['key'] == key)
    res = []
    for c in jobs[key]:
        ra = c['ra'] + XX / np.cos(np.radians(c['dec'])); dec = c['dec'] + YY
        x, y = w.invert(ra, dec); x = np.asarray(x); y = np.asarray(y)
        st = ndi.map_coordinates(np.where(bad, 0, d), [y, x], order=1, cval=np.nan).astype(np.float32)
        sb = ndi.map_coordinates(bad.astype(np.uint8), [y, x], order=0, cval=1).astype(bool)
        an = (R >= 8) & (R <= 14) & ~sb & np.isfinite(st)
        bg = float(np.median(st[an])) if an.sum() > 20 else np.nan
        sig = float(1.4826 * np.median(np.abs(st[an] - bg))) if an.sum() > 20 else np.nan
        st = st - bg
        ap = R <= 3
        f = float(np.nansum(st[ap])); e = float(sig * np.sqrt(ap.sum()))
        u = o['conv'] * o['pixar'] * 1e12      # DN/s -> uJy
        res.append(dict(name=c['name'], key=key, filt=h['filt'], start=h['start'], texp=o['texp'], prog=key.split('/')[2],
                        pix=f"{h['ra_v1']:.4f}_{h['dec_v1']:.4f}_{h['pa']:.1f}_{key.split('_wfi')[1][:2]}",
                        flux_ujy=f * u, err_ujy=e * u, bad_near=bool(sb[R <= 3].any()), peak=float(np.nanmax(st[R <= 3]) * u)))
        np.save(f"{OUT}/st_{c['name']}_{os.path.basename(key)[:-15]}.npy", (st * u).astype(np.float16))
    del o
    return res


with ThreadPoolExecutor(NT) as ex: R_ = [r for rr in ex.map(one, sorted(jobs)) for r in rr]
json.dump(R_, open(f'{OUT}/lc.json', 'w'))
print('done', len(R_), sum('error' in r for r in R_))
