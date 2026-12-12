"""Page images for the strongest 1084 transients.
rgb_<ID>.png : 168x168 px at native 0.11"/px (18.5"), three filters of one night (short -> blue, long -> red),
               results/color/tools/render.to_rgb2 with soft colours (sat=0.4, lum_s=col_s=1 i.e. Gauss sigma=1 px),
               no upscaling, no sharpening; north up, east left; two ticks mark the object.
ctx_<ID>.jpg : 60"x60" (545 px) surroundings from the same exposures and mapping, north up, box = rgb cutout.
Input: mf_lc.py stamps (STAMP=561) of all exposures of the chosen night/filters (mean per filter, 3-sigma clipped).
usage: seite_png.py lcdir cands.json outdir"""
import sys, os, json, glob, numpy as np
from PIL import Image, ImageDraw
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'color', 'tools'))
import render; render.WB_BAND = (90, 99.5)   # white balance on moderately bright pixels (excludes saturated stars)
from render import to_rgb2
LCD, CF, OUT = sys.argv[1:4]; os.makedirs(OUT, exist_ok=True)
L = json.load(open(f'{LCD}/lc.json')); C = json.load(open(CF))
WL = {'f087': .87, 'f106': 1.06, 'f129': 1.29, 'f158': 1.58, 'f184': 1.84}
info = {}
for c in C:
    n = c['name']; fs = sorted(c['filts'].split(','), key=WL.get); ch = []; used = {}
    for f in fs:
        ks = [r['key'] for r in L if r['name'] == n and r['filt'].lower() == f and r['start'][5:10] == c['day'] and 'error' not in r]
        A = np.array([np.load(glob.glob(f"{LCD}/st_{n}_{os.path.basename(k)[:25]}*.npy")[0]).astype(float) for k in ks])
        med = np.nanmedian(A, 0); sd = 1.4826 * np.nanmedian(np.abs(A - med), 0) + 1e-6
        A = np.where(np.abs(A - med) > 3 * sd + 0.2 * np.abs(med), np.nan, A) if len(A) >= 3 else A
        ch.append(np.nanmean(A, 0)); used[f] = len(ks)
    S = ch[0].shape[0]; m = S // 2
    def rgb(h, **kw):
        cut = [x[m - h:m + h, m - h:m + h] for x in ch]          # row 0 = north already
        img, wb, par = to_rgb2(cut[2], cut[1], cut[0], sat=0.4, lum_s=1.0, col_s=1.0, **kw)
        return img, wb, par
    img, wb, par = rgb(84)
    im = Image.fromarray(img); d = ImageDraw.Draw(im); cx = cy = 84
    for (x0, y0, x1, y1) in ((cx, cy - 14, cx, cy - 7), (cx + 7, cy, cx + 14, cy)):
        d.line([(x0, y0), (x1, y1)], fill=(255, 255, 255), width=1)
    im.save(f'{OUT}/rgb_{n}.png')
    img2, _, _ = rgb(272, wb=wb)
    im2 = Image.fromarray(img2); d2 = ImageDraw.Draw(im2); c2 = 272
    d2.rectangle([c2 - 84, c2 - 84, c2 + 84, c2 + 84], outline=(255, 255, 255), width=1)
    im2.save(f'{OUT}/ctx_{n}.jpg', quality=88)
    info[n] = dict(tag=c['day'], filter_blau_gruen_rot=[f.upper() for f in fs], belichtungen=used, weissabgleich=[round(x, 3) for x in wb])
    print(n, info[n])
json.dump(info, open(f'{OUT}/bilder_info.json', 'w'), indent=1)
