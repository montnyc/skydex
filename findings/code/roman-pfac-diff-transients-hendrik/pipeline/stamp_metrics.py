"""Morphology of the change at a candidate position from mf_lc stamps: D = mean(detection-day stamps) - mean(other stamps)
(same filters), sign-corrected. conc = sum(D, r<1.5 px)/sum(D, r<4 px) (point source ~0.35-0.5, diffuse ghost/halo < 0.25);
ann = robust rms of D in 6-12 px annulus / rms expected from per-exposure noise (spikes/halos >> 1); peak offset from centre.
usage: stamp_metrics.py lcdir vet.json cands.json verdicts out.csv"""
import sys, glob, json, numpy as np, pandas as pd
lcd, vf, cf, verd, out = sys.argv[1:6]
L = pd.DataFrame(json.load(open(f'{lcd}/lc.json'))); v = json.load(open(vf)); C = {c['name']: c for c in json.load(open(cf))}
yy, xx = np.mgrid[-40:41, -40:41]; R = np.hypot(xx, yy)
rows = []
for n in [n for n in v if v[n]['verdict'] in verd.split(',')]:
    c = C[n]; m = L[(L.name == n) & ~L.bad_near & L.filt.isin(c['filts'].split(','))]
    def st(sel):
        a = [np.load(f[0]) for k in sel.key for f in [glob.glob(f"{lcd}/st_{n}_{k.split('/')[-1][:25]}*.npy")] if f]
        return np.nanmean(a, 0) if a else None
    on = m[m.start.str[5:10] == c['day']]; off = m[m.start.str[5:10] != c['day']]
    A, B = st(on), st(off)
    if A is None or B is None: continue
    D = (A - B) * c['sign']
    s1, s4 = np.nansum(D[R < 1.5]), np.nansum(D[R < 4])
    an = D[(R > 6) & (R < 12)]; mad = 1.4826 * np.nanmedian(np.abs(an - np.nanmedian(an)))
    bgr = 1.4826 * np.nanmedian(np.abs(B[R > 20] - np.nanmedian(B[R > 20])))   # off-stamp background scatter
    sub = D[35:46, 35:46]; iy, ix = np.unravel_index(np.nanargmax(sub), sub.shape)
    rows.append(dict(name=n, verdict=v[n]['verdict'], sign=c['sign'], sn=c['sn'], conc=s1 / s4 if s4 > 0 else np.nan,
                     amp=s4, ann_rms=mad, snr_ann=s4 / (mad * np.sqrt((R < 4).sum())) if mad > 0 else np.nan,
                     bggrad=float(np.nanstd(B[(R > 6) & (R < 12)])), off=float(np.hypot(iy - 5, ix - 5)), n_on=len(on), n_off=len(off)))
pd.DataFrame(rows).to_csv(out, index=False); print(len(rows))
