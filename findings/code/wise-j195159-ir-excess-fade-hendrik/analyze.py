"""Reproduce the key numbers and the light-curve figure for wise-j195159-ir-excess-fade-hendrik.

Inputs (same directory):
  neowise_visit_lightcurve.csv     visit medians (pipeline output, NEOWISE-R single exposures, quality-cut, per-visit zero point)
  neowise_single_exposures.csv     all NEOWISE-R single-exposure detections within 2.5" (IRSA neowiser_p1bs_psd)
  allwise_2010_single_exposures.csv AllWISE multi-epoch photometry within 3" (IRSA allwise_p3as_mep)
  ztf_30d_bins.csv                 ZTF DR light curve (IRSA), catflags==0, 30-day median bins
Run:  python3 analyze.py   (writes lightcurve.png next to this file)
"""
import os, numpy as np, pandas as pd
H = os.path.dirname(os.path.abspath(__file__))
v = pd.read_csv(f'{H}/neowise_visit_lightcurve.csv')
s = pd.read_csv(f'{H}/neowise_single_exposures.csv', dtype={'cc_flags': str, 'moon_masked': str})
a = pd.read_csv(f'{H}/allwise_2010_single_exposures.csv', dtype={'moon_masked': str})
z = pd.read_csv(f'{H}/ztf_30d_bins.csv')
yr = lambda mjd: 2000 + (np.asarray(mjd) - 51544.5) / 365.25

bright = v[v.year < 2016.5]; plateau = v[(v.year > 2018) & (v.year < 2024)]; last = v.iloc[-1]
print('AllWISE 2010  W1 %.2f  W2 %.2f' % (a.w1mpro_ep.median(), a.w2mpro_ep.median()))
print('NEOWISE max   W1 %.2f  W2 %.2f' % (v.w1.min(), v.w2.min()))
print('bright 2014-16 W1-W2 %.2f' % (bright.w1 - bright.w2).median())
print('plateau 2018-23 W1 %.3f +- %.3f  W2 %.3f +- %.3f  W1-W2 %.3f' % (plateau.w1.mean(), plateau.w1.std(), plateau.w2.mean(), plateau.w2.std(), (plateau.w1 - plateau.w2).mean()))
print('last visit %.2f  W1 %.2f  W2 %.2f' % (last.year, last.w1, last.w2))
for f in ('zg', 'zr'):
    q = z[z.filtercode == f]
    print('ZTF %s 2018-2025: median %.2f, scatter of 30-d bins %.3f mag (n=%d bins)' % (f, q.mag.median(), q.mag.std(), len(q)))
# excess colour of the vanished component
f = lambda m: 10 ** (-0.4 * m)
e1 = f(a.w1mpro_ep.median()) - f(plateau.w1.mean()); e2 = f(a.w2mpro_ep.median()) - f(plateau.w2.mean())
print('excess (2010 minus plateau): W1 %.2f  W2 %.2f  W1-W2 %.2f' % (-2.5 * np.log10(e1), -2.5 * np.log10(e2), -2.5 * np.log10(e1 / e2)))
# centroid shift bright vs faint state (arcsec, relative to the catalogue position)
g = s[(s.cc_flags.str[:2] == '00')]
t = yr(g.mjd); ra0, de0 = 297.99642, 26.90524
dx = (g.ra - ra0) * np.cos(np.radians(de0)) * 3600; dy = (g.dec - de0) * 3600
for lab, m in (('2014-2016', t < 2016.5), ('2018-2023', (t > 2018) & (t < 2024))):
    print('centroid %s: dx %.2f" dy %.2f" (n=%d)' % (lab, dx[m].median(), dy[m].median(), m.sum()))

import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig, ax = plt.subplots(3, 1, figsize=(6.4, 6.4), sharex=True, gridspec_kw=dict(height_ratios=[3, 1.1, 1.3]))
for b, c in (('w1', '#1f6fb4'), ('w2', '#c8432b')):
    ax[0].errorbar(v.year, v[b], v[b + '_err'], fmt='o', ms=4, color=c, label=b.upper() + ' NEOWISE (visit median)')
    ax[0].plot([yr(a.mjd.median())], [a[b + 'mpro_ep'].median()], 's', mfc='none', ms=7, color=c, label=b.upper() + ' AllWISE 2010')
ax[0].invert_yaxis(); ax[0].set_ylabel('mag (Vega)'); ax[0].legend(fontsize=6.5, loc='lower left')
ax[0].set_title('WISEA J195159.13+265418.1  (l=63.52, b=-0.05)', fontsize=9)
ax[1].errorbar(v.year, v.w1 - v.w2, np.hypot(v.w1_err, v.w2_err), fmt='o', ms=3, color='k'); ax[1].set_ylabel('W1-W2')
for fl, c in (('zg', 'g'), ('zr', '#b03030')):
    q = z[z.filtercode == fl]; ax[2].plot(yr(q.mjd), q.mag - q.mag.median(), '.', color=c, label=f'ZTF {fl[1]} (median {q.mag.median():.2f})')
ax[2].set_ylim(0.25, -0.25); ax[2].set_ylabel('optical dmag'); ax[2].set_xlabel('year'); ax[2].legend(fontsize=6.5)
fig.tight_layout(); fig.savefig(f'{H}/lightcurve.png', dpi=100)
