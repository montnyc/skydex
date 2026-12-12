"""Figure, transit_data.csv and viewer points for TIC 91638966.

Usage: python3 skfig.py OUT_ASSETS OUT_CODE ID
Needs the modules stsearch.py, fetch.py, vet.py, pixcheck.py from this folder (public MAST data, no login).
"""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vet, fetch, pixcheck
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

TIC, RA, DEC = 91638966, 39.7296872, -36.8232040
P, T0 = 32.22733, 1384.7937
EVENTS = [(3, 1384.7937), (30, 2126.022), (104, 4188.572)]
D = 4.5 / 24
out_a, out_c, fid = sys.argv[1:4]
os.makedirs(out_a, exist_ok=True); os.makedirs(out_c, exist_ok=True)
lcs = [vet.prep(x) for x in fetch.all_lcs(TIC, sectors_other={s for s, _ in EVENTS})]
pix = []
for s, tc in EVENTS:
    pc = pixcheck.pixcheck(RA, DEC, s, tc, D, [])
    pix.append(pc)
    lcs.append(vet.prep(dict(pipe='TESScut', sector=s, t=pc[1]['t'], f=pc[1]['lc'])))
COL = {'QLP': 'k', 'TGLC': '#d62728', 'TESS-SPOC': '#257de0', 'TESScut': '#2ca02c'}
rows = ['pipeline,sector,hours_from_mid,rel_flux_ppt']
viewer = {}
fig = plt.figure(figsize=(10, 6.2))
gs = fig.add_gridspec(2, 3, height_ratios=[1.6, 1])
for k, (s, tc) in enumerate(EVENTS):
    ax = fig.add_subplot(gs[0, k]); off = 0
    for p in ('QLP', 'TGLC', 'TESS-SPOC', 'TESScut'):
        for x in [x for x in lcs if x['pipe'] == p and x['sector'] == s]:
            m = np.abs(x['tb'] - tc) < 0.5
            if m.sum() < 10:
                continue
            h = (x['tb'][m] - tc) * 24; f = (x['rb'][m] - 1) * 1e3
            ax.plot(h, f - off, 'o', ms=3, color=COL[p], label=p)
            rows += [f'{p},{s},{a:.3f},{b:.3f}' for a, b in zip(h, f)]
            if p == 'QLP':
                viewer[s] = [[round(float(a), 3), round(float(b), 2)] for a, b in zip(h, f)]
            off += 8
    ax.axvspan(-2.25, 2.25, color='0.9', zorder=0)
    ax.set_title(f'Sector {s}, BTJD {tc:.3f}', fontsize=9)
    ax.set_xlabel('hours from mid-transit'); ax.set_xlim(-12, 12)
    if k == 0:
        ax.set_ylabel('relative flux (ppt), offset 8 ppt per source')
        ax.legend(fontsize=7, loc='lower left')
for k, ((s, tc), (pr, pa)) in enumerate(zip(EVENTS, pix)):
    ax = fig.add_subplot(gs[1, k])
    v = np.nanpercentile(np.abs(pa['snr']), 99)
    ax.imshow(pa['snr'], origin='lower', cmap='RdBu_r', vmin=-v, vmax=v)
    ax.plot(pr['x0'], pr['y0'], '+', color='k', ms=12, mew=2)
    ax.set_title(f'S{s} difference image, centroid {pr["offset_target_px"]:.2f} px', fontsize=8)
    ax.set_xticks([]); ax.set_yticks([])
fig.suptitle(f'TIC {TIC}: three transits, P = {P} d', fontsize=10)
fig.tight_layout()
png = os.path.join(out_c, 'figure.png'); fig.savefig(png, dpi=80); plt.close(fig)
from PIL import Image
Image.open(png).convert('RGB').save(os.path.join(out_a, fid + '.webp'), 'WEBP', quality=80)
os.remove(png)
open(os.path.join(out_c, 'transit_data.csv'), 'w').write('\n'.join(rows) + '\n')
json.dump(viewer, open(os.path.join(out_c, 'viewer_points.json'), 'w'))
print('ok', [round(p[0]['offset_target_px'], 2) for p in pix])
