"""Builds the English figure (webp) and the plotted data table for a Skydex draft.
Usage: python skfig.py <tic> <outdir_assets> <outdir_code> <slug> <json: list of [sector, t0, dur_h]> [period]"""
import sys, os, json, io, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import search_qlp as Q, search as S, vet as V, classify as C, duo as U
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from PIL import Image
tic = int(sys.argv[1]); oa, oc, slug = sys.argv[2:5]; evs = json.loads(sys.argv[5]); P = float(sys.argv[6]) if len(sys.argv) > 6 else None
os.makedirs(oa, exist_ok=True); os.makedirs(oc, exist_ok=True)
rows = []; n = len(evs)
fig, axs = plt.subplots(2, n, figsize=(4.2 * n, 6.4), gridspec_kw=dict(height_ratios=[1.5, 1]))
for i, (sec, t0, dur) in enumerate(evs):
    h0, tb, fb = C.prepare(tic, sec)
    D = dur / 24
    tt, ff = V.detr(tb, fb, t0, D, 1.0)
    ax = axs[0, i]
    ax.plot((tt - t0) * 24, (ff - 1) * 1e3, 'o', ms=3, color='k', label='QLP SAP (30 min)')
    for k in range(len(tt)): rows.append(dict(sector=sec, source='QLP_SAP_30min', t_btjd=round(float(tt[k]), 5), dt_h=round(float((tt[k]-t0)*24), 3), rel_flux_ppt=round(float((ff[k]-1)*1e3), 3)))
    sp = U.spoc_lc(tic, sec)
    if sp is not None:
        t2, f2 = V.detr(sp[0], sp[1], t0, D, 1.0)
        ax.plot((t2 - t0) * 24, (f2 - 1) * 1e3 - 25, 's', ms=2.5, color='C0', label='TESS-SPOC PDCSAP (offset -25)')
        for k in range(len(t2)): rows.append(dict(sector=sec, source='TESS-SPOC_PDCSAP', t_btjd=round(float(t2[k]), 5), dt_h=round(float((t2[k]-t0)*24), 3), rel_flux_ppt=round(float((f2[k]-1)*1e3), 3)))
    tc = V.tesscut(h0['RA_OBJ'], h0['DEC_OBJ'], sec, cache='tc')
    px = V.pixel_test(tc, h0['RA_OBJ'], h0['DEC_OBJ'], t0, dur)
    t3, f3 = V.detr(px['own_t'], px['own_f'], t0, D, 1.0)
    b1, b2 = V.binlc(t3, f3, 0.0208)
    ax.plot((b1 - t0) * 24, (b2 - 1) * 1e3 - 50, 'o', ms=2.5, color='C2', label='own 3x3 TESScut (offset -50)')
    for k in range(len(b1)): rows.append(dict(sector=sec, source='own_TESScut_3x3_30min', t_btjd=round(float(b1[k]), 5), dt_h=round(float((b1[k]-t0)*24), 3), rel_flux_ppt=round(float((b2[k]-1)*1e3), 3)))
    ax.set_xlim(-24, 24); ax.set_xlabel('hours from mid-transit'); ax.set_ylabel('relative flux (ppt)')
    ax.set_title(f'Sector {sec}, BTJD {t0:.3f}', fontsize=10)
    lo = min(np.nanmin((b2 - 1) * 1e3 - 50), np.nanmin((ff - 1) * 1e3)) - 6
    ax.set_ylim(lo, 12)
    if i == n - 1: ax.legend(fontsize=7, loc='upper right', framealpha=0.6)
    a = axs[1, i]
    a.imshow(px['diff'], origin='lower', cmap='viridis'); a.plot(px['x0'], px['y0'], 'r+', ms=14, mew=2)
    if 'diff_cx' in px: a.plot(px['diff_cx'], px['diff_cy'], 'wx', ms=10)
    a.set_title(f'S{sec} difference image (out - in), + target', fontsize=8); a.set_xticks([]); a.set_yticks([])
ttl = f'TIC {tic}: ' + (f'transits folded on P = {P:.4f} d' if P else 'two transits, two years apart')
fig.suptitle(ttl, fontsize=11); fig.tight_layout()
buf = io.BytesIO(); fig.savefig(buf, dpi=80); plt.close(fig)
im = Image.open(buf); im.save(os.path.join(oa, f'{slug}.webp'), 'WEBP', quality=80)
import csv
with open(os.path.join(oc, 'transit_data.csv'), 'w', newline='') as fo:
    w = csv.DictWriter(fo, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print(os.path.getsize(os.path.join(oa, f'{slug}.webp')), len(rows))
