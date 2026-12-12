"""Offline (stdlib only): rebuild plot_points.json and the peak columns of catalog.csv from lightcurves.csv.
usage: python3 findings/code/roman-pfac-diff-transients-hendrik/build_tables.py"""
import csv, json, math, os, datetime as dt
D = os.path.dirname(os.path.abspath(__file__))
rows = list(csv.DictReader(open(os.path.join(D, 'lightcurves.csv'))))
t0 = dt.date(2026, 10, 1); pts = {}
for r in rows:
    if r['id'] == 'T23855':
        pts.setdefault(r['filter'], []).append([(dt.date.fromisoformat(r['date']) - t0).days, round(float(r['flux_ujy']), 3), round(float(r['err_ujy']), 3)])
json.dump(pts, open(os.path.join(D, 'plot_points.json'), 'w'))
peak = {}
for r in rows:
    f = float(r['flux_ujy'])
    if r['id'] not in peak or f > peak[r['id']][0]: peak[r['id']] = (f, r['date'], r['filter'])
for k, (f, d, b) in sorted(peak.items()):
    print(f"{k}: peak {f:.3f} uJy = {23.9 - 2.5 * math.log10(f):.2f} AB on {d} in {b}")
