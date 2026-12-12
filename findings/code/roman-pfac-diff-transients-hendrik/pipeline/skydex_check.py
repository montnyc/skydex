"""Skydex cross-match: all text files under findings/ (and any file changed in PR heads) on origin/main and on every refs/remotes/pr/*;
decimal (ra, dec) pairs and sexagesimal hh:mm:ss +dd:mm:ss; plus ID strings (AT/SN names, our IDs).
usage: skydex_check.py skydex_clone result.json out.txt"""
import sys, re, subprocess, json, numpy as np
REPO, RES, OUT = sys.argv[1:4]
g = lambda *a: subprocess.run(['git', '-C', REPO, *a], capture_output=True, text=True).stdout
refs = ['origin/main'] + g('for-each-ref', '--format=%(refname:short)', 'refs/remotes/pr').split()
dec_re = re.compile(r'(?<![\d.])(\d{1,3}\.\d{3,})\s*[,;/ |]\s*\+?(-?\d{1,2}\.\d{3,})')
sex_re = re.compile(r'(\d{1,2})[:h ](\d{2})[:m ](\d{2}(?:\.\d+)?)s?\s*[, ]?\s*([+-]\d{1,2})[:d° ](\d{2})[:\'′ ](\d{2}(?:\.\d+)?)')
pts, texts, nfiles = [], {}, 0
for r in refs:
    files = g('ls-tree', '-r', '--name-only', r, 'findings').split() if r == 'origin/main' else \
        [f for f in g('diff', '--name-only', 'origin/main...' + r).split()]
    for f in files:
        if not f.endswith(('.md', '.txt', '.json', '.csv', '.yaml', '.yml', '.tsv')): continue
        t = g('show', f'{r}:{f}'); nfiles += 1; texts[(r, f)] = t
        for m in dec_re.finditer(t):
            a, d = float(m.group(1)), float(m.group(2))
            if 0 <= a < 360 and -90 <= d <= 90: pts.append((a, d, r, f))
        for m in sex_re.finditer(t):
            h, mi, s, dd, dm, ds = m.groups(); sg = -1 if dd.startswith('-') else 1
            pts.append((15 * (int(h) + int(mi) / 60 + float(s) / 3600), sg * (abs(int(dd)) + int(dm) / 60 + float(ds) / 3600), r, f))
P = np.array([(a, d) for a, d, *_ in pts])
R = json.load(open(RES)); objs = [(k.get('png') and (k['png'][0] if isinstance(k['png'], list) else k['png']), k['ra'], k['dec'], k['typ']) for k in R['kandidaten']]
objs += [(v['name'], v['ra'], v['dec'], 'verworfen') for v in R['verworfen'] if 'ra' in v]
lines = [f"Skydex {g('rev-parse', 'origin/main').strip()} ({g('log', '-1', '--format=%cd', 'origin/main').strip()}), refs: {len(refs)} (main + {len(refs)-1} PR-Koepfe), Dateien {nfiles}, Koordinatenpaare {len(pts)}"]
for name, ra, de, typ in objs:
    nm = re.sub(r'.*/(?:vn_|drop_)?|\.png$', '', str(name))
    d = np.hypot((P[:, 0] - ra) * np.cos(np.radians(de)), P[:, 1] - de) * 3600
    hit = sorted({(round(float(d[i]), 1), pts[i][2], pts[i][3]) for i in np.where(d < 30)[0]})
    ids = sorted({k for k, t in texts.items() if re.search(rf'\b{re.escape(nm)}\b', t)})
    lines.append(f"{nm:10s} {ra:.5f} {de:+.5f}  <30\": {hit[:5] if hit else 'keine'}  ID: {ids[:3] if ids else 'keine'}")
open(OUT, 'w').write('\n'.join(lines) + '\n'); print('\n'.join(lines))
