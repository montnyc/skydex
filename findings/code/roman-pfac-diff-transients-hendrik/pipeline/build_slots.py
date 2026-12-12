"""Build generic difference slots from cal-file headers.
usage: build_slots.py hdr.json out_slots.json mode [filters] [maxmem]
mode: 1084       all filters of 1084, target = every member, refs |dt|>3 d
      x1096      F184: anchors on 1096 footprint; targets = 1096 files, refs = 1042 files (|dt|>3 d);
                 control = 1096 28.11. vs 1096 29.11.
      1043       like 1084 (files from visit_hdr-like json)
Greedy set cover on a 15" sky grid: points covered by >=2 epochs (|dt|>3 d) must lie in >=1 anchor.
Members per anchor: overlapping files, at most KEP per (epoch day) chosen by overlap, at most maxmem in total.
Epoch = day cluster (gap > 1 d)."""
import sys, json, re, collections
import numpy as np
from datetime import datetime
from matplotlib.path import Path

H = json.load(open(sys.argv[1])); OUT = sys.argv[2]; MODE = sys.argv[3]
FILTS = sys.argv[4].split(',') if len(sys.argv) > 4 and sys.argv[4] != 'all' else None
MAXMEM = int(sys.argv[5]) if len(sys.argv) > 5 else 12
KEP = 3
T0 = datetime(2026, 9, 1)
for h in H:
    h['prog'] = h['key'].split('/')[2]
    h['t'] = (datetime.fromisoformat(h['start']) - T0).total_seconds() / 86400
    h['det'] = int(re.search(r'_wfi(\d\d)_', h['key']).group(1))
    h['visit'] = re.search(r'/r(\d+)_', h['key']).group(1)
    h['expn'] = int(re.search(r'_(\d{4})_wfi', h['key']).group(1))
    # identity of the detector pixel position on the sky (same pointing+PA+det => same pixels)
    h['pix'] = f"{h['ra_v1']:.4f}_{h['dec_v1']:.4f}_{h['pa']:.1f}_{h['det']}"
H = [h for h in H if len(h['poly']) == 8 and h['start']]
if FILTS: H = [h for h in H if h['filt'] in FILTS]
if MODE == 'x1096': H = [h for h in H if h['prog'] in ('1042', '1096')]
# epoch per program: day clusters
for p in {h['prog'] for h in H}:
    S = sorted([h for h in H if h['prog'] == p], key=lambda h: h['t'])
    last = None
    for h in S:
        if last is None or h['t'] - last > 1.0: cur = f"{p}_{h['start'][5:10]}"
        h['ep'] = cur; last = h['t']
dec0 = np.mean([h['poly'][1] for h in H]); ra0 = np.mean([h['poly'][0] for h in H])
def xy(ra, dec): return np.c_[(np.asarray(ra) - ra0) * np.cos(np.radians(dec0)) * 3600, (np.asarray(dec) - dec0) * 3600]
for h in H:
    P = xy(h['poly'][0::2], h['poly'][1::2]); h['path'] = Path(P); h['ctr'] = P.mean(0)

slots = []
for filt in sorted({h['filt'] for h in H}):
    F = [h for h in H if h['filt'] == filt]
    if MODE == 'x1096':
        tgt_set = [h for h in F if h['prog'] == '1096']; ref_set = [h for h in F if h['prog'] == '1042']
    else:
        tgt_set = F; ref_set = F
    allP = np.vstack([h['path'].vertices for h in F]); lo = allP.min(0); hi = allP.max(0)
    gx, gy = np.meshgrid(np.arange(lo[0], hi[0], 15.0), np.arange(lo[1], hi[1], 15.0)); G = np.c_[gx.ravel(), gy.ravel()]
    inT = np.zeros((len(F), len(G)), bool)
    for i, h in enumerate(F):
        near = np.hypot(*(G - h['ctr']).T) < 600
        inT[i, near] = h['path'].contains_points(G[near])
    tmask = np.array([(h['prog'] == '1096') if MODE == 'x1096' else True for h in F])
    rmask = np.array([(h['prog'] == '1042') if MODE == 'x1096' else True for h in F])
    tt = np.array([h['t'] for h in F])
    # grid points needing coverage: some target file and some ref file with |dt|>3 d
    # need: max over (target, ref) pairs covering the point of |dt| > 3  <=>  max_t(target) - min_t(ref) > 3 or max_t(ref) - min_t(target) > 3
    big = 1e9
    tmax = np.where(inT & tmask[:, None], tt[:, None], -big).max(0); tmin = np.where(inT & tmask[:, None], tt[:, None], big).min(0)
    rmax_ = np.where(inT & rmask[:, None], tt[:, None], -big).max(0); rmin = np.where(inT & rmask[:, None], tt[:, None], big).min(0)
    need = ((tmax - rmin) > 3) | ((rmax_ - tmin) > 3)
    need &= (tmax > -big) & (rmax_ > -big)
    cov = np.zeros(len(G), bool)
    anchors = []
    import heapq
    pts = {i: np.nonzero(inT[i] & need)[0] for i in range(len(F)) if tmask[i]}
    hq = [(-len(p), i) for i, p in pts.items()]; heapq.heapify(hq)
    while hq:
        g, i = heapq.heappop(hq)
        cur = int((~cov[pts[i]]).sum())
        if cur < 3: continue
        if hq and cur < -hq[0][0]:
            heapq.heappush(hq, (-cur, i)); continue
        anchors.append(i); cov[pts[i]] = True
    print(filt, len(F), 'files;', need.sum(), 'grid pts need;', len(anchors), 'anchors; uncovered', (need & ~cov).sum())
    for a in anchors:
        Aidx = np.nonzero(inT[a])[0]
        ov = inT[:, Aidx].sum(1) / max(len(Aidx), 1)
        idx = [i for i in np.argsort(-ov) if ov[i] > 0.05]
        byep = collections.defaultdict(list)
        for i in idx:
            # prefer distinct pixel identities (different pointing/detector) within an epoch
            byep[F[i]['ep']].append(i)
        mem = [a]
        for e, l in byep.items():
            seen = set(); pick = []
            for i in l:
                if F[i]['pix'] in seen and len(l) > KEP: continue
                seen.add(F[i]['pix']); pick.append(i)
            for i in pick[:(5 if (MODE == 'x1096' and e.startswith('1096')) else KEP)]:
                if i != a and len(mem) < 4 * MAXMEM: mem.append(i)
        # trim to MAXMEM keeping epoch diversity (round robin over epochs)
        if len(mem) > MAXMEM:
            rr = collections.defaultdict(list)
            for i in mem[1:]: rr[F[i]['ep']].append(i)
            out = [a]; k = 0
            while len(out) < MAXMEM:
                added = False
                for e in sorted(rr, key=lambda e: abs(F[rr[e][0]]['t'] - F[a]['t']), reverse=True):
                    if k < len(rr[e]) and len(out) < MAXMEM: out.append(rr[e][k]); added = True
                k += 1
                if not added: break
            mem = out
        M = [F[i] for i in mem]
        tasks = []
        MAXSCI = int(__import__('os').environ.get('MAXSCI', 6 if MODE == 'x1096' else 5))
        done_ep = collections.Counter()
        # targets ordered by overlap with the anchor; at most one per epoch first, then fill up to MAXSCI
        order = sorted(range(len(M)), key=lambda ii: -ov[mem[ii]])
        for rnd in (0, 1):
            for ii in order:
                m = M[ii]
                if not tmask[mem[ii]] or any(t[1] == ii for t in tasks) or len(tasks) >= MAXSCI: continue
                if rnd == 0 and done_ep[m['ep']] >= 1 and MODE != 'x1096': continue
                refs = [jj for jj, r in enumerate(M) if rmask[mem[jj]] and abs(r['t'] - m['t']) > 3]
                if refs: tasks.append(('sci', ii, refs)); done_ep[m['ep']] += 1
        # control: same program, same day cluster, other visit (>= 20 min), at most 2 per slot
        nctl = 0
        for ii, m in enumerate(M):
            if not tmask[mem[ii]] or nctl >= (3 if MODE == 'x1096' else 2): continue
            refs = [jj for jj, r in enumerate(M) if jj != ii and tmask[mem[jj]] and r['ep'] == m['ep'] and abs(r['t'] - m['t']) > 0.014 and r['visit'] != m['visit']]
            if MODE == 'x1096':
                refs = [jj for jj in refs if M[jj]['start'][:10] != m['start'][:10]]
            if refs: tasks.append(('ctl', ii, refs)); nctl += 1
        if not any(t[0] == 'sci' for t in tasks): continue
        name = f"{MODE}_{filt}_{F[a]['visit'][-9:]}_{F[a]['expn']}_d{F[a]['det']:02d}_{len(slots):03d}"
        slots.append(dict(name=name, filt=filt, anchor=F[a]['key'],
                          members=[dict(key=m['key'], t=m['t'], ep=m['ep'], prog=m['prog'], pix=m['pix'], start=m['start']) for m in M],
                          tasks=tasks))
# artificial sources: fixed sky positions per epoch (180" wide bands covering 1/8 of the area), 8000 per deg^2,
# injected into every target exposure of that epoch that covers them (so they can pass the >=2-exposure test)
rng = np.random.default_rng(12345)
allpoly = np.vstack([h['path'].vertices for h in H]); lo = allpoly.min(0); hi = allpoly.max(0)
area = (hi[0] - lo[0]) * (hi[1] - lo[1]) / 3600 ** 2
fakes = []; fid = 0
for ep in sorted({h['ep'] for h in H}):
    n = int(8000 * area)
    X = rng.uniform(lo[0], hi[0], n); Y = rng.uniform(lo[1], hi[1], n); mag = rng.uniform(20.5, 26.5, n)
    keep = (np.floor((X - lo[0]) / 180.0) % 8) == 0
    for x_, y_, m_ in zip(X[keep], Y[keep], mag[keep]):
        fakes.append(dict(fid=fid, ep=ep, ra=float(ra0 + x_ / 3600 / np.cos(np.radians(dec0))), dec=float(dec0 + y_ / 3600), mag=float(m_), X=float(x_), Y=float(y_))); fid += 1
FX = np.array([[f['X'], f['Y']] for f in fakes]) if fakes else np.zeros((0, 2))
pathby = {h['key']: h['path'] for h in H}
for s in slots:
    eps = {m['ep'] for m in s['members']}
    inn = pathby[s['anchor']].contains_points(FX) if len(FX) else []
    s['fakes'] = [{k: fakes[i][k] for k in ('fid', 'ep', 'ra', 'dec', 'mag')} for i in np.nonzero(inn)[0] if fakes[i]['ep'] in eps]
    s['inj'] = bool(s['fakes'])
json.dump(fakes, open(OUT.replace('.json', '_fakes.json'), 'w'))
print('fakes', len(fakes), 'slots with fakes', sum(s['inj'] for s in slots))
json.dump(slots, open(OUT, 'w'))
print(len(slots), 'slots;', sum(len(s['members']) for s in slots), 'member loads;', sum(len(s['tasks']) for s in slots), 'tasks')
