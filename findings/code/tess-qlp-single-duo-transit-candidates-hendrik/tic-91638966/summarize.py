"""Zusammenfassung der Nachprüfung (vet_batch-JSONs) -> Tabelle mit automatischen Kennzahlen.

Aufruf: python3 summarize.py VETDIR CANDS.parquet OUT.csv
"""
import os, sys, json, glob
import numpy as np, pandas as pd

VET, CANDS, OUT = sys.argv[1:4]
C = pd.read_parquet(CANDS)
rows = []
for f in glob.glob(os.path.join(VET, '*.json')):
    r = json.load(open(f))
    tic = r['tic']
    g = C[C.tic == tic]
    evs = r['ev']
    dep0 = float(np.median([e['depth'] for e in evs]))
    dur0 = float(np.median([e['dur'] for e in evs]))
    # Bestätigung durch andere Pipelines je Ereignis
    conf = []
    cov = []
    for e in evs:
        cov.append(len(set(k.split(':')[0] for k, m in e['meas'].items() if m is not None and not k.startswith('QLP'))))
        ps = set()
        for k, m in e['meas'].items():
            p = k.split(':')[0]
            if p == 'QLP' or m is None or not np.isfinite(m.get('snr', np.nan)):
                continue
            if m['snr'] >= 4 and 0.4 < m['depth'] / e['depth'] < 2.5:
                ps.add(p)
        conf.append(sorted(ps))
    # weitere konsistente Ereignisse (andere Zeiten) in allen Pipelines/Sektoren
    oth = []
    for o in r['other']:
        if o['snr'] < 7 or o['dedge'] < 0.3:
            continue
        if o['depth_drop1'] < 0.6 * o['depth'] or o['nhalf'] < 3:
            continue
        if 0.5 < o['depth'] / dep0 < 2.0 and 0.4 < o['dur'] / dur0 < 2.5:
            oth.append((round(o['tc'], 2), o['pipe'], o['sector'], round(o['depth'] * 1e3, 2), round(o['snr'], 1)))
    # gleiche Zeit in verschiedenen Pipelines zusammenfassen
    ot = sorted(oth)
    uniq = []
    for x in ot:
        if not uniq or abs(x[0] - uniq[-1][0][0]) > 0.3:
            uniq.append([x])
        else:
            uniq[-1].append(x)
    # nur Ereignisse, die in >= 2 Pipelines auftauchen oder SNR >= 10 haben
    # TGLC allein zeigt sektorweite Systematiken (z. B. S1 BTJD 1349,2) -> nicht allein werten
    uniq2 = [u for u in uniq if len(set(x[1] for x in u)) >= 2 or
             any(x[1] in ('QLP', 'TESS-SPOC', 'SPOC-2min') and x[4] >= 10 for x in u)]
    pix = r.get('pix', [])
    poff = max([p['offset_target_px'] for p in pix if np.isfinite(p['offset_target_px'])], default=np.nan)
    pmax = max([p['max_pix_dist'] for p in pix], default=np.nan)
    k = r.get('known') or dict(toi=[], toi_nachbar=[], ctoi=[], ctoi_nachbar=[], nea=[], pht=False, tess_eb=False)
    st = r['star']
    gaia = r.get('gaia') or {}
    nbr = [n for n in (gaia.get('neighbours') or []) if n['dG'] < 3 and n['sep'] < 42]
    rows.append(dict(
        tic=tic, typ=g.typ.iloc[0] if len(g) else '?', n_ev=len(evs),
        tcs=';'.join('%.3f' % e['tc'] for e in evs), sectors=';'.join(str(e['sector']) for e in evs),
        depth_ppt=dep0 * 1e3, dur_h=dur0 * 24, snr=max(e['snr'] for e in evs),
        rp_re=np.sqrt(max(dep0, 0)) * st['rad'] * 109.08, rad=st['rad'], Tmag=st['Tmag'], Teff=st['Teff'],
        ra=st['ra'], dec=st['dec'],
        conf_pipes='|'.join(','.join(c) for c in conf), n_conf_min=min(len(c) for c in conf), n_cov_min=min(cov),
        n_other=len(uniq2), other=str([u[0] for u in uniq2][:6]),
        pix_off=poff, pix_maxdist=pmax, n_sectors_all=len(set(s for p, s in r['pipes'])),
        toi=str([x['toi'] for x in k['toi']]), toi_nb=str([x['toi'] for x in k['toi_nachbar']]),
        ctoi=str([x['ctoi'] for x in k['ctoi']]), ctoi_nb=str([x['ctoi'] for x in k['ctoi_nachbar']]),
        nea=str(k['nea']), pht=k['pht'], tess_eb=k['tess_eb'],
        vsx=str([(v['name'], v['type'], v['r']) for v in (r.get('vsx') or [])][:3]),
        gaia_ruwe=gaia.get('ruwe'), gaia_nss=gaia.get('nss'), gaia_eb=gaia.get('gaia_eb'),
        gaia_orbit=str([o.get('nss_solution_type') for o in gaia.get('gaia_nss_orbit', [])]),
        skydex=str([h['id'] for h in r.get('skydex', [])]),
        bright_nb=str([(n['sep'], n['dG']) for n in nbr]),
    ))
S = pd.DataFrame(rows).sort_values('snr', ascending=False)
S.to_csv(OUT, index=False)
print(len(S), 'Sterne')
