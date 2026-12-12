"""Auswertung der Hauptsuche: Filter, gemeinsame Systematik, Abgleich bekannter Objekte,
Nullkontrolle, Injektions-Wiederfindung, TOI-Recall. Ein Skript erzeugt alle Zahlen.
Aufruf: python analyze.py <main.jsonl> <toi_recall.jsonl> <cats-dir> <outdir>"""
import sys, json, numpy as np, pandas as pd, collections

mainf, recf, catd, outd = sys.argv[1:5]
SNR_T = 8.0
BADQ = 1 | 2 | 4 | 8 | 16 | 32 | 128   # Lage-/Safe-Mode/Grobausrichtung/Erdlicht/Argabrightening/Momentum-Dump/manuell


def passes(e):
    """automatische Kriterien fuer ein Einzelereignis; liefert Liste der Verstoesse"""
    bad = []
    if e['snr'] < SNR_T: bad.append('snr')
    if e['depth'] > 0.05: bad.append('zu tief')
    if e['nin'] < 2: bad.append('zu wenig Punkte')
    if e['frac_below'] < 0.75: bad.append('Form')
    if e['edge_d'] < 0.25: bad.append('Segmentrand')
    if e['qflags'] & BADQ: bad.append('Flag/Momentum-Dump')
    if e.get('bkg_z') is not None and abs(e['bkg_z']) > 5: bad.append('Hintergrund')
    return bad


rows, nulls, inj, nlc, errs = [], [], [], 0, collections.Counter()
for l in open(mainf):
    r = json.loads(l)
    if 'ev' not in r:
        errs['uebersprungen (T/Radius/logg)' if r.get('skip') else r.get('err', '?')[:30]] += 1; continue
    nlc += 1
    nulls.append(r['null'])
    if 'inj' in r: inj.append(dict(r['inj'], sig_ppm=r['sig_ppm'], tmag=r['tmag']))
    ev = r['ev']
    for i, e in enumerate(ev):
        rows.append(dict(tic=r['tic'], sector=r['sector'], cam=r['cam'], ccd=r['ccd'], tmag=r['tmag'], ra=r['ra'],
                         dec=r['dec'], rad=r['rad'], teff=r['teff'], logg=r['logg'], sig_ppm=r['sig_ppm'], rank=i,
                         snr2=ev[1]['snr'] if len(ev) > 1 else 0, null=r['null'], key=r['key'], **e))
E = pd.DataFrame(rows)
nulls = np.array(nulls)
out = dict(n_lichtkurven=nlc, fehler=dict(errs), n_sterne=int(E.tic.nunique()))

# --- gemeinsame Systematik: Haeufung von Ereignissen (SNR>=6, Rang 0) zur selben Zeit auf derselben Kamera
B = E[(E['rank'] == 0) & (E.snr >= 6)].copy()
B['bin'] = np.floor(B.t0 / 0.25).astype(int)
cnt = B.groupby(['sector', 'cam', 'bin']).tic.nunique()
tot = B.groupby(['sector', 'cam']).tic.nunique()
nbins = B.groupby(['sector', 'cam']).bin.agg(lambda x: x.max() - x.min() + 1)
exp = (tot / nbins).reindex(cnt.index.droplevel(2)).values
sysbins = set(cnt.index[(cnt.values >= np.maximum(4, 4 * exp))])
out['systematik_bins'] = len(sysbins)
E['sys'] = [(s, c, int(np.floor(t / 0.25))) in sysbins or (s, c, int(np.floor(t / 0.25)) - 1) in sysbins
            or (s, c, int(np.floor(t / 0.25)) + 1) in sysbins for s, c, t in zip(E.sector, E.cam, E.t0)]

E['verstoss'] = [passes(e) for e in E.to_dict('records')]
E['ok'] = np.array([len(v) == 0 for v in E.verstoss]) & ~E.sys.values
# mehrere aehnliche Ereignisse im selben Sektor -> periodisch (kein Einzeltransit)
E['periodisch'] = (E.snr2 >= 0.6 * E.snr) & (E['rank'] == 0)

# --- Nullkontrolle (gleiche SNR-Schwelle, invertierte Lichtkurve)
first = E[E['rank'] == 0]
out['nullkontrolle'] = {str(t): dict(dips=int((first.snr >= t).sum()), aufhellungen_invertiert=int((nulls >= t).sum()))
                        for t in [7, 8, 10, 15]}
out['nach_filtern_rang0'] = int(first.ok.sum())

# --- Injektion
I = pd.DataFrame(inj) if inj else pd.DataFrame(columns=['rec_snr', 'depth', 'tmag'])
I['rec'] = I.rec_snr.astype(float) >= SNR_T
inj_tab = []
for lo, hi in [(3e-4, 1e-3), (1e-3, 2e-3), (2e-3, 4e-3), (4e-3, 1e-2), (1e-2, 2e-2)]:
    for tlo, thi in [(10, 12), (12, 13.5)]:
        m = (I.depth >= lo) & (I.depth < hi) & (I.tmag >= tlo) & (I.tmag < thi)
        inj_tab.append(dict(tiefe_ppm=f'{lo*1e6:.0f}-{hi*1e6:.0f}', tmag=f'{tlo}-{thi}', n=int(m.sum()),
                            wiedergefunden=round(float(I.rec[m].mean()), 3) if m.sum() else None))
out['injektion'] = dict(n=len(I), tabelle=inj_tab)

# --- TOI-Recall (gleiche Kette; ein Sektor-Transit zaehlt als gefunden, wenn unter Top-3 mit SNR>=Schwelle
#     und alle automatischen Kriterien erfuellt)
R = [json.loads(l) for l in open(recf)]
rec_tab = []
for lo, hi in [(7.5, 10), (10, 20), (20, 1e9)]:
    Y = [r for r in R if lo <= r['exp_snr'] < hi and r['disp'] not in ('FP', 'FA')]
    h_raw = [r for r in Y if r['hit'] and r['hit']['snr'] >= SNR_T]
    h_flt = [r for r in h_raw if not passes(r['hit']) or passes(r['hit']) == ['zu tief']]
    rec_tab.append(dict(erwartetes_snr=f'{lo}-{hi if hi < 1e8 else "inf"}', n=len(Y),
                        recall_roh=round(len(h_raw) / max(1, len(Y)), 3), recall_nach_filtern=round(len(h_flt) / max(1, len(Y)), 3)))
out['toi_recall'] = rec_tab

# --- bekannte Objekte
toi = pd.read_csv(f'{catd}/toi.csv'); ctoi = pd.read_csv(f'{catd}/ctoi.csv'); nea = pd.read_csv(f'{catd}/nea.csv')
nea_tic = set(pd.to_numeric(nea.tic_id.str.replace('TIC ', ''), errors='coerce').dropna().astype(int))
E['bekannt'] = ''
E.loc[E.tic.isin(set(toi['TIC ID'])), 'bekannt'] += 'TOI '
E.loc[E.tic.isin(set(ctoi['TIC ID'])), 'bekannt'] += 'CTOI '
E.loc[E.tic.isin(nea_tic), 'bekannt'] += 'NEA '

# --- Kandidatenliste: gefilterte Ereignisse, nicht periodisch im Sektor
C = E[E.ok & ~E.periodisch & (E['rank'] == 0) & (E.sig_ppm > 100)].copy()
# zweite Systematikstufe: Haeufung der *gefilterten* Ereignisse in 0,5-d-Bins je Sektor (alle Kameras)
C['bin2'] = np.floor(C.t0 / 0.5).astype(int)
hc = C.groupby(['sector', 'bin2']).tic.transform('count')
med = C.groupby('sector').bin2.transform(lambda b: max(1.0, np.median(b.value_counts().values)))
C['sys2'] = hc > np.maximum(3, 3 * med)
out['systematik2_entfernt'] = int(C.sys2.sum())
C = C[~C.sys2]
# Sternebene: in wie vielen Sektoren hat der Stern ein gutes Ereignis; wie viele Sektoren insgesamt
nsec = E.groupby('tic').sector.nunique()
C['n_sek_stern'] = C.tic.map(nsec)
C['n_sek_mit_ev'] = C.tic.map(C.groupby('tic').sector.nunique())
# rauschende/variable Sterne: viele Sektoren mit starkem Rang-0-Ereignis (auch ungefiltert)
strong = first[first.snr >= SNR_T].groupby('tic').sector.nunique()
C['n_sek_stark'] = C.tic.map(strong).fillna(0)
out['kandidaten_ereignisse'] = len(C); out['kandidaten_sterne'] = int(C.tic.nunique())
C.to_csv(f'{outd}/ereignisse_gefiltert.csv', index=False)
E[(E['rank'] == 0) & (E.snr >= SNR_T)].to_csv(f'{outd}/ereignisse_snr8.csv', index=False)
json.dump(out, open(f'{outd}/zahlen.json', 'w'), indent=1, ensure_ascii=False)
print(json.dumps(out, indent=1, ensure_ascii=False))
