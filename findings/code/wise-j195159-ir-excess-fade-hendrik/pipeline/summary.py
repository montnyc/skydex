# Alle Zahlen für STATUS.md/result.json aus den Feld-Ergebnissen
import pickle, glob, json, numpy as np, pandas as pd
F = {l.split()[0]: l.split() for l in open('fields.txt')}
K = {l.split()[0]: l.split() for l in open('known.txt')}
fl = json.load(open('fields.json'))
S = dict(felder=[], injektion=None, null=None)
inj = []; nperm = []; nshift = []; nsrc = 0; nuse = 0; area = 0; ncand = 0
for f in sorted(glob.glob('res/*.pkl')):
    n = f.split('/')[-1][:-4]
    if n not in F: continue
    r = pickle.load(open(f, 'rb'))
    rad = float(F[n][3]); a = np.pi*rad**2
    S['felder'].append(dict(name=n, ra=float(F[n][1]), dec=float(F[n][2]), radius_deg=rad, quellen=int(r['npos']),
                            auswertbar=int(r['nuse']), besuche=int(r['nv']), kand=int(len(r['sc'])), auft=int(len(r['ap'])),
                            mjd_letzter=float(np.max(r['mjdvis']))))
    nsrc += r['npos']; nuse += r['nuse']; area += a; ncand += len(r['sc'])+len(r['ap'])
    nperm += r['null_perm']; nshift += r['null_shift']
    if len(r['inj']): inj.append(r['inj'].assign(field=n))
inj = pd.concat(inj)
inj['w1bin'] = pd.cut(inj.w1, [8, 12, 13, 14, 15, 15.5, 16, 17])
tab = inj.groupby(['kind', 'amp']).found.agg(['mean', 'size']).reset_index()
tab2 = inj[inj.amp >= 0.5].groupby(['kind', 'w1bin']).found.agg(['mean', 'size']).reset_index()
S['summe'] = dict(felder=len(S['felder']), flaeche_deg2=round(area, 2), quellen=int(nsrc), auswertbar_W1W2=int(nuse),
                  rohkandidaten=int(ncand),
                  null_permutation_je_lauf=round(float(np.sum(nperm))/3, 2), null_bandverschiebung_je_lauf=round(float(np.sum(nshift))/3, 2))
S['injektion_amp'] = tab.round(3).to_dict('records')
S['injektion_mag_ampge0.5'] = [dict(kind=r.kind, w1=str(r.w1bin), anteil=round(r['mean'], 3), n=int(r['size'])) for _, r in tab2.iterrows()]
# Positivkontrollen
pk = []
import sys; sys.path.insert(0, 'code'); import xmatch as X
for n, v in K.items():
    try: r = pickle.load(open(f'res/{n}.pkl', 'rb'))
    except Exception: continue
    name = v[4]
    L = pd.read_csv('ext/wtp.csv') if name.startswith('WTP') else pd.read_csv('ext/mirong.csv')
    if name.startswith('MIRONG'): L['name'] = 'MIRONG_'+L.name.str.strip()
    t = L[L.name == name].iloc[0]
    s = X.sep(t.ra, t.dec, r['pos'].ra.values, r['pos'].dec.values); j = int(np.argmin(s))
    w1 = float(np.nanmedian(r['lc']['m1'][j])) if s[j] < 3 else None
    nvalid = int(np.isfinite(r['lc']['m1'][j]).sum()) if s[j] < 3 else 0
    found = bool(s[j] < 3 and j in set(r['sc'].i))
    pk.append(dict(feld=n, objekt=name, abstand_as=round(float(s[j]), 2), w1=w1, gueltige_besuche_w1=nvalid, gefunden=found,
                   kandidaten_im_feld=int(len(r['sc']))))
S['positivkontrolle'] = pk
json.dump(S, open('summary.json', 'w'), indent=1, default=str)
print(json.dumps(S['summe'], indent=1)); print(tab.to_string()); print(tab2.to_string()); print(pd.DataFrame(pk).to_string())
