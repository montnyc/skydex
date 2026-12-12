"""Abgleich bekannter Objekte je Kandidat (Datum wird vermerkt):
ExoFOP-Zielseite (TOI, CTOI, bestaetigte Planeten, K2-Kampagne, Kontamination), TOI-/CTOI-Liste per Position (60"),
NASA Exoplanet Archive pscomppars per Position (60"), Gaia DR3 (RUWE, NSS, Variabilitaet, EB-Tabelle), Skydex findings/ (TIC, Gaia-ID, Position 60").
Aufruf: python known.py <tics_json> <cats-dir> <skydex-dir> <out.json>"""
import sys, json, glob, re, datetime, numpy as np, pandas as pd, requests
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import vet as V
tics, catd, skd, outf = sys.argv[1:5]
tics = json.load(open(tics))
toi = pd.read_csv(f'{catd}/toi.csv'); ctoi = pd.read_csv(f'{catd}/ctoi.csv'); nea = pd.read_csv(f'{catd}/nea.csv')
def hms(s):
    try:
        from astropy.coordinates import SkyCoord; import astropy.units as u
        return SkyCoord(s, unit=(u.hourangle, u.deg))
    except Exception: return None
from astropy.coordinates import SkyCoord; import astropy.units as u
tc = SkyCoord(toi.RA.values, toi.Dec.values, unit=(u.hourangle, u.deg))
cc = SkyCoord(ctoi.RA.values * u.deg, ctoi.Dec.values * u.deg)
nc = SkyCoord(nea.ra.values * u.deg, nea.dec.values * u.deg)
sky = {f: open(f, errors='replace').read() for f in glob.glob(f'{skd}/findings/*.md')}
skycoords = []
for f, txt in sky.items():
    for m in re.finditer(r'(?<![\d.])(\d{1,3}\.\d{3,})[,\s°]+\s*([+-]?\d{1,2}\.\d{3,})', txt):
        try:
            a_, b_ = float(m.group(1)), float(m.group(2))
            if 0 <= a_ < 360 and -90 <= b_ <= 90: skycoords.append((f, a_, b_))
        except Exception: pass
skc = SkyCoord([a for _, a, _ in skycoords] * u.deg, [b for _, _, b in skycoords] * u.deg) if skycoords else None
out = []
for t in tics:
    r = dict(tic=t, datum=datetime.date.today().isoformat())
    try:
        j = requests.get(f'https://exofop.ipac.caltech.edu/tess/target.php?id={t}&json', timeout=60).json()
        b = j['basic_info']; c = j['coordinates']
        r.update(exofop_tois=j['tois'], exofop_ctois=j['ctois'], exofop_planeten=b.get('confirmed_planets'),
                 k2=b.get('k2_campaign'), kontamination=b.get('tic_contamination_ratio'), namen=b.get('star_names'),
                 ra=float(c['ra']), dec=float(c['dec']), exofop_beobachtungen=dict(
                     imaging=len(j['imaging']), spektren=len(j['spectroscopy']), zeitreihen=len(j['time_series']), dateien=len(j['files'])))
    except Exception as e:
        r['exofop'] = 'Abfrage fehlgeschlagen: ' + repr(e)[:80]; continue
    p = SkyCoord(r['ra'] * u.deg, r['dec'] * u.deg)
    r['toi_60as'] = toi.TOI[(tc.separation(p).arcsec < 60)].tolist()
    r['ctoi_60as'] = ctoi.CTOI[(cc.separation(p).arcsec < 60)].tolist()
    r['nea_60as'] = nea.pl_name[(nc.separation(p).arcsec < 60)].tolist()
    gid = re.search(r'Gaia DR3 (\d+)', r.get('namen') or '')
    hits = [f.split('/')[-1] for f, txt in sky.items() if re.search(rf'\b{t}\b', txt) or (gid and gid.group(1) in txt)]
    if skc is not None:
        hits += sorted({skycoords[i][0].split('/')[-1] for i in np.where(skc.separation(p).arcsec < 60)[0]})
    r['skydex'] = sorted(set(hits))
    try:
        G = V.gaia_cone(r['ra'], r['dec'], 5)
        if G:
            g = G[0]; r['gaia'] = dict(source_id=g['source_id'], G=g['g'], ruwe=g['ruwe'], nss=g['non_single_star'], var=g['phot_variable_flag'],
                                     plx=g['parallax'], bp_rp=g['bp_rp'], **V.gaia_extra(g['source_id']))
    except Exception as e:
        r['gaia'] = 'Abfrage fehlgeschlagen'
    out.append(r); print(json.dumps(r, default=str)[:300], flush=True)
json.dump(out, open(outf, 'w'), indent=1, default=str)
