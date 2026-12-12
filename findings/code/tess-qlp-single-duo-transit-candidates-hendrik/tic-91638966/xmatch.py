"""Abgleich mit bekannten Objekten.
 - ExoFOP TOI und CTOI (TIC-ID und Position < 42", d. h. 2 TESS-Pixel)
 - NASA Exoplanet Archive (pscomppars, tic_id)
 - Planet Hunters TESS: Eisner et al. 2021 (arXiv 2011.13944, Tabelle) + CTOIs der PHT-Gruppe (Nutzer eisner / Notiz 'PHT')
 - TESS-EB-Katalog (Prša et al. 2022, VizieR J/ApJS/258/16)
 - VSX (VizieR B/vsx, Kegel 60")
 - Gaia DR3: Nachbarn < 42", RUWE, non_single_star, NSS-Bahnen, vari_eclipsing_binary
"""
import os, io, time
import numpy as np, pandas as pd, requests

CAT = os.environ.get('STCAT', './cat')
VIZ = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
GAIA = 'https://gea.esac.esa.int/tap-server/tap/sync'

_toi = pd.read_csv(os.path.join(CAT, 'toi.csv'))
_ctoi = pd.read_csv(os.path.join(CAT, 'ctoi.csv'))
_nea = pd.read_csv(os.path.join(CAT, 'nea.csv'))
_nea['tic'] = pd.to_numeric(_nea.tic_id.astype(str).str.replace('TIC ', ''), errors='coerce')
_eb = pd.read_csv(os.path.join(CAT, 'tessebs.tsv'), sep='\t', comment='#', skiprows=[0]).iloc[2:] if False else None
try:
    _ebl = [l.split('\t') for l in open(os.path.join(CAT, 'tessebs.tsv')) if l.strip() and not l.startswith('#')]
    _ebtic = set(int(x[0]) for x in _ebl[2:] if x[0].strip().isdigit())
except Exception:
    _ebtic = set()
_pht2 = set(int(l) for l in open(os.path.join(CAT, 'pht2_tics.txt')) if l.strip())
_phtc = _ctoi[(_ctoi.User == 'eisner') | _ctoi.Notes.astype(str).str.contains('PHT')]


def _radec_toi(df, rcol='RA', dcol='Dec'):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    ra, de = df[rcol].values, df[dcol].values
    if isinstance(ra[0], str):
        c = SkyCoord(ra, de, unit=(u.hourangle, u.deg))
    else:
        c = SkyCoord(ra, de, unit='deg')
    return c


_toic = _radec_toi(_toi)
_ctoic = _radec_toi(_ctoi)


def known(tic, ra, dec):
    from astropy.coordinates import SkyCoord
    c = SkyCoord(ra, dec, unit='deg')
    out = {}
    t = _toi[_toi['TIC ID'] == tic]
    out['toi'] = [dict(toi=float(r['TOI']), disp=str(r['TFOPWG Disposition']), P=float(r['Period (days)']),
                       depth_ppm=float(r['Depth (ppm)'])) for _, r in t.iterrows()]
    sep = c.separation(_toic).arcsec
    m = (sep < 42) & (_toi['TIC ID'].values != tic)
    out['toi_nachbar'] = [dict(toi=float(_toi.iloc[i]['TOI']), tic=int(_toi.iloc[i]['TIC ID']), sep=round(float(sep[i]), 1),
                               disp=str(_toi.iloc[i]['TFOPWG Disposition'])) for i in np.where(m)[0]]
    ct = _ctoi[_ctoi['TIC ID'] == tic]
    out['ctoi'] = [dict(ctoi=float(r['CTOI']), user=str(r['User']), notes=str(r['Notes'])[:120]) for _, r in ct.iterrows()]
    sep = c.separation(_ctoic).arcsec
    m = (sep < 42) & (_ctoi['TIC ID'].values != tic)
    out['ctoi_nachbar'] = [dict(ctoi=float(_ctoi.iloc[i]['CTOI']), tic=int(_ctoi.iloc[i]['TIC ID']), sep=round(float(sep[i]), 1))
                           for i in np.where(m)[0]]
    out['nea'] = _nea[_nea.tic == tic].pl_name.tolist()
    out['pht'] = bool(tic in _pht2 or tic in set(_phtc['TIC ID']))
    out['tess_eb'] = bool(tic in _ebtic)
    return out


def vsx(ra, dec, r=60):
    for a in range(3):
        try:
            x = requests.get(VIZ, params={'-source': 'B/vsx/vsx', '-c': f'{ra} {dec}', '-c.rs': r,
                                          '-out': 'Name,Type,Period,max,min,_r', '-out.max': 20}, timeout=120).text
            rows = [l.split('\t') for l in x.splitlines() if l and not l.startswith('#')]
            return [dict(name=r_[0].strip(), type=r_[1].strip(), P=r_[2].strip(), r=r_[-1].strip()) for r_ in rows[1:]
                    if not r_[0].startswith('-') and r_[0].strip() and r_[0].strip() != 'Name']
        except Exception:
            time.sleep(5)
    return None


def tap(q):
    for a in range(3):
        try:
            r = requests.post(GAIA, data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q), timeout=180)
            if r.ok:
                return pd.read_csv(io.StringIO(r.text), dtype={'source_id': 'int64'})
        except Exception:
            pass
        time.sleep(5)
    return None


def gaia(ra, dec, r=42):
    q = f"""SELECT source_id, ra, dec, phot_g_mean_mag, ruwe, non_single_star, parallax,
    DISTANCE(POINT({ra},{dec}), POINT(ra,dec))*3600 AS sep
    FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT(ra,dec), CIRCLE({ra},{dec},{r/3600.}))
    ORDER BY phot_g_mean_mag"""
    g = tap(q)
    if g is None or len(g) == 0:
        return dict(neighbours=None)
    g = g.sort_values('sep').reset_index(drop=True)
    tgt = g.iloc[0] if g.sep.iloc[0] < 2 else None
    out = dict(n=len(g))
    if tgt is not None:
        sid = int(g.source_id.values[0])
        out.update(source_id=sid, G=float(tgt.phot_g_mean_mag), ruwe=float(tgt.ruwe) if np.isfinite(tgt.ruwe) else None,
                   nss=int(tgt.non_single_star))
        e = tap(f"SELECT source_id, global_ranking, frequency FROM gaiadr3.vari_eclipsing_binary WHERE source_id={sid}")
        out['gaia_eb'] = bool(e is not None and len(e) > 0)
        o = tap(f"SELECT source_id, nss_solution_type, period FROM gaiadr3.nss_two_body_orbit WHERE source_id={sid}")
        out['gaia_nss_orbit'] = o.to_dict('records') if o is not None and len(o) else []
        nb = g[(g.source_id != sid)]
        out['neighbours'] = [dict(G=round(float(r.phot_g_mean_mag), 2), sep=round(float(r.sep), 1),
                                  dG=round(float(r.phot_g_mean_mag - tgt.phot_g_mean_mag), 2))
                             for _, r in nb.iterrows() if np.isfinite(r.phot_g_mean_mag)][:15]
    return out
