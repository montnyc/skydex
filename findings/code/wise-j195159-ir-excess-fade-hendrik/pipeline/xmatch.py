# Abgleich je Kandidat: SIMBAD (Harvard), Gaia DR3, VarWISE, AllWISE (Nachbarn, 2010-Epochen), MIRONG, WTP
import requests, io, numpy as np, pandas as pd, time

def tap(url, q, tries=3, timeout=180):
    for t in range(tries):
        try:
            r = requests.post(url, data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q), timeout=timeout)
            if r.status_code == 200 and not r.text.lstrip().startswith('<'):
                return pd.read_csv(io.StringIO(r.text))
            err = f'HTTP {r.status_code} {r.text[:200]}'
        except Exception as e:
            err = str(e)
        time.sleep(5)
    raise RuntimeError(err)

SIM = 'https://simbad.cfa.harvard.edu/simbad/sim-tap/sync'
GAIA = 'https://gea.esac.esa.int/tap-server/tap/sync'
IRSA = 'https://irsa.ipac.caltech.edu/TAP/sync'

def cone(ra, dec, r_as, racol='ra', deccol='dec'):
    return f"CONTAINS(POINT('ICRS',{racol},{deccol}),CIRCLE('ICRS',{ra},{dec},{r_as/3600.}))=1"

def sep(ra, dec, r2, d2):
    r2, d2 = np.asarray(r2, float), np.asarray(d2, float)
    return 3600*np.degrees(np.arccos(np.clip(np.sin(np.radians(dec))*np.sin(np.radians(d2)) +
            np.cos(np.radians(dec))*np.cos(np.radians(d2))*np.cos(np.radians(r2-ra)), -1, 1)))

def simbad(ra, dec, r=6):
    q = (f"SELECT b.oid, b.main_id, b.otype, b.ra, b.dec, b.nbref, DISTANCE(POINT('ICRS',b.ra,b.dec),POINT('ICRS',{ra},{dec}))*3600 AS sep "
         f"FROM basic b WHERE {cone(ra, dec, r, 'b.ra', 'b.dec')}")
    d = tap(SIM, q)
    if len(d):
        ids = tap(SIM, f"SELECT oidref, id FROM ident WHERE oidref IN ({','.join(map(str, d.oid))})")
        d['ids'] = [';'.join(ids[ids.oidref == o].id.astype(str)) for o in d.oid]
    return d.sort_values('sep') if len(d) else d

def gaia(ra, dec, r=10):
    q = (f"SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, parallax, parallax_over_error, pmra, pmdec, ruwe, "
         f"phot_variable_flag, classprob_dsc_combmod_quasar AS p_qso, classprob_dsc_combmod_galaxy AS p_gal, "
         f"classprob_dsc_combmod_star AS p_star, "
         f"DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{ra},{dec}))*3600 AS sep FROM gaiadr3.gaia_source WHERE {cone(ra, dec, r)}")
    d = tap(GAIA, q)
    return d.sort_values('sep')

def varwise(ra, dec, r=6):
    out = []
    for t in ('varwisepure', 'varwiseext'):
        d = tap(IRSA, f"SELECT designation, ra, dec, vartype, confidence, w1_amp, w2_amp, period1, simbad_type, blended_source, latent_artifact FROM {t} WHERE {cone(ra, dec, r)}")
        d['table'] = t; out.append(d)
    return pd.concat(out)

def allwise(ra, dec, r=30):
    q = (f"SELECT designation, ra, dec, w1mpro, w2mpro, w3mpro, w4mpro, cc_flags, ext_flg, nb, na, w1sat "
         f"FROM allwise_p3as_psd WHERE {cone(ra, dec, r)}")
    d = tap(IRSA, q); d['sep'] = sep(ra, dec, d.ra, d.dec); return d.sort_values('sep')

def bright(ra, dec, r=240, lim=8.0):
    q = (f"SELECT designation, ra, dec, w1mpro FROM allwise_p3as_psd WHERE {cone(ra, dec, r)} AND w1mpro < {lim}")
    d = tap(IRSA, q); d['sep'] = sep(ra, dec, d.ra, d.dec); return d

def allwise_mep(ra, dec, r=2.5):
    q = (f"SELECT mjd, w1mpro_ep, w1sigmpro_ep, w2mpro_ep, w2sigmpro_ep, qi_fact, saa_sep, moon_masked, cc_flags, nb, na "
         f"FROM allwise_p3as_mep WHERE {cone(ra, dec, r)}")
    return tap(IRSA, q, timeout=300)

def lists(ra, dec, r=6):
    res = {}
    for name, f in (('MIRONG', 'ext/mirong.csv'), ('WTP', 'ext/wtp.csv')):
        L = pd.read_csv(f)
        s = 3600*np.degrees(np.arccos(np.clip(np.sin(np.radians(dec))*np.sin(np.radians(L.dec)) +
            np.cos(np.radians(dec))*np.cos(np.radians(L.dec))*np.cos(np.radians(L.ra-ra)), -1, 1)))
        j = np.argmin(s); res[name] = (L.name.iloc[j], round(float(s[j]), 1)) if s[j] < r else None
    return res
