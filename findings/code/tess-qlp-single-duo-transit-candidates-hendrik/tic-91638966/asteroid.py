"""Asteroiden nahe dem Ziel während eines Ereignisses (TESS als Beobachter).
1) JPL sb_ident geozentrisch, Feld ±0,25° (TESS-Parallaxe bis einige Bogenminuten), V < 19,5
2) JPL Horizons mit Beobachter TESS (500@-95): Abstand zum Ziel im Ereigniszeitraum
"""
import requests, re, time
import numpy as np


def _sex(ra, dec):
    h = ra / 15; hh = int(h); mm = int((h - hh) * 60); ss = ((h - hh) * 60 - mm) * 60
    s = 'M' if dec < 0 else ''
    d = abs(dec); dd = int(d); dm = int((d - dd) * 60); ds = ((d - dd) * 60 - dm) * 60
    return f'{hh:02d}-{mm:02d}-{ss:05.2f}', f'{s}{dd:02d}-{dm:02d}-{ds:05.2f}'


def _jd2iso(jd):
    from astropy.time import Time
    return Time(jd, format='jd').utc.strftime('%Y-%m-%d_%H:%M:%S')


def candidates(ra, dec, jd, hw=0.25, vmax=19.5):
    r, d = _sex(ra, dec)
    for a in range(3):
        try:
            x = requests.get('https://ssd-api.jpl.nasa.gov/sb_ident.api', params={
                'sb-kind': 'a', 'mpc-code': '500', 'obs-time': _jd2iso(jd), 'fov-ra-center': r, 'fov-dec-center': d,
                'fov-ra-hwidth': hw, 'fov-dec-hwidth': hw, 'two-pass': 'true', 'suppress-first-pass': 'true'}, timeout=180).json()
            break
        except Exception:
            time.sleep(5)
    else:
        return None
    out = []
    for row in x.get('data_second_pass', []):
        try:
            V = float(row[6])
        except ValueError:
            continue
        if V <= vmax:
            out.append((row[0], V))
    return out


def tess_track(name, jd0, jd1):
    m = re.match(r'^\s*(\d+)\s', name)
    cmd = f"'{m.group(1)};'" if m else "'DES=" + re.sub(r'[()]', '', name).strip() + ";'"
    p = {'format': 'text', 'COMMAND': cmd, 'CENTER': "'500@-95'", 'MAKE_EPHEM': 'YES', 'EPHEM_TYPE': 'OBSERVER',
         'START_TIME': f"'JD{jd0:.5f}'", 'STOP_TIME': f"'JD{jd1:.5f}'", 'STEP_SIZE': "'15m'", 'QUANTITIES': "'1,9'",
         'ANG_FORMAT': "'DEG'", 'CSV_FORMAT': "'YES'"}
    for a in range(3):
        try:
            t = requests.get('https://ssd.jpl.nasa.gov/api/horizons.api', params=p, timeout=180).text
            break
        except Exception:
            time.sleep(5)
    else:
        return None
    if '$$SOE' not in t:
        return None
    rows = t.split('$$SOE')[1].split('$$EOE')[0].strip().splitlines()
    out = []
    for r in rows:
        c = [x.strip() for x in r.split(',')]
        try:
            out.append((float(c[3]), float(c[4]), float(c[5]) if c[5] not in ('n.a.', '') else np.nan))
        except (ValueError, IndexError):
            continue
    return out


def check(ra, dec, tc_btjd, dur):
    jd = tc_btjd + 2457000.0
    cand = candidates(ra, dec, jd)
    if cand is None:
        return dict(status='Abfrage fehlgeschlagen')
    hits = []
    for name, V in cand[:25]:
        tr = tess_track(name, jd - dur, jd + dur)
        if not tr:
            continue
        sep = [np.hypot((a - ra) * np.cos(np.radians(dec)), b - dec) * 3600 for a, b, _ in tr]
        hits.append(dict(name=name, V_geo=V, min_sep_arcsec=round(float(min(sep)), 1)))
    near = [h for h in hits if h['min_sep_arcsec'] < 90]
    return dict(status='ok', n_feld=len(cand), nah=near)
