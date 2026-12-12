"""Endprüfung einer Kandidatenliste und Erzeugung der Abbildungen.

Aufruf: python3 final_vet.py KANDIDATEN.json PNGDIR OUT.json
KANDIDATEN.json: [{"tic":.., "events":[{"sector":..,"tc":..,"dur":..}], "period": null|P}, ...]
"""
import os, sys, json, pickle
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vet, fetch, fitcand, pixcheck, xmatch, skydex, asteroid
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

SKY = pickle.load(open(os.path.join(os.environ.get('STCAT', './cat'), 'skydex.pkl'), 'rb'))


def tic_params(tic):
    from astroquery.mast import Catalogs
    import time as _t
    t = None
    for a in range(5):
        try:
            t = Catalogs.query_criteria(catalog='Tic', ID=int(tic))
            break
        except Exception:
            _t.sleep(10 + 20 * a)
    if t is None or len(t) == 0:
        # Rückfall: lokale TIC-v8-Kopie (S3-Parquet), ohne Fehlerbalken
        import pandas as pd
        T = pd.read_parquet(os.environ.get('STTIC', './tic_south_T13.6.parquet'))
        r = T[T.ID.astype('int64') == int(tic)].iloc[0]
        f_ = lambda v: float(v) if v is not None and np.isfinite(float(v)) else None
        return dict(ra=f_(r.ra), dec=f_(r.dec), Tmag=f_(r.Tmag), rad=f_(r.rad), e_rad=None, mass=f_(r.mass), e_mass=None,
                    Teff=f_(r.Teff), e_Teff=None, logg=f_(r.logg), contratio=f_(r.contratio), gaia=str(r.GAIA), d=None)
    r = t[0]
    g = lambda k: (float(r[k]) if r[k] is not None and np.isfinite(float(r[k])) else None) if k in t.colnames else None
    return dict(ra=g('ra'), dec=g('dec'), Tmag=g('Tmag'), rad=g('rad'), e_rad=g('e_rad'), mass=g('mass'),
                e_mass=g('e_mass'), Teff=g('Teff'), e_Teff=g('e_Teff'), logg=g('logg'), contratio=g('contratio'),
                gaia=str(r['GAIA']) if 'GAIA' in t.colnames else None, d=g('d'))


def secondary_oddeven(lcs, T0, P, dur):
    """Mittlere Tiefe bei Phase 0,5 und je ungeraden/geraden Transit (QLP+TESS-SPOC+TESScut, 30-min-Daten)."""
    out = dict(sec=[], odd=[], even=[])
    for x in lcs:
        if x['pipe'] not in ('QLP', 'TESS-SPOC', 'TESScut', 'SPOC-2min'):
            continue
        t, r = x['tb'], x['rb']
        ok = np.isfinite(r)
        if ok.sum() < 50:
            continue
        tt = t[ok]
        seg = vet.S.segments(tt)
        st_, en_ = tt[seg[:-1]], tt[seg[1:] - 1]
        n0, n1 = np.floor((t[ok].min() - T0) / P) - 1, np.ceil((t[ok].max() - T0) / P) + 1
        for n in np.arange(n0, n1 + 1):
            for kind, tp in (('sec', T0 + (n + 0.5) * P), ('odd' if n % 2 else 'even', T0 + n * P)):
                if np.min(np.abs(np.concatenate([st_ - tp, en_ - tp]))) < 0.4:
                    continue  # Segmentrand (Rampen)
                if np.sum(np.abs(t[ok] - tp) < dur / 2) >= 0.6 * dur * 48:
                    m = vet.measure(x, tp, dur)
                    if m and np.isfinite(m['noise']) and m['noise'] > 0:
                        out[kind].append((x['pipe'], x['sector'], tp, m['depth'], m['noise']))
    res = {}
    for k, v in out.items():
        v = [a for a in v if abs(a[3]) < 0.01]  # Artefakte (Rampen, Rand) > 10 ppt verwerfen
        if v:
            d = np.array([a[3] for a in v]); s = np.array([a[4] for a in v])
            w = 1 / s ** 2
            res[k] = dict(n=len(v), depth=float(np.sum(w * d) / np.sum(w)), err=float(np.sqrt(1 / np.sum(w))),
                          items=[(a[0], a[1], round(a[2], 3), round(a[3] * 1e3, 2)) for a in v])
    return res


def run(c, pngdir):
    tic = int(c['tic'])
    st = tic_params(tic)
    evs = [dict(sector=e['sector'], tc=e['tc'], dur=e['dur'], depth=e.get('depth', 0.005), snr=e.get('snr', 0))
           for e in c['events']]
    lcs = [vet.prep(x) for x in fetch.all_lcs(tic)]
    # Gaia-Nachbarn für Pixelbild
    nbq = xmatch.tap(f"SELECT ra, dec, phot_g_mean_mag FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT(ra,dec), CIRCLE({st['ra']},{st['dec']},{150/3600.})) AND phot_g_mean_mag < 18")
    nbl = [(float(a), float(b), float(cc)) for a, b, cc in nbq[['ra', 'dec', 'phot_g_mean_mag']].values] if nbq is not None else []
    pix, pixarr = [], []
    for e in evs:
        pc = pixcheck.pixcheck(st['ra'], st['dec'], e['sector'], e['tc'], e['dur'], nbl)
        if pc is None:
            continue
        pix.append(pc[0]); pixarr.append((e, pc))
        x = vet.prep(dict(pipe='TESScut', sector=e['sector'], t=pc[1]['t'], f=pc[1]['lc']))
        lcs.append(x)
    res, _ = vet.check(tic, evs, lcs=lcs)
    # Fits je Ereignis und Pipeline
    fits_ = []
    for e in evs:
        row = dict(tc=e['tc'], sector=e['sector'], fits={})
        for x in lcs:
            if not np.any(np.abs(x['tb'] - e['tc']) < e['dur'] / 2):
                continue
            f = fitcand.fit(x['tb'], x['rb'], e['tc'], e['dur'], max(e['depth'], 1e-3))
            if f:
                row['fits'][f"{x['pipe']}:S{x['sector']}"] = f
        fits_.append(row)
    # Primärwerte: Median über Pipelines (QLP bevorzugt nicht, da Aperturen verschieden)
    allf = [f for r in fits_ for f in r['fits'].values()]
    dep = float(np.median([f['depth'] for f in allf])); edep = float(np.std([f['depth'] for f in allf]) + np.median([f['e_depth'] for f in allf]))
    T14 = float(np.median([f['T14_h'] for f in allf])); eT14 = float(np.std([f['T14_h'] for f in allf]) + np.median([f['e_T14_h'] for f in allf]))
    rp, erp = fitcand.radius(dep, edep, st['rad'], st['e_rad'] or 0.1 * st['rad'])
    pcen = fitcand.p_from_dur(T14, dep, st['rad'], st['mass'] or 1.0) if st['rad'] else None
    out = dict(tic=tic, star=st, events=[dict(sector=e['sector'], tc=e['tc']) for e in evs], fits=fits_,
               depth_ppt=dep * 1e3, e_depth_ppt=edep * 1e3, T14_h=T14, e_T14_h=eT14, rp_re=rp, e_rp_re=erp,
               p_central_d=pcen, other=[o for o in res['other'] if o['snr'] >= 7], pix=pix)
    if c.get('period'):
        out['period'] = c['period']
        out['sec_oddeven'] = secondary_oddeven(lcs, evs[-1]['tc'], c['period'], T14 / 24)
    # Tiefe je Ereignis (Median der Pipeline-Fits) -> Gerade/Ungerade bzw. Konsistenz der Einzelereignisse
    out['depth_per_event_ppt'] = [dict(tc=r['tc'], sector=r['sector'],
                                       depth=float(np.median([f['depth'] for f in r['fits'].values()]) * 1e3) if r['fits'] else None,
                                       spread=float(np.std([f['depth'] for f in r['fits'].values()]) * 1e3) if r['fits'] else None)
                                  for r in fits_]
    out['known'] = xmatch.known(tic, st['ra'], st['dec'])
    out['vsx'] = xmatch.vsx(st['ra'], st['dec'])
    out['gaia'] = xmatch.gaia(st['ra'], st['dec'], r=63)
    gid = int(st['gaia']) if st['gaia'] and st['gaia'].isdigit() else None
    out['skydex'] = skydex.match(SKY, tic, gid, st['ra'], st['dec'])
    out['asteroiden'] = [asteroid.check(st['ra'], st['dec'], e['tc'], e['dur']) for e in evs]
    # Abbildungen
    title = (f"TIC {tic}  T={st['Tmag']:.2f}  R*={st['rad']:.2f} Rsun  Teff={st['Teff']:.0f} K  "
             f"Tiefe {dep*1e3:.2f} ppt  T14 {T14:.1f} h  Rp {rp:.1f}±{erp:.1f} Rearth")
    vet.plot(res, lcs, title, os.path.join(pngdir, f'TIC{tic}_lc.png'), dep)
    if pixarr:
        fig, axs = plt.subplots(len(pixarr), 3, figsize=(12, 3.6 * len(pixarr)), squeeze=False)
        for k, (e, (pr, pa)) in enumerate(pixarr):
            pixcheck.plot_pix(pr, pa, axs[k])
            axs[k, 2].set_xlim(e['tc'] - 1.5, e['tc'] + 1.5)
            axs[k, 2].axvspan(e['tc'] - e['dur'] / 2, e['tc'] + e['dur'] / 2, color='r', alpha=0.1)
            axs[k, 1].set_title(f"S{e['sector']}: Diff.-Zentroid {pr['offset_target_px']:.2f} px vom Ziel", fontsize=8)
        fig.suptitle(f'TIC {tic}: Pixelprüfung (grünes x = Ziel, orange = Gaia G<18)', fontsize=9)
        fig.tight_layout(); fig.savefig(os.path.join(pngdir, f'TIC{tic}_pix.png'), dpi=90); plt.close(fig)
    return out


if __name__ == '__main__':
    cl = json.load(open(sys.argv[1]))
    pngdir = sys.argv[2]
    os.makedirs(pngdir, exist_ok=True)
    outp = sys.argv[3]
    done = json.load(open(outp)) if os.path.exists(outp) else {}
    for c in cl:
        if str(c['tic']) in done:
            continue
        try:
            done[str(c['tic'])] = run(c, pngdir)
        except Exception as ex:
            import traceback; traceback.print_exc()
            done[str(c['tic'])] = dict(error=str(ex))
        json.dump(done, open(outp, 'w'), default=float, indent=1)
        print(c['tic'], 'fertig', flush=True)
