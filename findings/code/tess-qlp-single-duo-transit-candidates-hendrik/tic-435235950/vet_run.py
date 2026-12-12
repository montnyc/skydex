"""Vetting fuer eine Liste von Ereignissen (CSV aus analyze.py oder Auswahl).
Je Ereignis: SPOC + QLP + TGLC (+ eigene Photometrie aus TESScut), Pixel-Differenzbild,
Gaia-Nachbarn/Doppelstern/Variabilitaet, gerade/ungerade bzw. Sekundaerbedeckung bei Duos.
Aufruf: python vet_run.py <events.csv> <outdir> [max]"""
import sys, os, json, traceback, numpy as np, pandas as pd
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import vet as V


def depth_in(t, f, t0, D):
    tt, ff = V.detr(t, f, t0, D, 1.0)
    inn = np.abs(tt - t0) < 0.35 * D
    o = np.abs(tt - t0) > 0.6 * D
    if inn.sum() < 1 or o.sum() < 5: return None, None
    sd = 1.4826 * np.median(np.abs(ff[o] - np.median(ff[o])))
    dep = float(np.median(ff[o]) - np.mean(ff[inn]))
    return dep, float(dep / (sd / np.sqrt(inn.sum())))


def secondary(t, f, t0, D):
    """Suche nach flacher Sekundaerbedeckung im selben Sektor: bester Kasten gleicher Dauer ausserhalb des Ereignisses"""
    m = np.isfinite(f) & (np.abs(t - t0) > D)
    if m.sum() < 50: return None
    tt, ff = t[m], f[m]
    from scipy.ndimage import median_filter
    ff = ff / median_filter(ff, size=49, mode='nearest') - 1
    n = max(1, int(round(D / np.nanmedian(np.diff(tt)))))
    cs = np.concatenate([[0], np.cumsum(ff)]); bm = (cs[n:] - cs[:-n]) / n
    sd = 1.4826 * np.median(np.abs(bm - np.median(bm)))
    return float(-bm.min() / sd)


def run(row, outd):
    tic, sec = int(row.tic), int(row.sector)
    t0, dur, dep = float(row.t0), float(row.dur_h), float(row.depth)
    D = dur / 24
    res = dict(tic=tic, sector=sec, t0_btjd=t0, dur_h=dur, tiefe_spoc=dep, snr=float(row.snr))
    isq = 'qlp' in row.key
    spo = V.qlp_full(row.key) if isq else V.spoc(row.key)
    h = spo['hdr']; ra, dec = h['RA_OBJ'], h['DEC_OBJ']
    res.update(ra=ra, dec=dec, tmag=h.get('TESSMAG'), r_stern=h.get('RADIUS'), teff=h.get('TEFF'), logg=h.get('LOGG'))
    # Gaia
    try:
        G = V.gaia_cone(ra, dec, 63)
        tgt = min(G, key=lambda g: g['sep'] + 3 * abs((g['g'] or 99) - (res['tmag'] or 12) - 0.5))
        res['gaia_dr3'] = int(tgt['source_id']); res['gaia_ruwe'] = tgt['ruwe']; res['gaia_nss'] = tgt['non_single_star']
        res['gaia_var'] = tgt['phot_variable_flag']
        nb = [g for g in G if g['source_id'] != tgt['source_id']]
        # Nachbarn, die die beobachtete Tiefe erzeugen koennten: Delta-mag < -2.5 log10(Tiefe)
        dm_max = -2.5 * np.log10(max(dep, 1e-5))
        res['nachbarn_moeglich'] = [dict(sep=round(g['sep'], 1), g=round(g['g'], 2), dmag=round(g['g'] - tgt['g'], 2))
                                    for g in nb if g['g'] is not None and g['g'] - tgt['g'] < dm_max]
        res['gaia_extra'] = V.gaia_extra(tgt['source_id'])
    except Exception as e:
        res['gaia_fehler'] = repr(e)[:200]; G = []; tgt = None
    others = {}
    if isq:
        mq = np.isfinite(spo['DET_FLUX']) & (spo['QUALITY'] == 0)
        q = (spo['TIME'][mq], spo['DET_FLUX'][mq] / np.nanmedian(spo['DET_FLUX'][mq]))
        others['QLP DET_FLUX'] = q
    else:
        q = V.qlp(tic, sec)
        others['QLP KSPSAP'] = q
    if q is not None: res['qlp_tiefe'], res['qlp_snr'] = depth_in(q[0], q[1], t0, D)
    if res.get('gaia_dr3') and sec <= 55:
        tg = V.tglc(res['gaia_dr3'], sec, int(row.cam), int(row.ccd))
        if tg is not None:
            others['TGLC aper'] = tg['cal_aper_flux']; others['TGLC psf'] = tg['cal_psf_flux']
            res['tglc_aper_tiefe'], res['tglc_aper_snr'] = depth_in(*tg['cal_aper_flux'], t0, D)
            res['tglc_psf_tiefe'], res['tglc_psf_snr'] = depth_in(*tg['cal_psf_flux'], t0, D)
    pix = None
    try:
        tc = V.tesscut(ra, dec, sec, cache=os.path.join(outd, 'tc'))
        pix = V.pixel_test(tc, ra, dec, t0, dur)
        if 'own_t' in pix:
            others['eigene 3x3 (TESScut)'] = (pix['own_t'], pix['own_f'])
            res['eigen_tiefe'], res['eigen_snr'] = depth_in(pix['own_t'], pix['own_f'], t0, D)
        for k in ['diff_off_px', 'diff_peak_pix_off', 'ap_depth', 'x0', 'y0', 'diff_cx', 'diff_cy']:
            if k in pix: res['pix_' + k] = pix[k]
        if G:
            pix['nb'] = [tc['wcs'].world_to_pixel_values(g['ra'], g['dec']) for g in G if g['g'] and g['g'] < (tgt['g'] + 5)]
    except Exception as e:
        res['tesscut_fehler'] = repr(e)[:200]
    t, f, qq = spo['TIME'], spo['PDCSAP_FLUX'], spo['QUALITY']
    m = np.isfinite(t) & np.isfinite(f) & (qq == 0)
    res['sekundaer_snr_max'] = secondary(t[m], f[m] / np.nanmedian(f[m]), t0, D)
    res['momentum_dump_naechster_h'] = float(np.min(np.abs(t[(qq & 32) > 0] - t0)) * 24) if ((qq & 32) > 0).any() else None
    rp = None
    if res['r_stern']:
        rp = np.sqrt(dep) * res['r_stern'] * 109.1
    res['rp_erde'] = rp
    title = f"TIC {tic}  S{sec}  T={res['tmag']:.2f}  R*={res['r_stern']}  t0={t0:.3f} BTJD  D={dur} h  Tiefe={dep*1e6:.0f} ppm  SNR={row.snr:.1f}"
    fn = os.path.join(outd, f'TIC{tic}_s{sec:02d}.png')
    if isq: title = title.replace('S%d ' % sec, 'S%d (QLP SAP) ' % sec)
    V.plot_event(title, spo, t0, dur, dep, others, pix, fn)
    res['png'] = os.path.basename(fn)
    return res


if __name__ == '__main__':
    evf, outd = sys.argv[1], sys.argv[2]
    mx = int(sys.argv[3]) if len(sys.argv) > 3 else 10 ** 9
    os.makedirs(outd, exist_ok=True)
    df = pd.read_csv(evf).head(mx)
    outj = os.path.join(outd, 'vet.jsonl')
    done = set()
    if os.path.exists(outj):
        for l in open(outj):
            j = json.loads(l); done.add((j['tic'], j['sector']))
    for _, r in df.iterrows():
        if (int(r.tic), int(r.sector)) in done: continue
        try:
            res = run(r, outd)
        except Exception as e:
            res = dict(tic=int(r.tic), sector=int(r.sector), fehler=traceback.format_exc()[-400:])
        with open(outj, 'a') as fo: fo.write(json.dumps(res, default=float) + '\n')
        print(res.get('tic'), res.get('png'), res.get('fehler', ''), flush=True)
