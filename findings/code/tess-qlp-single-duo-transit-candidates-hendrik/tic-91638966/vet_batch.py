"""Nachprüfung einer Kandidatenliste: Mehr-Pipeline, alle Sektoren, Katalog, Pixel.

Aufruf: python3 vet_batch.py CANDS.parquet OUTDIR [N] [NPROC]
Schreibt je Stern OUTDIR/<tic>.json und OUTDIR/<tic>.png
"""
import os, sys, json, traceback
import numpy as np, pandas as pd
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vet, xmatch, pixcheck, skydex, pickle
SKY = pickle.load(open(os.path.join(os.environ.get('STCAT', './cat'), 'skydex.pkl'), 'rb'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


LIGHT = os.environ.get('LIGHT', '0') == '1'


def one(args):
    tic, g, outdir = args
    oj = os.path.join(outdir, f'{tic}.json')
    if os.path.exists(oj):
        return tic, 'skip'
    try:
        r0 = g.iloc[0]
        events = [dict(sector=int(r.sector), tc=float(r.tc), dur=float(r.dur), depth=float(r.depth), snr=float(r.snr))
                  for _, r in g.sort_values('tc').iterrows()]
        res, lcs = vet.check(tic, events, light=LIGHT)
        ra, dec = float(r0.ra), float(r0.dec)
        res['star'] = dict(ra=ra, dec=dec, Tmag=float(r0.Tmag), rad=float(r0.rad), mass=float(r0.mass),
                           Teff=float(r0.Teff), logg=float(r0.logg), contratio=float(r0.contratio) if np.isfinite(r0.contratio) else None)
        if LIGHT:
            res['known'] = xmatch.known(tic, ra, dec)
            json.dump(res, open(oj, 'w'), default=float, indent=0)
            return tic, 'ok'
        res['known'] = xmatch.known(tic, ra, dec)
        FULL = os.environ.get('FULL', '0') == '1'
        res['vsx'] = xmatch.vsx(ra, dec) if FULL else None  # VSX/Gaia-Katalog erst in der Endprüfung (langsam)
        gid = int(r0.GAIA) if 'GAIA' in r0 and str(r0.GAIA).isdigit() else None
        res['skydex'] = skydex.match(SKY, tic, gid, ra, dec)
        gi = xmatch.gaia(ra, dec, r=63) if FULL else {}
        res['gaia'] = gi
        # Nachbarn für Pixelbild (Gaia-Abfrage liefert nur Abstände; Positionen erneut holen)
        nbq = xmatch.tap(f"SELECT ra, dec, phot_g_mean_mag FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT(ra,dec), CIRCLE({ra},{dec},{150/3600.})) AND phot_g_mean_mag < 18")
        nbl = [(float(a), float(b), float(c)) for a, b, c in nbq[['ra', 'dec', 'phot_g_mean_mag']].values] if nbq is not None else []
        res['pix'] = []
        pixarr = []
        for e in events:
            try:
                pc = pixcheck.pixcheck(ra, dec, e['sector'], e['tc'], e['dur'], nbl)
            except Exception as ex:
                pc = None
            if pc is not None:
                res['pix'].append(pc[0]); pixarr.append(pc)
                # eigene Photometrie als zusätzliche "Pipeline" eintragen
                t, lc = pc[1]['t'], pc[1]['lc']
                x = dict(pipe='TESScut', sector=e['sector'], t=t, f=lc)
                try:
                    x = vet.prep(x)
                    m = vet.measure(x, e['tc'], e['dur'])
                    for ev in res['ev']:
                        if abs(ev['tc'] - e['tc']) < 1e-6 and m is not None:
                            ev['meas'][f"TESScut:S{e['sector']}"] = m
                    lcs.append(x)
                except Exception:
                    pass
        dep = float(np.median([e['depth'] for e in events]))
        title = (f"TIC {tic}  T={r0.Tmag:.2f}  R*={r0.rad:.2f} Rsun  Teff={r0.Teff:.0f} K  "
                 f"Tiefe {dep*1e3:.2f} ppt  Rp~{np.sqrt(dep)*r0.rad*109.1:.1f} Rearth  ({r0.typ})")
        vet.plot(res, lcs, title, os.path.join(outdir, f'{tic}_lc.png'), dep)
        if pixarr:
            fig, axs = plt.subplots(len(pixarr), 3, figsize=(12, 3.6 * len(pixarr)), squeeze=False)
            for k, (pr, pa) in enumerate(pixarr):
                pixcheck.plot_pix(pr, pa, axs[k])
                ev = events[k] if k < len(events) else events[0]
                axs[k, 2].set_xlim(ev['tc'] - 1.5, ev['tc'] + 1.5)
                axs[k, 2].axvspan(ev['tc'] - ev['dur'] / 2, ev['tc'] + ev['dur'] / 2, color='r', alpha=0.1)
                axs[k, 1].set_title(f"Diff.-Zentroid {pr['offset_target_px']:.2f} px vom Ziel", fontsize=8)
            fig.tight_layout(); fig.savefig(os.path.join(outdir, f'{tic}_pix.png'), dpi=90); plt.close(fig)
        json.dump(res, open(oj, 'w'), default=float, indent=0)
        return tic, 'ok'
    except Exception:
        open(os.path.join(outdir, f'{tic}.err'), 'w').write(traceback.format_exc())
        return tic, 'err'


if __name__ == '__main__':
    cands, outdir = sys.argv[1:3]
    N = int(sys.argv[3]) if len(sys.argv) > 3 else 100
    npr = int(sys.argv[4]) if len(sys.argv) > 4 else 3
    os.makedirs(outdir, exist_ok=True)
    C = pd.read_parquet(cands)
    order = C.groupby('tic').snr.max().sort_values(ascending=False).index[:N]
    if len(sys.argv) > 5:
        keep = set(int(x) for x in open(sys.argv[5]).read().split())
        order = [t for t in order if t in keep]
    if os.environ.get('REVERSE') == '1':
        order = list(order)[::-1]
    jobs = [(int(t), C[C.tic == t], outdir) for t in order]
    with Pool(npr) as p:
        for tic, st in p.imap_unordered(one, jobs):
            print(tic, st, flush=True)
