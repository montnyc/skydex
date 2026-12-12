#!/usr/bin/env python3
"""Rebuild the Gaia DR4 light curve of Gaia DR4 5873531711922525568 and the outburst list.

Usage:
  python3 analyze.py            # use the attached gaia_dr4_epoch_photometry.csv
  python3 analyze.py --fetch    # re-extract from the public DR4 bulk file (~220 MB download)

Bulk file (public, no login):
  https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/data/region=A03001/sector_001/EpochPhotometry_A03001_001_014.parquet
Quality cuts (same as the search pipeline): g_n_obs >= 5, finite g_mag, IPD code (transit_proc_flags & 0xF)
not in {1,2,3} (multiple-source windows), no centroid/attitude flags (transit_proc_flags & 0xC000 == 0).
Time column: Gaia time = BJD(TCB) - 2455197.5.
"""
import os, sys, subprocess, numpy as np

SID = 5873531711922525568
HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(HERE, 'gaia_dr4_epoch_photometry.csv')
URL = ('https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/data/region=A03001/'
       'sector_001/EpochPhotometry_A03001_001_014.parquet')


def fetch():
    import pyarrow.parquet as pq
    fn = 'EpochPhotometry_A03001_001_014.parquet'
    if not os.path.exists(fn):
        subprocess.run(['curl', '-s', '-o', fn, URL], check=True)
    t = pq.read_table(fn, columns=['source_id', 'transit_id', 'g_n_obs', 'g_obs_time', 'g_mag', 'bp_mag', 'rp_mag',
                                   'transit_proc_flags'], filters=[('source_id', '=', SID)]).to_pandas()
    pf = t.transit_proc_flags.astype(np.int64) & 0xFFFF
    ok = (t.g_n_obs >= 5) & np.isfinite(t.g_mag) & ~(((pf & 0xF) >= 1) & ((pf & 0xF) <= 3)) & ((pf & 0xC000) == 0)
    t = t[ok].sort_values('g_obs_time')
    fov = 1 + ((t.transit_id.values >> 15) & 3)
    np.savetxt(CSV, np.c_[t.g_obs_time, t.g_mag, t.bp_mag, t.rp_mag, fov], delimiter=',',
               header='gaia_time_bjd_minus_2455197.5,g_mag,bp_mag,rp_mag,fov', comments='',
               fmt=['%.6f', '%.4f', '%.4f', '%.4f', '%d'])


def main():
    if '--fetch' in sys.argv:
        fetch()
    d = np.genfromtxt(CSV, delimiter=',', skip_header=1)
    T, G, B, R = d[:, 0], d[:, 1], d[:, 2], d[:, 3]
    q = np.median(G)
    quiet = G > q - 0.3
    print(f'N = {len(T)} transits, {T.min():.1f}-{T.max():.1f} (Gaia time), median G = {q:.2f}, '
          f'quiescent scatter = {np.std(G[quiet]):.3f} mag')
    hi = G < q - 0.7
    t = T[hi]
    br = np.where(np.diff(t) > 5)[0]
    for a, b in zip(np.r_[0, br + 1], np.r_[br, len(t) - 1]):
        m = hi & (T >= t[a]) & (T <= t[b])
        jd = t[a] + 2455197.5
        print(f'outburst at JD {jd:.2f}: {m.sum()} transits, peak G = {G[m].min():.2f}, amplitude {q - G[m].min():.2f} mag')
    c = B - R
    print(f'BP-RP quiescent {np.nanmedian(c[quiet]):.2f}, in outburst (G < median-1.5) {np.nanmedian(c[G < q - 1.5]):.2f}')


if __name__ == '__main__':
    main()
