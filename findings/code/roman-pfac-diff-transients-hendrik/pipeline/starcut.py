"""Bright-star / PA-change artefact cut for cluster tables (calibrated on 1084: cluster excess vs Gaia distance).
Exclusion radius by Gaia G: <9: 90", 9-11: 60", 11-12: 40", 12-14: 20", 14-16: 10", 16-17.5: 6"; plus relative amplitude |fI-fR| >= 10 % of |fR|
(for diffs on top of a source; sub-percent residuals of stars/galaxies are PSF/flat systematics, not transients).
usage (module): flag(df, gaia_csv) -> boolean array 'keep'"""
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
RAD = [(0, 9, 90.), (9, 11, 60.), (11, 12, 40.), (12, 14, 20.), (14, 16, 10.), (16, 17.5, 6.)]


def flag(df, gaia_csv):
    g = pd.read_csv(gaia_csv); f = np.cos(np.radians(df.dec.median()))
    P = np.c_[df.ra * f, df.dec] * 3600; keep = np.ones(len(df), bool)
    for lo, hi, r in RAD:
        s = g[(g.phot_g_mean_mag >= lo) & (g.phot_g_mean_mag < hi)]
        if len(s): keep &= cKDTree(np.c_[s.ra * f, s.dec] * 3600).query(P)[0] > r
    amp = np.abs(df.fI - df.fR); keep &= amp >= 0.1 * np.abs(df.fR)
    return keep
