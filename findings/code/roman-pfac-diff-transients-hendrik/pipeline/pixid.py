"""Detector-pixel identity of an exposure: same detector and boresight within 3" (and PA within 1 deg) => same
detector pixels on the sky (dithers inside a visit are < 2 px = 0.22"). Used for the 'independent exposures' tests.
pixmap(hdr_list) -> {key: 'det_group'}"""
import numpy as np, re
from scipy.spatial import cKDTree
from scipy.sparse.csgraph import connected_components
import scipy.sparse as sp


def pixmap(H, link=3.0):
    out = {}
    by = {}
    for h in H:
        det = int(re.search(r'_wfi(\d\d)_', h['key']).group(1))
        by.setdefault((det, round(h['pa'] or 0)), []).append(h)
    for (det, pa), L in by.items():
        d0 = np.radians(np.mean([h['dec_v1'] for h in L]))
        X = np.array([[h['ra_v1'] * np.cos(d0) * 3600, h['dec_v1'] * 3600] for h in L])
        pr = cKDTree(X).query_pairs(link, output_type='ndarray'); n = len(L)
        lab = connected_components(sp.coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(n, n)), directed=False)[1] if n > 1 else [0]
        for h, l in zip(L, lab): out[h['key']] = f'd{det}_pa{pa}_g{l}'
    return out
