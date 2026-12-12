import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import re, warnings
warnings.simplefilter("ignore")
import numpy as np, pandas as pd, sys
sys.path.insert(0, "code/muse_tidalhosts")
import l3io

PS = 0.055            # native L3 pixel arcsec
SPN = 20              # superpixel side in native pixels
SPS = PS * SPN        # 1.10 arcsec
SB_FACTOR = 1e15 / (206265.0 ** 2)   # MJy/sr -> nJy/arcsec^2 (23502.4)
S0 = 20.0             # frozen stretch scale, nJy/arcsec^2 (RULES s3)

HOSTS = [
    dict(host="NGC1433",   prog="1089", ra=55.506354,  dec=-47.222014, dist=9.04,
         f158="05033001001001", f062="05033001005001"),
    dict(host="NGC3213",   prog="1020", ra=155.322197, dec=19.651721,  dist=21.984,
         f158="03002001005001", f062="03002001002001"),
    dict(host="NGC7145",   prog="1020", ra=328.334196, dec=-47.882563, dist=23.60,
         f158="05017001001001", f062="05057001001001"),
    dict(host="PGC028923", prog="1049", ra=150.043203, dec=2.155949,   dist=27.79,
         f158="01001001002002", f062="01001001001001"),
]
R_KPC = 50.0

def arcsec_per_kpc(dist_mpc):
    return 206265.0 / (dist_mpc * 1e3)

def R_arcsec(dist_mpc):
    return R_KPC * arcsec_per_kpc(dist_mpc)

def parse_wcsinfo(y):
    i = y.find("\n    wcsinfo:")
    if i < 0:
        i = y.find("wcsinfo:")
    seg = y[i:i + 4000]
    def f(name):
        return float(re.search(rf"\b{name}: ([-+0-9.eE]+)", seg).group(1))
    m = re.search(r"rotation_matrix:\s*-\s*\[([^\]]*)\]\s*-\s*\[([^\]]*)\]", seg)
    pc = np.array([[float(v) for v in m.group(1).split(",")], [float(v) for v in m.group(2).split(",")]])
    return (f("ra_ref"), f("dec_ref"), f("x_ref"), f("y_ref"), f("pixel_scale_ref"),
            float(pc[0, 0]), float(pc[0, 1]), float(pc[1, 0]), float(pc[1, 1]))

def pix2world(x, yv, W):
    ra0, dec0, xr, yr, ps, a, b, c, d = W
    pc = np.array([[a, b], [c, d]])
    d0 = np.radians(dec0); cd = np.radians(ps)
    u = pc @ np.vstack([np.atleast_1d(np.asarray(x, float).ravel()) - xr,
                        np.atleast_1d(np.asarray(yv, float).ravel()) - yr])
    xi, eta = cd * u[0], cd * u[1]
    rho = np.hypot(xi, eta); cc = np.arctan(rho)
    dec = np.arcsin(np.cos(cc) * np.sin(d0) + np.where(rho > 0, eta * np.sin(cc) * np.cos(d0) / np.maximum(rho, 1e-30), 0))
    ra = np.radians(ra0) + np.arctan2(xi * np.sin(cc), rho * np.cos(d0) * np.cos(cc) - eta * np.sin(d0) * np.sin(cc))
    return (np.degrees(ra) % 360).reshape(np.shape(x)), np.degrees(dec).reshape(np.shape(x))

def sep_arcsec(ra1, dec1, ra2, dec2):
    ra1 = np.asarray(ra1, float); dec1 = np.asarray(dec1, float)
    ra2 = np.asarray(ra2, float); dec2 = np.asarray(dec2, float)
    dra = (ra1 - ra2 + 180) % 360 - 180
    return np.hypot(dra * np.cos(np.radians(dec1)), dec1 - dec2) * 3600.0

def cells_for(prog, visit, filt):
    d = pd.read_csv(f"work/dwarfgal/cells/cells_{prog}.csv", dtype=str)
    s = d[(d.visit == visit) & (d.filt == filt)].copy()
    s["ra_center"] = s.ra_center.astype(float); s["dec_center"] = s.dec_center.astype(float)
    s["size"] = s["size"].astype(float); s["nmem"] = s.nmem.astype(float)
    return s.reset_index(drop=True)

def cache_path(key):
    base = os.path.basename(key).replace(".asdf", "")
    return f"work/muse_tidalhosts/cache/{base}.npz"

def fetch_cell(key):
    """Range-read data+err blocks, bin to superpixels. Returns dict."""
    y, offs, fb, size = l3io.header(key)
    W = parse_wcsinfo(y)
    img = l3io.read_array(key, "data", hdr=(y, offs, fb, size)).astype(np.float32)
    err = l3io.read_array(key, "err", hdr=(y, offs, fb, size)).astype(np.float32)
    H, Wd = img.shape
    assert (H, Wd) == (5000, 5000), img.shape
    fin = np.isfinite(img) & np.isfinite(err)
    n2 = H // SPN
    imgz = np.where(fin, img, 0.0).reshape(n2, SPN, n2, SPN)
    errz2 = np.where(fin, err.astype(np.float64) ** 2, 0.0).reshape(n2, SPN, n2, SPN)
    cnt = fin.reshape(n2, SPN, n2, SPN).sum(axis=(1, 3)).astype(np.float32)
    with np.errstate(invalid="ignore", divide="ignore"):
        sp_mean = np.where(cnt > 0, imgz.sum(axis=(1, 3)) / np.maximum(cnt, 1), np.nan)
        sp_err = np.where(cnt > 0, np.sqrt(errz2.sum(axis=(1, 3))) / np.maximum(cnt, 1), np.nan)
    sb = (sp_mean * SB_FACTOR).astype(np.float32)
    sbe = (sp_err * SB_FACTOR).astype(np.float32)
    cx = (np.arange(n2) * SPN + (SPN - 1) / 2.0).astype(float)
    XX, YY = np.meshgrid(cx, cx)
    ra_sp, dec_sp = pix2world(XX.ravel(), YY.ravel(), W)
    del img, err
    return dict(sb=sb, sbe=sbe, finfrac=(cnt / (SPN * SPN)).astype(np.float32),
                ra=ra_sp.reshape(n2, n2).astype(np.float32),
                dec=dec_sp.reshape(n2, n2).astype(np.float32))

def tangent_offsets(ra, dec, ra0, dec0):
    dra = (np.asarray(ra, float) - ra0 + 180) % 360 - 180
    return dra * np.cos(np.radians(dec0)) * 3600.0, (np.asarray(dec, float) - dec0) * 3600.0
