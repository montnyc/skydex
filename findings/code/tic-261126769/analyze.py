"""Check the TOI-6255.02 association from derived data or fresh archive products.

With no arguments run the four period searches and the tabular checks offline.
With --archive DIR, also retrieve missing inputs into DIR and remeasure the
photometry, TESS centroids and matched ZTF images. Hash mismatch stops the run.
"""

import argparse
import hashlib
from pathlib import Path
from urllib.request import urlopen
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, EarthLocation
from astropy.time import Time
from astropy import units as u
from astropy.utils import iers
from astropy.timeseries import BoxLeastSquares
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import least_squares

iers.conf.auto_download = False
iers.conf.iers_degraded_accuracy = "warn"
here = Path(__file__).resolve().parent


def table(name):
    return pd.read_csv(here / name)


a, d0 = 331.501548, 39.289676
P, T = 14.486718, 1744.263404


def phase(x, p):
    return (x + p / 2) % p - p / 2


def search(d):
    period = 1 / np.arange(1 / 45, 1 / 0.40, 0.015 / np.ptp(d.btjd.values))
    rows = []
    for key, v in [
        ("all", d),
        ("inverted", d),
        ("g", d[d.filtercode == "zg"]),
        ("r", d[d.filtercode == "zr"]),
    ]:
        model = BoxLeastSquares(
            v.btjd.values,
            (1 if key == "inverted" else -1) * v.dm.values,
            v.magerr.values,
        )
        b = model.power(
            period, [0.048, 0.075, 0.11, 0.145], objective="likelihood", oversample=7
        )
        used = []
        for j in np.argsort(-b.power):
            if any(
                abs(1 / period[j] - 1 / x) < 1 / np.ptp(d.btjd.values) for x in used
            ):
                continue
            used.append(period[j])
            rows.append(
                dict(
                    group=key,
                    rank=len(used),
                    period=period[j],
                    power=b.power[j],
                    depth=b.depth[j],
                    duration=b.duration[j],
                    epoch=b.transit_time[j],
                )
            )
            if len(used) == 6:
                break
        print(key, len(v), rows[-6], flush=True)
    fits_ref = table("eclipse-period.csv")
    np.testing.assert_allclose(
        pd.DataFrame(rows).query("rank==1").period,
        fits_ref.query("rank==1").period,
        atol=1e-7,
        rtol=0,
    )


def verify(d, c, pairs):
    assert len(d) == 1842 and d.oid.nunique() == 4
    np.testing.assert_allclose(
        d.mag - d.groupby("oid").mag.transform("median"), d.dm, atol=1e-8
    )
    np.testing.assert_allclose(phase(d.btjd - T, P), d.seed_dt, atol=1e-7)
    mask = d.seed_dt.abs() < 0.06
    assert (mask == d.event).all()
    assert mask.sum() == 13 and np.floor(d.mjd[mask]).nunique() == 6
    assert d.dm[mask].min() > 0.096 and d.dm[~mask].max() < 0.068
    opposite = d.dm[(d.seed_dt.abs() - P / 2).abs() < 0.06]
    assert len(opposite) == 19 and opposite.max() < 0.037
    hits = d[mask].merge(c, on=["expid", "filtercode"], suffixes=["", "_control"])
    assert len(hits) == 39 and hits.dm_control.abs().max() < 0.025
    assert hits.groupby("expid").oid_control.nunique().eq(3).all()
    assert (
        len(pairs) == 13
        and pairs.cycle.nunique() == 6
        and pairs.sep_arcsec.max() <= 0.303
        and pairs.decrement.min() > 0
    )
    assert pairs.event.nunique() == pairs.baseline.nunique() == len(pairs)
    print(
        "In-window measurements",
        d[mask].groupby("filtercode").dm.agg(["size", "min", "max"]),
    )
    print(
        "Pairs, cycles, maximum offset in arcsec",
        len(pairs),
        pairs.cycle.nunique(),
        pairs.sep_arcsec.max(),
    )


def retrieve(folder):
    folder.mkdir(exist_ok=True, parents=True)
    groups = {}
    for row in table("inputs.csv").itertuples():
        dest = folder / row.file
        if dest.exists():
            raw = dest.read_bytes()
        else:
            print("Downloading", row.file, flush=True)
            with urlopen(row.url, timeout=180) as response:
                raw = response.read()
        if hashlib.sha256(raw).hexdigest() != row.sha256:
            raise ValueError("Archive response differs from receipt: " + row.file)
        if not dest.exists():
            dest.write_bytes(raw)
        groups.setdefault(row.group, []).append(dest)
    return groups


def read_curve(paths):
    v = pd.concat([pd.read_csv(f) for f in paths], ignore_index=True)
    v = v.query("catflags==0").sort_values("mjd").copy()
    v["dm"] = v.mag - v.groupby("oid").mag.transform("median")
    return v


def check_curves(groups, d, c):
    v = read_curve(groups["target"])
    time = Time(
        v.mjd.values,
        format="mjd",
        scale="utc",
        location=EarthLocation.from_geodetic(
            -116.863 * u.deg, 33.357 * u.deg, 1706 * u.m
        ),
    )
    v["btjd"] = (
        time.tdb + time.light_travel_time(SkyCoord(a, d0, unit="deg"))
    ).jd - 2457000
    np.testing.assert_allclose(
        v[["mjd", "mag", "magerr", "dm", "btjd"]],
        d[["mjd", "mag", "magerr", "dm", "btjd"]],
        atol=2e-7,
        rtol=0,
    )
    comp = read_curve(groups["comparison"])
    w = c.merge(comp, on=["oid", "expid", "filtercode"], validate="one_to_one")
    assert len(w) == len(c)
    np.testing.assert_allclose(w.dm_x, w.dm_y, atol=1e-8)


step = 0.2
z = np.arange(-45, 46) * step
east, north = np.meshgrid(z, z)
rr = np.hypot(east, north)


def read(path):
    with fits.open(path) as hd:
        u = hd[-1]
        w = WCS(u.header)
        x, y = w.world_to_pixel_values(
            a + east / (3600 * np.cos(np.deg2rad(d0))), d0 + north / 3600
        )
        im = map_coordinates(np.nan_to_num(u.data.astype(float)), [y, x], order=3)
        assert np.isfinite(im).all()
        im -= np.median(im[(rr > 6) & (rr < 9)])
        return im * 10 ** (0.4 * (26 - u.header["MAGZP"])), u.header["SEEING"]


def centroid(f):
    # Find a negative difference peak anywhere in a 5.5 arcsec radius, not only at the proposed origin.
    g = gaussian_filter(f, 0.8 / step)
    j = np.unravel_index(np.argmax(np.where(rr < 5.5, g, -np.inf)), rr.shape)
    wt = np.maximum(f, 0) * (np.hypot(east - east[j], north - north[j]) < 2.75)
    return (east * wt).sum() / wt.sum(), (north * wt).sum() / wt.sum()


def check_images(folder, pairs):
    for row in pairs.itertuples():
        event, _ = read(folder / row.event)
        baseline, _ = read(folder / row.baseline)
        x, y = centroid(baseline - event)
        np.testing.assert_allclose([x, y], [row.east, row.north], atol=1e-5, rtol=0)


def delta(t, t0, p):
    return (t - t0 + p / 2) % p - p / 2


def stack(t, x, trial, other):
    p, t0, d = trial
    P, T, D = other
    use = np.abs(delta(t, T, P)) > D
    frames = []
    cycles = []
    for n in np.unique(np.rint((t - t0) / p).astype(int)):
        dt = (t - (t0 + n * p)) / d
        ids = [
            use & (dt > -0.5) & (dt < 0.5),
            use & (dt > -2) & (dt < -0.9),
            use & (dt > 0.9) & (dt < 2),
        ]
        if min(i.sum() for i in ids) < max(5, 0.3 * d * 720):
            continue
        times = [np.mean(dt[i]) for i in ids]
        inside, before, after = [np.mean(x[i], axis=0) for i in ids]
        frames.append(
            before
            + (after - before) * (times[0] - times[1]) / (times[2] - times[1])
            - inside
        )
        cycles.append(n)
    return (np.mean(frames, axis=0) if frames else None), cycles


def peak(z):
    # Pixel nearest the strongest positive smooth residual, then a 3 x 3 positive centroid
    a = np.nan_to_num(z)
    y, x = np.unravel_index(np.argmax(gaussian_filter(a, 0.55)), a.shape)
    yy, xx = np.indices(a.shape)
    w = np.maximum(a, 0) * ((np.abs(yy - y) <= 1) & (np.abs(xx - x) <= 1))
    return (w * xx).sum() / w.sum(), (w * yy).sum() / w.sum()


seed_epoch, seed_P = T, P


def trapezoid(t, half, ingress):
    return np.clip((half - np.abs(t)) / ingress, 0, 1)


def fit_tess(paths):
    rows = []
    for p in sorted(f for f in paths if f.name.endswith("lc.fits")):
        with fits.open(p) as h:
            d = h[1].data
            t = d["TIME"]
            y = d["SAP_FLUX"].astype(float)
            err = d["SAP_FLUX_ERR"].astype(float)
            ok = (
                np.isfinite(t + y + err)
                & (d["QUALITY"] == 0)
                & (err > 0)
                & (abs(phase(t - 1738.71248, 0.23818244)) > 0.020)
            )
            for j in np.unique(np.rint((t[ok] - seed_epoch) / seed_P).astype(int)):
                tc = seed_epoch + j * seed_P
                use = ok & (np.abs(t - tc) < 0.18)
                if use.sum() < 85:
                    continue
                med = np.median(y[use])
                ts = t[use] - tc
                f = y[use] / med
                sig = err[use] / med

                def residual(par):
                    bias, slope, depth, offset, half, ingress = par
                    return (
                        f
                        - bias
                        - slope * ts
                        + depth * trapezoid(ts - offset, half, ingress)
                    ) / sig

                fit = least_squares(
                    residual,
                    [1.0, 0, 0.0014, 0, 0.07, 0.04],
                    bounds=(
                        [0.985, -0.05, 0, -0.04, 0.035, 0.005],
                        [1.015, 0.05, 0.01, 0.04, 0.11, 0.11],
                    ),
                    loss="soft_l1",
                )
                bias, slope, depth, offset, half, ingress = fit.x
                serr = np.sqrt(np.diag(np.linalg.pinv(fit.jac.T @ fit.jac)))[3]
                rows.append(
                    dict(
                        sector=h[0].header["SECTOR"],
                        cycle=j,
                        n=use.sum(),
                        time_btjd=tc + offset,
                        err_day=serr,
                        depth_ppm=1e6 * depth,
                        full_hours=half * 48,
                        ingress_hours=ingress * 24,
                    )
                )
    a = pd.DataFrame(rows)
    assert len(a) == 6
    X = np.column_stack([np.ones(len(a)), a.cycle])
    coef = np.linalg.lstsq(X, a.time_btjd, rcond=None)[0]
    a["resid_min"] = (a.time_btjd - X @ coef) * 1440
    err = np.sqrt(
        np.diag(np.linalg.inv(X.T @ X))
        * np.sum((a.time_btjd - X @ coef) ** 2)
        / (len(a) - 2)
    )

    np.testing.assert_allclose(
        a.time_btjd, table("eclipse-times.csv").time_btjd, rtol=0, atol=2e-5
    )
    print("TESS linear ephemeris (BTJD, d), formal errors", coef, err)


def check_tess(groups):
    fit_tess(groups["tess"])
    ref = table("tess-pixels.csv")
    short = (0.238182333577565, 1738.712374, 0.020)
    long = (P, T, 0.079466)
    for path in groups["tess"]:
        if not path.name.endswith("tp.fits"):
            continue
        with fits.open(path) as hd:
            data = hd[1].data
            ok = (data["QUALITY"] == 0) & np.isfinite(data["TIME"])
            t = data["TIME"][ok]
            x = data["FLUX"][ok].astype(float)
            for label, trial, other in [("known", short, long), ("long", long, short)]:
                image, cycles = stack(t, x, trial, other)
                cx, cy = peak(image)
                r = ref[
                    (ref.sector == hd[0].header["SECTOR"]) & (ref.signal == label)
                ].iloc[0]
                assert len(cycles) == r.n
                np.testing.assert_allclose([cx, cy], [r.x, r.y], atol=2e-5, rtol=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    opts = parser.parse_args()
    d = table("photometry.csv")
    c = table("comparisons.csv")
    pairs = table("ztf-localization.csv")
    verify(d, c, pairs)
    if opts.archive is not None:
        groups = retrieve(opts.archive)
        check_curves(groups, d, c)
        check_images(opts.archive, pairs)
        check_tess(groups)
        print("Archive checks passed")
    search(d)
    print("Offline checks passed")
