"""
Statistics for SHmax orientations.

SHmax is an axis, so 0 deg and 180 deg are the same orientation (170 and 10 deg are
only 20 deg apart, but their arithmetic mean is 90 deg). To get a correct mean the
angles are doubled, averaged as unit vectors and the result is halved again.
R (0..1) is the length of the mean vector: 1 = all parallel, 0 = no preferred direction.
"""

from __future__ import annotations

import numpy as np

# Simple quality weights = 1 / angular uncertainty of the WSM quality class (deg).
QUALITY_WEIGHTS = {"A": 1 / 15, "B": 1 / 20, "C": 1 / 25}

# Below this R the mean vector is numerically zero (e.g. 0 and 90 deg) and has no direction.
R_UNDEFINED = 1e-9


def axial_mean(azimuths, weights=None) -> dict:
    """Return axial mean orientation, mean resultant length R and circular std.

    Parameters
    ----------
    azimuths : array-like of SHmax azimuths in degrees (0-180, NaN ignored)
    weights  : optional array-like of non-negative weights (same length)

    Returns
    -------
    dict with keys n, mean_deg (0-180), R (0-1), circ_std_deg

    mean_deg is NaN if the orientations cancel out (R = 0). A small but non-zero R still
    returns a mean, so check R or rayleigh_test_axial() before interpreting it.
    """
    a = np.asarray(azimuths, dtype=float)
    w = np.ones_like(a) if weights is None else np.asarray(weights, dtype=float)
    ok = np.isfinite(a) & np.isfinite(w)
    a, w = a[ok], w[ok]
    if a.size == 0:
        return {"n": 0, "mean_deg": np.nan, "R": np.nan, "circ_std_deg": np.nan}

    doubled = np.deg2rad(2.0 * a)
    C = np.sum(w * np.cos(doubled)) / np.sum(w)
    S = np.sum(w * np.sin(doubled)) / np.sum(w)
    R = float(np.hypot(C, S))
    if R < R_UNDEFINED:
        return {"n": int(a.size), "mean_deg": np.nan, "R": 0.0, "circ_std_deg": np.inf}
    mean = (np.rad2deg(np.arctan2(S, C)) / 2.0) % 180.0
    # circular standard deviation of the doubled angles, halved back to axial degrees
    circ_std = np.rad2deg(np.sqrt(-2.0 * np.log(min(R, 1.0)))) / 2.0
    return {"n": int(a.size), "mean_deg": float(mean), "R": R, "circ_std_deg": float(circ_std)}


def rayleigh_test_axial(azimuths) -> dict:
    """Rayleigh test for a preferred orientation, applied to doubled angles.

    H0: orientations are uniformly distributed (no preferred SHmax orientation).
    Uses the approximation of Zar (2010) for the p-value. The test assumes independent
    records. WSM records are spatially clustered, so the p-value is far too small for a
    region; use spatial_block_bootstrap() to judge a regional mean.
    """
    a = np.asarray(azimuths, dtype=float)
    a = a[np.isfinite(a)]
    n = a.size
    if n < 2:
        return {"n": n, "Z": np.nan, "p_value": np.nan}
    R = axial_mean(a)["R"]
    Z = n * R ** 2
    p = np.exp(-Z) * (1 + (2 * Z - Z ** 2) / (4 * n)
                      - (24 * Z - 132 * Z ** 2 + 76 * Z ** 3 - 9 * Z ** 4) / (288 * n ** 2))
    return {"n": n, "Z": float(Z), "p_value": float(max(min(p, 1.0), 0.0))}


def bootstrap_axial_mean_ci(azimuths, n_boot: int = 2000, seed: int = 42) -> tuple:
    """95 % bootstrap confidence interval of the axial mean (degrees, 0-180).

    Records are resampled one by one, i.e. treated as independent. This is too optimistic
    for clustered records, see spatial_block_bootstrap().

    The interval is computed on deviations from the full-sample mean to avoid the
    0/180 wrap-around problem.
    """
    a = np.asarray(azimuths, dtype=float)
    a = a[np.isfinite(a)]
    if a.size < 5:
        return (np.nan, np.nan)
    rng = np.random.default_rng(seed)
    m0 = axial_mean(a)["mean_deg"]
    devs = []
    for _ in range(n_boot):
        m = axial_mean(rng.choice(a, a.size, replace=True))["mean_deg"]
        devs.append(((m - m0 + 90) % 180) - 90)          # signed difference in (-90, 90]
    lo, hi = np.percentile(devs, [2.5, 97.5])
    return ((m0 + lo) % 180, (m0 + hi) % 180)


def _block_codes(lon, lat, block_km):
    """Number of the block_km x block_km block (equal-area projection) of every record."""
    from pyproj import Transformer

    x, y = Transformer.from_crs(4326, 3035, always_xy=True).transform(np.asarray(lon, float),
                                                                      np.asarray(lat, float))
    cells = np.floor(np.column_stack([x, y]) / (block_km * 1000)).astype(int)
    return np.unique(cells, axis=0, return_inverse=True)[1].ravel()


def spatial_block_bootstrap(azimuths, lon, lat, block_km: float = 200.0, n_boot: int = 2000,
                            seed: int = 42) -> dict:
    """95 % intervals of the axial mean and of R from resampling whole spatial blocks.

    Neighbouring records often have similar orientations. Resampling blocks that are larger
    than the correlation length keeps this dependence, so the interval is wider and more
    realistic than the one of bootstrap_axial_mean_ci().
    """
    a = np.asarray(azimuths, dtype=float)
    ok = np.isfinite(a)
    a = a[ok]
    code = _block_codes(np.asarray(lon)[ok], np.asarray(lat)[ok], block_km)
    n_blocks = int(code.max()) + 1
    z = np.exp(2j * np.deg2rad(a))
    sums = np.bincount(code, z.real, n_blocks) + 1j * np.bincount(code, z.imag, n_blocks)
    counts = np.bincount(code, minlength=n_blocks)
    pick = np.random.default_rng(seed).integers(0, n_blocks, size=(n_boot, n_blocks))
    total = sums[pick].sum(axis=1)
    m0 = axial_mean(a)["mean_deg"]
    dev = (np.rad2deg(np.angle(total)) / 2 - m0 + 90) % 180 - 90
    lo, hi = np.percentile(dev, [2.5, 97.5])
    r_lo, r_hi = np.percentile(np.abs(total) / counts[pick].sum(axis=1), [2.5, 97.5])
    return {"block_km": block_km, "n_blocks": n_blocks, "mean_deg": m0,
            "ci95_low": (m0 + lo) % 180, "ci95_high": (m0 + hi) % 180,
            "ci95_width": hi - lo, "R_low": r_lo, "R_high": r_hi}


def orientation_similarity_by_distance(azimuths, lon, lat, edges_km):
    """Mean cos(2 * angle difference) of record pairs per distance class.

    1 = parallel, 0 = unrelated. Independent records would give R^2 at every distance.
    """
    import pandas as pd
    from pyproj import Transformer

    a = np.deg2rad(2 * np.asarray(azimuths, dtype=float))
    x, y = Transformer.from_crs(4326, 3035, always_xy=True).transform(np.asarray(lon, float),
                                                                      np.asarray(lat, float))
    i, j = np.triu_indices(len(a), 1)
    d = np.hypot(x[i] - x[j], y[i] - y[j]) / 1000
    c = np.cos(a[i] - a[j])
    rows = [{"from_km": lo, "to_km": hi, "n_pairs": int(((d >= lo) & (d < hi)).sum()),
             "similarity": float(c[(d >= lo) & (d < hi)].mean())}
            for lo, hi in zip(edges_km[:-1], edges_km[1:])]
    return pd.DataFrame(rows)


def orientation_summary(df, group_col: str | None = None, weighted: bool = False):
    """Axial statistics for the whole DataFrame or per group (records with azimuth only).

    Returns a pandas DataFrame with n, mean_deg, R, circ_std_deg, rayleigh p-value and
    a 95 % bootstrap CI of the mean.
    """
    import pandas as pd

    d = df[df["AZI"].notna()]
    groups = [("All", d)] if group_col is None else list(d.groupby(group_col, observed=True))
    rows = []
    for name, sub in groups:
        if len(sub) == 0:
            continue
        w = sub["QUALITY"].astype(str).map(QUALITY_WEIGHTS).values if weighted else None
        st = axial_mean(sub["AZI"].values, w)
        # bootstrap CI only for the unweighted mean (keeps the method simple)
        ci = (np.nan, np.nan) if weighted else bootstrap_axial_mean_ci(sub["AZI"].values)
        ray = rayleigh_test_axial(sub["AZI"].values)
        rows.append({"group": name, **st, "ci95_low": ci[0], "ci95_high": ci[1],
                     "rayleigh_p": ray["p_value"]})
    return pd.DataFrame(rows).set_index("group").round(3)


def gridded_axial_means(df, cell_deg: float = 1.0, min_n: int = 5):
    """Axial mean SHmax per regular lon/lat grid cell (simple binning).

    Only cells with at least ``min_n`` records are returned. This is a deliberately
    simple illustration of spatial variability; it is NOT the WSM smoothing algorithm
    (e.g. Ziegler & Heidbach) used for official mean-SHmax grids.
    """
    import pandas as pd

    d = df[df["AZI"].notna()].copy()
    d["cell_lon"] = np.floor(d["LON"] / cell_deg) * cell_deg + cell_deg / 2
    d["cell_lat"] = np.floor(d["LAT"] / cell_deg) * cell_deg + cell_deg / 2
    rows = []
    for (lon, lat), sub in d.groupby(["cell_lon", "cell_lat"]):
        if len(sub) < min_n:
            continue
        st = axial_mean(sub["AZI"].values)
        rows.append({"cell_lon": lon, "cell_lat": lat, **st,
                     "rayleigh_p": rayleigh_test_axial(sub["AZI"].values)["p_value"]})
    return pd.DataFrame(rows)


def azimuth_to_compass(az: float) -> str:
    """Describe an axial azimuth with a two-sided compass label, e.g. 147 -> 'NW-SE'."""
    if not np.isfinite(az):
        return "n/a"
    labels = ["N-S", "NNE-SSW", "NE-SW", "ENE-WSW", "E-W", "WNW-ESE", "NW-SE", "NNW-SSE"]
    return labels[int(((az % 180) + 11.25) // 22.5) % 8]
