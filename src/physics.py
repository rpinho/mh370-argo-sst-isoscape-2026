"""Core oceanographic interpolation, seawater d18O, and barnacle paleothermometry physics."""

from __future__ import annotations

import numpy as np

KM_PER_DEG_LAT = 111.32


def bilinear_interp_2d(
    grid: np.ndarray,
    lat_grid: np.ndarray,
    lon_grid: np.ndarray,
    lat: np.ndarray,
    lon: np.ndarray,
) -> np.ndarray:
    """Vectorized bilinear interpolation on a regular ascending (lat_grid, lon_grid)."""
    lat = np.asarray(lat, dtype=np.float64)
    lon = np.asarray(lon, dtype=np.float64)
    lat_grid = np.asarray(lat_grid, dtype=np.float64)
    lon_grid = np.asarray(lon_grid, dtype=np.float64)

    dlat = lat_grid[1] - lat_grid[0]
    dlon = lon_grid[1] - lon_grid[0]
    if dlat <= 0 or dlon <= 0:
        raise ValueError("lat_grid and lon_grid must be strictly ascending")

    fy = (lat - lat_grid[0]) / dlat
    fx = (lon - lon_grid[0]) / dlon

    out = np.full(lat.shape, np.nan, dtype=np.float64)
    valid = (
        np.isfinite(fy)
        & np.isfinite(fx)
        & (fy >= 0.0)
        & (fy <= len(lat_grid) - 1)
        & (fx >= 0.0)
        & (fx <= len(lon_grid) - 1)
    )
    if not np.any(valid):
        return out

    iy0 = np.clip(np.floor(fy[valid]).astype(np.int64), 0, len(lat_grid) - 2)
    ix0 = np.clip(np.floor(fx[valid]).astype(np.int64), 0, len(lon_grid) - 2)
    wy = fy[valid] - iy0
    wx = fx[valid] - ix0

    v00 = grid[iy0, ix0].astype(np.float64)
    v01 = grid[iy0, ix0 + 1].astype(np.float64)
    v10 = grid[iy0 + 1, ix0].astype(np.float64)
    v11 = grid[iy0 + 1, ix0 + 1].astype(np.float64)

    val = (
        (1.0 - wy) * (1.0 - wx) * v00
        + (1.0 - wy) * wx * v01
        + wy * (1.0 - wx) * v10
        + wy * wx * v11
    )
    out[valid] = val
    return out


def nearest_interp_2d(
    grid: np.ndarray,
    lat_grid: np.ndarray,
    lon_grid: np.ndarray,
    lat: np.ndarray,
    lon: np.ndarray,
) -> np.ndarray:
    """Vectorized nearest-neighbor lookup on a regular ascending (lat_grid, lon_grid)."""
    lat = np.asarray(lat, dtype=np.float64)
    lon = np.asarray(lon, dtype=np.float64)
    dlat = float(lat_grid[1] - lat_grid[0])
    dlon = float(lon_grid[1] - lon_grid[0])
    iy = np.rint((lat - lat_grid[0]) / dlat).astype(np.int64)
    ix = np.rint((lon - lon_grid[0]) / dlon).astype(np.int64)
    out = np.full(lat.shape, np.nan, dtype=np.float64)
    valid = (
        np.isfinite(lat)
        & np.isfinite(lon)
        & (iy >= 0)
        & (iy < len(lat_grid))
        & (ix >= 0)
        & (ix < len(lon_grid))
    )
    out[valid] = grid[iy[valid], ix[valid]].astype(np.float64)
    return out


def compute_spatial_derivatives(
    sst_2d: np.ndarray, lat_grid: np.ndarray, lon_grid: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute |grad T| (C / 100 km), dT/dlat (C / deg), and Laplacian (C / deg^2)."""
    dlat = float(lat_grid[1] - lat_grid[0])
    dlon = float(lon_grid[1] - lon_grid[0])
    sst = sst_2d.astype(np.float64)

    dtdy_deg = np.full_like(sst, np.nan)
    dtdx_deg = np.full_like(sst, np.nan)
    lap = np.full_like(sst, np.nan)

    dtdy_deg[1:-1, :] = (sst[2:, :] - sst[:-2, :]) / (2.0 * dlat)
    dtdx_deg[:, 1:-1] = (sst[:, 2:] - sst[:, :-2]) / (2.0 * dlon)
    lap[1:-1, 1:-1] = (
        (sst[2:, 1:-1] - 2.0 * sst[1:-1, 1:-1] + sst[:-2, 1:-1]) / (dlat**2)
        + (sst[1:-1, 2:] - 2.0 * sst[1:-1, 1:-1] + sst[1:-1, :-2]) / (dlon**2)
    )

    cos_lat = np.cos(np.deg2rad(lat_grid))[:, None]
    dy_100km = KM_PER_DEG_LAT / 100.0
    dx_100km = (KM_PER_DEG_LAT * np.maximum(cos_lat, 0.1)) / 100.0
    grad_mag = np.hypot(dtdy_deg / dy_100km, dtdx_deg / dx_100km)
    return grad_mag, dtdy_deg, lap


def match_oisst_profiles(
    oisst_dates: np.ndarray,
    oisst_lat: np.ndarray,
    oisst_lon: np.ndarray,
    oisst_sst: np.ndarray,
    prof_dates: np.ndarray,
    prof_lat: np.ndarray,
    prof_lon: np.ndarray,
) -> dict[str, np.ndarray]:
    """Match profile (date, lat, lon) arrays to daily OISST bilinear/nearest SST and gradients."""
    date_to_idx = {str(d): i for i, d in enumerate(oisst_dates)}
    n = len(prof_dates)
    sst_bilin = np.full(n, np.nan, dtype=np.float64)
    sst_near = np.full(n, np.nan, dtype=np.float64)
    grad_mag = np.full(n, np.nan, dtype=np.float64)
    dtdy_deg = np.full(n, np.nan, dtype=np.float64)
    laplacian = np.full(n, np.nan, dtype=np.float64)

    # Group by date index so each daily derivative field is computed at most once
    by_day: dict[int, list[int]] = {}
    for i, d in enumerate(prof_dates):
        idx = date_to_idx.get(str(d))
        if idx is not None:
            by_day.setdefault(idx, []).append(i)

    for day_idx, indices in by_day.items():
        idx_arr = np.asarray(indices, dtype=np.int64)
        grid = oisst_sst[day_idx]
        lats_d = prof_lat[idx_arr]
        lons_d = prof_lon[idx_arr]
        sst_bilin[idx_arr] = bilinear_interp_2d(grid, oisst_lat, oisst_lon, lats_d, lons_d)
        sst_near[idx_arr] = nearest_interp_2d(grid, oisst_lat, oisst_lon, lats_d, lons_d)
        gmag, dy, lap = compute_spatial_derivatives(grid, oisst_lat, oisst_lon)
        grad_mag[idx_arr] = bilinear_interp_2d(gmag, oisst_lat, oisst_lon, lats_d, lons_d)
        dtdy_deg[idx_arr] = bilinear_interp_2d(dy, oisst_lat, oisst_lon, lats_d, lons_d)
        laplacian[idx_arr] = bilinear_interp_2d(lap, oisst_lat, oisst_lon, lats_d, lons_d)

    return {
        "sst_bilin": sst_bilin,
        "sst_near": sst_near,
        "grad_mag_c_per_100km": grad_mag,
        "dtdy_c_per_deg": dtdy_deg,
        "laplacian_c_per_deg2": laplacian,
    }


def salinity_to_d18o_sw(
    psal: np.ndarray,
    lat: np.ndarray | None = None,
    model: str = "legrande2006_io",
) -> np.ndarray:
    """Convert practical salinity (PSU) to seawater d18O (permil VSMOW).

    Models:
    - 'legrande2006_io': LeGrande & Schmidt (2006) Indian Ocean: 0.16 * S - 5.31
    - 'legrande2006_piecewise': Smooth cosine blend from Indian Ocean (lat >= -35)
      to Southern Ocean (lat <= -40: 0.24 * S - 8.45).
    """
    s = np.asarray(psal, dtype=np.float64)
    d18o_io = 0.16 * s - 5.31
    if model == "legrande2006_io":
        return d18o_io
    if model == "legrande2006_piecewise":
        if lat is None:
            raise ValueError("lat is required for legrande2006_piecewise")
        la = np.asarray(lat, dtype=np.float64)
        d18o_so = 0.24 * s - 8.45
        # Weight w=0 for lat >= -35, w=1 for lat <= -40
        t = np.clip((-35.0 - la) / 5.0, 0.0, 1.0)
        w = 0.5 * (1.0 - np.cos(np.pi * t))
        return (1.0 - w) * d18o_io + w * d18o_so
    raise ValueError(f"Unknown salinity-d18O model: {model}")


def barnacle_forward_d18o(
    temp_c: np.ndarray,
    d18o_sw: np.ndarray,
    model: str = "kn1982",
) -> np.ndarray:
    """Forward barnacle calcite d18O_c (permil VPDB) from ambient T (C) and d18O_sw (permil VSMOW).

    - 'kn1982': Exact inverse of Killingley & Newman (1982):
        T = 22.14 - 4.37 * (d18O_c - d18O_sw) + 0.07 * (d18O_c - d18O_sw)^2
    - 'alqattan2023_linear': Linear Lepas anatifera slope -0.23 permil/C:
        d18O_c - d18O_sw = 5.09 - 0.23 * T
    """
    t = np.asarray(temp_c, dtype=np.float64)
    dw = np.asarray(d18o_sw, dtype=np.float64)
    if model == "kn1982":
        # 0.07 x^2 - 4.37 x + (22.14 - T) = 0 -> physical root x = (4.37 - sqrt(disc)) / 0.14
        disc = 4.37**2 - 4.0 * 0.07 * (22.14 - t)
        x = np.where(disc >= 0.0, (4.37 - np.sqrt(np.maximum(disc, 0.0))) / (2.0 * 0.07), np.nan)
        return x + dw
    if model == "alqattan2023_linear":
        return (5.09 - 0.23 * t) + dw
    raise ValueError(f"Unknown barnacle model: {model}")


def barnacle_inverse_temp(
    d18o_c: np.ndarray,
    d18o_sw: np.ndarray,
    model: str = "kn1982",
) -> np.ndarray:
    """Inverse barnacle paleothermometry: T (C) from calcite d18O_c and seawater d18O_sw."""
    dc = np.asarray(d18o_c, dtype=np.float64)
    dw = np.asarray(d18o_sw, dtype=np.float64)
    x = dc - dw
    if model == "kn1982":
        return 22.14 - 4.37 * x + 0.07 * (x**2)
    if model == "alqattan2023_linear":
        return (5.09 - x) / 0.23
    raise ValueError(f"Unknown barnacle model: {model}")


def barnacle_inverse_latitude(
    d18o_c_obs: float,
    lat_profile: np.ndarray,
    d18o_c_profile: np.ndarray,
    lat_true_hint: float | None = None,
    sigma_d18o: float = 0.10,
) -> tuple[float, float]:
    """Invert observed barnacle d18O_c along a 1D meridional profile to latitude.

    Returns (lat_posterior_blind, lat_local_root):
    - lat_posterior_blind: Gaussian likelihood-weighted posterior mean over valid latitudes
      (uses NO knowledge of lat_true_hint).
    - lat_local_root: exact linear crossing of d18o_c_profile == d18o_c_obs closest to
      lat_true_hint (or closest to lat_posterior_blind if hint is None); falls back to
      argmin |diff| if no crossing exists.
    """
    valid = np.isfinite(d18o_c_profile) & np.isfinite(lat_profile)
    if not np.isfinite(d18o_c_obs) or np.sum(valid) < 3:
        return np.nan, np.nan

    la = lat_profile[valid]
    dc = d18o_c_profile[valid]
    diff = dc - d18o_c_obs

    # 1. Blind Gaussian likelihood posterior mean
    z = -0.5 * (diff / sigma_d18o) ** 2
    z -= np.max(z)
    w = np.exp(z)
    w_sum = float(np.sum(w))
    lat_post = float(np.sum(w * la) / w_sum) if w_sum > 0 else np.nan

    # 2. Local root crossing
    roots: list[float] = []
    for i in range(len(la) - 1):
        d0, d1 = diff[i], diff[i + 1]
        if d0 == 0.0:
            roots.append(float(la[i]))
        elif d0 * d1 < 0.0:
            frac = -d0 / (d1 - d0)
            roots.append(float(la[i] + frac * (la[i + 1] - la[i])))
    if diff[-1] == 0.0:
        roots.append(float(la[-1]))

    ref = lat_true_hint if (lat_true_hint is not None and np.isfinite(lat_true_hint)) else lat_post
    if roots:
        lat_local = min(roots, key=lambda r: abs(r - ref))
    else:
        lat_local = float(la[int(np.argmin(np.abs(diff)))])

    return lat_post, lat_local
