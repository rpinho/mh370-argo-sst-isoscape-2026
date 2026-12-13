"""Permanent pytest regression suite for mh370_argo_seal_sst."""

from __future__ import annotations

import numpy as np
import pytest

from src.models import (
    cluster_bootstrap_slope,
    cluster_bootstrap_stat,
    huber_location,
    huber_slope,
    ols_slope,
)
from src.physics import (
    barnacle_forward_d18o,
    barnacle_inverse_latitude,
    barnacle_inverse_temp,
    bilinear_interp_2d,
    compute_spatial_derivatives,
    salinity_to_d18o_sw,
)


def test_bilinear_interp_exact_on_affine_plane() -> None:
    """Bilinear interpolation must be exact to machine precision on any affine function f(lat, lon)."""
    lat_g = np.linspace(-45.0, -10.0, 71)
    lon_g = np.linspace(45.0, 115.0, 141)
    LON, LAT = np.meshgrid(lon_g, lat_g)
    grid = 3.2 + 0.65 * LAT - 0.12 * LON

    q_lat = np.array([-41.23, -33.77, -25.11, -20.0])
    q_lon = np.array([52.4, 88.91, 104.33, 115.0])
    got = bilinear_interp_2d(grid, lat_g, lon_g, q_lat, q_lon)
    exp = 3.2 + 0.65 * q_lat - 0.12 * q_lon
    np.testing.assert_allclose(got, exp, atol=1e-12)


def test_bilinear_interp_out_of_bounds_is_nan() -> None:
    lat_g = np.array([-40.0, -30.0, -20.0])
    lon_g = np.array([50.0, 60.0, 70.0])
    grid = np.ones((3, 3))
    got = bilinear_interp_2d(grid, lat_g, lon_g, np.array([-41.0, -19.0, -30.0]), np.array([60.0, 60.0, 71.0]))
    assert np.all(np.isnan(got))


def test_spatial_derivatives_affine_and_quadratic() -> None:
    lat_g = np.linspace(-40.0, -20.0, 41)  # 0.5 deg
    lon_g = np.linspace(50.0, 90.0, 81)  # 0.5 deg
    LON, LAT = np.meshgrid(lon_g, lat_g)
    # T = 0.8 * LAT + 0.2 * LAT^2 -> dT/dlat = 0.8 + 0.4*LAT, Laplacian = 0.4
    grid = 0.8 * LAT + 0.2 * (LAT**2)
    gmag, dtdy, lap = compute_spatial_derivatives(grid, lat_g, lon_g)
    np.testing.assert_allclose(dtdy[1:-1, :], 0.8 + 0.4 * LAT[1:-1, :], atol=1e-10)
    np.testing.assert_allclose(lap[1:-1, 1:-1], 0.4, atol=1e-9)
    assert np.all(gmag[1:-1, 1:-1] > 0.0)


@pytest.mark.parametrize("model", ["kn1982", "alqattan2023_linear"])
def test_barnacle_forward_inverse_roundtrip(model: str) -> None:
    """Forward and inverse barnacle paleothermometry must invert to 1e-11 C."""
    temps = np.linspace(5.0, 30.0, 26)
    dw = np.linspace(-0.2, 0.8, 26)
    dc = barnacle_forward_d18o(temps, dw, model=model)
    t_rec = barnacle_inverse_temp(dc, dw, model=model)
    np.testing.assert_allclose(t_rec, temps, atol=1e-11)


def test_barnacle_latitude_shift_sign_conventions() -> None:
    """Regression test locking down physical sign conventions for SST & d18O_sw shifts.

    In the Southern Indian Ocean, temperature increases northward (as lat goes from -42 to -20).
    1. If real ocean is WARMER than OISST (T_true > T_oisst), barnacle d18O_c is LOWER ->
       matching against colder OISST shifts inferred latitude NORTHWARD (dlat > 0).
    2. If real ocean is HEAVIER/SALTIER in d18O_sw than GISS (dw_true > dw_giss), barnacle
       d18O_c is HIGHER -> matching against lighter GISS shifts inferred latitude SOUTHWARD (dlat < 0).
    """
    lat_prof = np.linspace(-42.0, -20.0, 89)
    t_prof = 10.0 + (lat_prof + 42.0) * 0.7  # warmer northward
    dw_prof = np.full_like(lat_prof, 0.40)
    dc_prof = barnacle_forward_d18o(t_prof, dw_prof, model="kn1982")

    lat_true = -32.0
    t_oisst = float(np.interp(lat_true, lat_prof, t_prof))
    dw_giss = 0.40

    # Case 1: real ocean +0.5 C warmer than OISST -> northward shift (> 0)
    dc_warm = float(barnacle_forward_d18o(t_oisst + 0.5, dw_giss, model="kn1982"))
    lb1, ll1 = barnacle_inverse_latitude(dc_warm, lat_prof, dc_prof, lat_true_hint=lat_true)
    assert ll1 > lat_true
    assert lb1 > lat_true
    np.testing.assert_allclose(ll1 - lat_true, 0.5 / 0.7, atol=1e-3)

    # Case 2: real seawater +0.10 permil heavier than GISS -> southward shift (< 0)
    dc_salty = float(barnacle_forward_d18o(t_oisst, dw_giss + 0.10, model="kn1982"))
    lb2, ll2 = barnacle_inverse_latitude(dc_salty, lat_prof, dc_prof, lat_true_hint=lat_true)
    assert ll2 < lat_true
    assert lb2 < lat_true


def test_salinity_to_d18o_piecewise_smooth_boundaries() -> None:
    """Piecewise Indian/Southern Ocean model must match IO north of 35S and SO south of 40S."""
    s = np.array([35.0, 35.0, 35.0])
    lat = np.array([-30.0, -37.5, -41.0])
    io = salinity_to_d18o_sw(s, lat, model="legrande2006_io")
    pw = salinity_to_d18o_sw(s, lat, model="legrande2006_piecewise")
    np.testing.assert_allclose(pw[0], io[0], atol=1e-12)
    np.testing.assert_allclose(pw[2], 0.24 * 35.0 - 8.45, atol=1e-12)
    assert min(pw[0], pw[2]) <= pw[1] <= max(pw[0], pw[2])


def test_huber_resists_gross_outliers() -> None:
    """Huber location and slope must remain accurate under 5% extreme outliers."""
    rng = np.random.default_rng(7)
    x = rng.normal(0.0, 1.0, size=200)
    y = 0.25 + 0.40 * x + rng.normal(0.0, 0.05, size=200)
    y[:10] += 50.0  # 5% extreme outliers
    mu_h = huber_location(y - 0.40 * x)
    assert abs(mu_h - 0.25) < 0.03
    _, b_h = huber_slope(x, y)
    _, b_ols = ols_slope(x, y)
    assert abs(b_h - 0.40) < 0.03
    assert abs(b_ols - 0.40) > abs(b_h - 0.40)


def test_cluster_bootstrap_detects_planted_bias_and_tracks_cluster_se() -> None:
    """Float-clustered bootstrap must recover planted mean & slope with wider SE under autocorrelation."""
    rng = np.random.default_rng(99)
    n_floats, n_per = 50, 20
    # Shared float-level random effect induces strong intra-cluster correlation
    float_eff = rng.normal(0.0, 0.5, size=n_floats)
    vals = np.repeat(float_eff, n_per) + rng.normal(0.30, 0.1, size=n_floats * n_per)
    groups = np.repeat(np.arange(n_floats), n_per)

    cb = cluster_bootstrap_stat(vals, groups, stat_fn=np.mean, n_boot=500, seed=12)
    naive_se = float(np.std(vals, ddof=1) / np.sqrt(vals.size))
    # Cluster SE must be much larger than naive SE (~sqrt(20) ~ 4.4x)
    assert cb["se"] > 3.0 * naive_se
    assert abs(cb["est"] - 0.30) < 0.20

    # Slope recovery test
    x = rng.uniform(0.0, 3.0, size=n_floats * n_per)
    y = -0.25 * x + rng.normal(0.0, 0.1, size=n_floats * n_per)
    cs = cluster_bootstrap_slope(x, y, groups, robust=False, n_boot=300, seed=13)
    assert abs(cs["slope"] - (-0.25)) < 0.03
    assert cs["ci_hi"] < 0.0
