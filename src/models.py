"""Three independent statistical/physical models for Argo/MEOP-vs-OISST & barnacle d18O validation.

Model A: Matched space-time Argo-vs-OISST SST residual & frontal-gradient bias map.
Model B: Argo surface-salinity -> d18O_sw anomaly vs static GISS climatology.
Model C: Forward/inverse gooseneck-barnacle d18O latitude shift sensitivity & float-grouped CV.
"""

from __future__ import annotations

from typing import Callable

import numpy as np

from .physics import (
    KM_PER_DEG_LAT,
    barnacle_forward_d18o,
    barnacle_inverse_latitude,
    barnacle_inverse_temp,
    bilinear_interp_2d,
    salinity_to_d18o_sw,
)


def huber_location(x: np.ndarray, c: float = 1.345, max_iter: int = 50, tol: float = 1e-8) -> float:
    """Robust Huber M-estimator of location."""
    v = np.asarray(x, dtype=np.float64)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return np.nan
    mu = float(np.median(v))
    mad = float(np.median(np.abs(v - mu)))
    scale = 1.4826 * mad
    if scale < 1e-12:
        return float(np.mean(v))
    for _ in range(max_iter):
        r = (v - mu) / scale
        w = np.where(np.abs(r) <= c, 1.0, c / np.maximum(np.abs(r), 1e-12))
        mu_new = float(np.sum(w * v) / np.sum(w))
        if abs(mu_new - mu) < tol:
            return mu_new
        mu = mu_new
    return mu


def ols_slope(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    """Return (intercept, slope) for simple OLS y = a + b * x."""
    m = np.isfinite(x) & np.isfinite(y)
    xv, yv = x[m], y[m]
    if xv.size < 3 or np.std(xv) < 1e-12:
        return np.nan, np.nan
    xm, ym = float(np.mean(xv)), float(np.mean(yv))
    dx = xv - xm
    b = float(np.sum(dx * (yv - ym)) / np.sum(dx * dx))
    a = ym - b * xm
    return a, b


def huber_slope(x: np.ndarray, y: np.ndarray, c: float = 1.345, max_iter: int = 50) -> tuple[float, float]:
    """IRLS Huber M-regression for y = a + b * x."""
    m = np.isfinite(x) & np.isfinite(y)
    xv, yv = x[m], y[m]
    if xv.size < 3 or np.std(xv) < 1e-12:
        return np.nan, np.nan
    a, b = ols_slope(xv, yv)
    X = np.column_stack([np.ones_like(xv), xv])
    for _ in range(max_iter):
        res = yv - (a + b * xv)
        scale = 1.4826 * float(np.median(np.abs(res - np.median(res))))
        if scale < 1e-12:
            break
        r = res / scale
        w = np.where(np.abs(r) <= c, 1.0, c / np.maximum(np.abs(r), 1e-12))
        XtW = X.T * w
        beta = np.linalg.lstsq(XtW @ X, XtW @ yv, rcond=None)[0]
        if abs(beta[0] - a) + abs(beta[1] - b) < 1e-8:
            a, b = float(beta[0]), float(beta[1])
            break
        a, b = float(beta[0]), float(beta[1])
    return a, b


def cluster_bootstrap_stat(
    values: np.ndarray,
    groups: np.ndarray,
    stat_fn: Callable[[np.ndarray], float] = np.mean,
    n_boot: int = 1000,
    seed: int = 42,
) -> dict[str, float]:
    """Clustered block-bootstrap (resampling whole float platforms) for 1D statistic."""
    v = np.asarray(values, dtype=np.float64)
    g = np.asarray(groups)
    valid = np.isfinite(v)
    v = v[valid]
    g = g[valid]
    n = int(v.size)
    if n == 0:
        return {"est": np.nan, "ci_lo": np.nan, "ci_hi": np.nan, "se": np.nan, "p_two_sided": np.nan, "n": 0, "n_clusters": 0}

    uniq_g, inv = np.unique(g, return_inverse=True)
    n_clust = int(len(uniq_g))
    est = float(stat_fn(v))
    if n_clust < 2:
        return {"est": est, "ci_lo": np.nan, "ci_hi": np.nan, "se": np.nan, "p_two_sided": np.nan, "n": n, "n_clusters": n_clust}

    # Fast path for np.mean using cluster sums/counts
    rng = np.random.default_rng(seed)
    boot = np.empty(n_boot, dtype=np.float64)
    if stat_fn is np.mean:
        c_sums = np.bincount(inv, weights=v, minlength=n_clust)
        c_cnts = np.bincount(inv, minlength=n_clust).astype(np.float64)
        idx = rng.integers(0, n_clust, size=(n_boot, n_clust))
        boot = np.sum(c_sums[idx], axis=1) / np.sum(c_cnts[idx], axis=1)
    else:
        buckets = [v[inv == k] for k in range(n_clust)]
        for b in range(n_boot):
            draw = rng.integers(0, n_clust, size=n_clust)
            sample = np.concatenate([buckets[k] for k in draw])
            boot[b] = float(stat_fn(sample))

    ci_lo, ci_hi = float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))
    se = float(np.std(boot, ddof=1))
    # Two-sided bootstrap p-value for H0: stat == 0
    p_lo = float(np.mean(boot <= 0.0))
    p_hi = float(np.mean(boot >= 0.0))
    p_two = float(min(1.0, 2.0 * min(p_lo, p_hi)))
    return {
        "est": est,
        "ci_lo": ci_lo,
        "ci_hi": ci_hi,
        "se": se,
        "p_two_sided": p_two,
        "n": n,
        "n_clusters": n_clust,
    }


def cluster_bootstrap_slope(
    x: np.ndarray,
    y: np.ndarray,
    groups: np.ndarray,
    robust: bool = False,
    n_boot: int = 1000,
    seed: int = 42,
) -> dict[str, float]:
    """Clustered block-bootstrap for regression slope y ~ a + b * x."""
    xv = np.asarray(x, dtype=np.float64)
    yv = np.asarray(y, dtype=np.float64)
    g = np.asarray(groups)
    valid = np.isfinite(xv) & np.isfinite(yv)
    xv, yv, g = xv[valid], yv[valid], g[valid]
    n = int(xv.size)
    if n < 5:
        return {"slope": np.nan, "intercept": np.nan, "ci_lo": np.nan, "ci_hi": np.nan, "se": np.nan, "p_two_sided": np.nan, "n": n, "n_clusters": 0}

    fn = huber_slope if robust else ols_slope
    a_est, b_est = fn(xv, yv)
    uniq_g, inv = np.unique(g, return_inverse=True)
    n_clust = int(len(uniq_g))
    if n_clust < 2:
        return {"slope": b_est, "intercept": a_est, "ci_lo": np.nan, "ci_hi": np.nan, "se": np.nan, "p_two_sided": np.nan, "n": n, "n_clusters": n_clust}

    rng = np.random.default_rng(seed)
    boot = np.empty(n_boot, dtype=np.float64)
    if not robust:
        # Exact fast OLS sufficient statistics per cluster
        c_n = np.bincount(inv, minlength=n_clust).astype(np.float64)
        c_x = np.bincount(inv, weights=xv, minlength=n_clust)
        c_y = np.bincount(inv, weights=yv, minlength=n_clust)
        c_xx = np.bincount(inv, weights=xv * xv, minlength=n_clust)
        c_xy = np.bincount(inv, weights=xv * yv, minlength=n_clust)
        idx = rng.integers(0, n_clust, size=(n_boot, n_clust))
        sn = np.sum(c_n[idx], axis=1)
        sx = np.sum(c_x[idx], axis=1)
        sy = np.sum(c_y[idx], axis=1)
        sxx = np.sum(c_xx[idx], axis=1)
        sxy = np.sum(c_xy[idx], axis=1)
        denom = sxx - (sx * sx) / sn
        boot = np.where(denom > 1e-12, (sxy - (sx * sy) / sn) / denom, np.nan)
    else:
        bx = [xv[inv == k] for k in range(n_clust)]
        by = [yv[inv == k] for k in range(n_clust)]
        for b in range(n_boot):
            draw = rng.integers(0, n_clust, size=n_clust)
            xs = np.concatenate([bx[k] for k in draw])
            ys = np.concatenate([by[k] for k in draw])
            _, boot[b] = huber_slope(xs, ys)

    boot = boot[np.isfinite(boot)]
    ci_lo, ci_hi = float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))
    se = float(np.std(boot, ddof=1))
    p_two = float(min(1.0, 2.0 * min(float(np.mean(boot <= 0.0)), float(np.mean(boot >= 0.0)))))
    return {
        "slope": b_est,
        "intercept": a_est,
        "ci_lo": ci_lo,
        "ci_hi": ci_hi,
        "se": se,
        "p_two_sided": p_two,
        "n": n,
        "n_clusters": n_clust,
    }


def _summarize_residual(res: np.ndarray, groups: np.ndarray, n_boot: int, seed: int) -> dict:
    v = res[np.isfinite(res)]
    cb = cluster_bootstrap_stat(res, groups, stat_fn=np.mean, n_boot=n_boot, seed=seed)
    return {
        **cb,
        "median": float(np.median(v)) if v.size else np.nan,
        "huber_mean": huber_location(v),
        "std": float(np.std(v, ddof=1)) if v.size > 1 else np.nan,
        "rmse": float(np.sqrt(np.mean(v**2))) if v.size else np.nan,
        "mae": float(np.mean(np.abs(v))) if v.size else np.nan,
    }


def run_model_a(
    platforms: np.ndarray,
    lats: np.ndarray,
    lons: np.ndarray,
    temp_insitu: np.ndarray,
    sst_bilin: np.ndarray,
    sst_near: np.ndarray,
    grad_mag: np.ndarray,
    laplacian: np.ndarray,
    pres_shallow: np.ndarray | None = None,
    temp_mean: np.ndarray | None = None,
    modes: np.ndarray | None = None,
    n_boot: int = 1000,
    seed: int = 101,
) -> dict:
    """Model A: Matched space-time in-situ vs OISST residual & frontal-gradient bias map."""
    dt = temp_insitu - sst_bilin
    dt_near = temp_insitu - sst_near
    valid = np.isfinite(dt)

    out: dict = {
        "overall_bilinear": _summarize_residual(dt, platforms, n_boot=n_boot, seed=seed),
        "overall_nearest": _summarize_residual(dt_near, platforms, n_boot=n_boot, seed=seed + 1),
        "lat_bands": {},
        "lon_sectors": {},
        "frontal_regression": {
            "ols_grad_mag": cluster_bootstrap_slope(grad_mag, dt, platforms, robust=False, n_boot=n_boot, seed=seed + 2),
            "huber_grad_mag": cluster_bootstrap_slope(grad_mag, dt, platforms, robust=True, n_boot=min(n_boot, 400), seed=seed + 3),
            "ols_laplacian": cluster_bootstrap_slope(laplacian, dt, platforms, robust=False, n_boot=n_boot, seed=seed + 4),
        },
        "gradient_tertiles": {},
        "sensitivity": {},
    }

    # Latitudinal bands
    for label, lo, hi in [("20S_28S", -28.0, -20.0), ("28S_36S", -36.0, -28.0), ("36S_42S", -42.0, -36.0)]:
        m = valid & (lats >= lo) & (lats < hi if hi < -20.0 else lats <= hi)
        out["lat_bands"][label] = _summarize_residual(dt[m], platforms[m], n_boot=n_boot, seed=seed + 10)

    # Longitudinal sectors
    for label, lo, hi in [("50E_80E", 50.0, 80.0), ("80E_100E", 80.0, 100.0), ("100E_115E", 100.0, 115.0)]:
        m = valid & (lons >= lo) & (lons < hi if hi < 115.0 else lons <= hi)
        out["lon_sectors"][label] = _summarize_residual(dt[m], platforms[m], n_boot=n_boot, seed=seed + 20)

    # Frontal gradient strata: low (<0.75), medium (0.75-1.5), high (>=1.5 C/100km)
    for label, m in [
        ("low_lt_0.75", valid & np.isfinite(grad_mag) & (grad_mag < 0.75)),
        ("mid_0.75_1.50", valid & np.isfinite(grad_mag) & (grad_mag >= 0.75) & (grad_mag < 1.50)),
        ("high_ge_1.50", valid & np.isfinite(grad_mag) & (grad_mag >= 1.50)),
    ]:
        out["gradient_tertiles"][label] = _summarize_residual(dt[m], platforms[m], n_boot=n_boot, seed=seed + 30)

    # Sensitivity checks
    if pres_shallow is not None:
        m_sh = valid & (pres_shallow <= 5.0)
        m_dp = valid & (pres_shallow > 5.0) & (pres_shallow <= 10.0)
        out["sensitivity"]["depth_0_5m"] = _summarize_residual(dt[m_sh], platforms[m_sh], n_boot=n_boot, seed=seed + 40)
        out["sensitivity"]["depth_5_10m"] = _summarize_residual(dt[m_dp], platforms[m_dp], n_boot=n_boot, seed=seed + 41)
    if temp_mean is not None:
        dt_mean = temp_mean - sst_bilin
        out["sensitivity"]["mean_0_10m"] = _summarize_residual(dt_mean[valid], platforms[valid], n_boot=n_boot, seed=seed + 42)
    if modes is not None:
        m_d = valid & (modes == "D")
        out["sensitivity"]["delayed_mode_only"] = _summarize_residual(dt[m_d], platforms[m_d], n_boot=n_boot, seed=seed + 43)

    return out


def _season_label(date_str: str) -> str:
    yr = int(date_str[:4])
    mo = int(date_str[5:7])
    if mo in (3, 4, 5):
        return f"{yr}_MAM"
    if mo in (6, 7, 8):
        return f"{yr}_JJA"
    if mo in (9, 10, 11):
        return f"{yr}_SON"
    # DJF spans Dec(yr) -> Jan-Feb(yr+1)
    return "2014_15_DJF"


def run_model_b(
    platforms: np.ndarray,
    dates: np.ndarray,
    lats: np.ndarray,
    lons: np.ndarray,
    psal: np.ndarray,
    sst_oisst: np.ndarray,
    giss_lat: np.ndarray,
    giss_lon: np.ndarray,
    giss_d18o_grid: np.ndarray,
    n_boot: int = 1000,
    seed: int = 202,
) -> dict:
    """Model B: Argo surface-salinity -> d18O_sw anomaly vs static GISS climatology."""
    d18o_giss = bilinear_interp_2d(giss_d18o_grid, giss_lat, giss_lon, lats, lons)
    d18o_io = salinity_to_d18o_sw(psal, lats, model="legrande2006_io")
    d18o_pw = salinity_to_d18o_sw(psal, lats, model="legrande2006_piecewise")

    ddw_io = d18o_io - d18o_giss
    ddw_pw = d18o_pw - d18o_giss

    # Equivalent barnacle paleothermometry T bias (inferred_with_GISS - true_T):
    # If d18o_sw_true > d18o_sw_giss, barnacle d18O_c is heavier -> using GISS infers COLDER T (<0)
    dc_true_io = barnacle_forward_d18o(sst_oisst, d18o_io, model="kn1982")
    dt_sw_kn = barnacle_inverse_temp(dc_true_io, d18o_giss, model="kn1982") - sst_oisst
    dc_true_aq = barnacle_forward_d18o(sst_oisst, d18o_io, model="alqattan2023_linear")
    dt_sw_aq = barnacle_inverse_temp(dc_true_aq, d18o_giss, model="alqattan2023_linear") - sst_oisst

    valid = np.isfinite(ddw_io) & np.isfinite(sst_oisst)
    out: dict = {
        "overall_dd18o_sw_io": _summarize_residual(ddw_io[valid], platforms[valid], n_boot=n_boot, seed=seed),
        "overall_dd18o_sw_piecewise": _summarize_residual(ddw_pw[valid], platforms[valid], n_boot=n_boot, seed=seed + 1),
        "equiv_dT_sw_kn1982": _summarize_residual(dt_sw_kn[valid], platforms[valid], n_boot=n_boot, seed=seed + 2),
        "equiv_dT_sw_alqattan2023": _summarize_residual(dt_sw_aq[valid], platforms[valid], n_boot=n_boot, seed=seed + 3),
        "lat_bands_io": {},
        "lat_bands_piecewise": {},
        "seasons_io": {},
    }

    for label, lo, hi in [("20S_28S", -28.0, -20.0), ("28S_36S", -36.0, -28.0), ("36S_42S", -42.0, -36.0)]:
        m = valid & (lats >= lo) & (lats < hi if hi < -20.0 else lats <= hi)
        out["lat_bands_io"][label] = _summarize_residual(ddw_io[m], platforms[m], n_boot=n_boot, seed=seed + 10)
        out["lat_bands_piecewise"][label] = _summarize_residual(ddw_pw[m], platforms[m], n_boot=n_boot, seed=seed + 11)

    seasons = np.array([_season_label(str(d)) for d in dates])
    for s in sorted(np.unique(seasons[valid])):
        m = valid & (seasons == s)
        out["seasons_io"][str(s)] = _summarize_residual(ddw_io[m], platforms[m], n_boot=n_boot, seed=seed + 20)

    return out


def _day_of_year_rad(dates: np.ndarray) -> np.ndarray:
    from datetime import date as _date

    out = np.empty(len(dates), dtype=np.float64)
    for i, ds in enumerate(dates):
        s = str(ds)
        d = _date(int(s[:4]), int(s[5:7]), int(s[8:10]))
        doy = d.timetuple().tm_yday
        out[i] = 2.0 * np.pi * doy / 365.25
    return out


def run_model_c(
    platforms: np.ndarray,
    dates: np.ndarray,
    lats: np.ndarray,
    lons: np.ndarray,
    temp_insitu: np.ndarray,
    psal_insitu: np.ndarray,
    sst_oisst_matched: np.ndarray,
    grad_mag: np.ndarray,
    oisst_dates: np.ndarray,
    oisst_lat: np.ndarray,
    oisst_lon: np.ndarray,
    oisst_sst: np.ndarray,
    giss_lat: np.ndarray,
    giss_lon: np.ndarray,
    giss_d18o_grid: np.ndarray,
    barnacle_model: str = "kn1982",
    salinity_model: str = "legrande2006_io",
    n_boot: int = 1000,
    seed: int = 303,
) -> dict:
    """Model C: Forward/inverse barnacle d18O latitude shift sensitivity & 5-fold float-grouped CV."""
    date_to_idx = {str(d): i for i, d in enumerate(oisst_dates)}
    d18o_giss_matched = bilinear_interp_2d(giss_d18o_grid, giss_lat, giss_lon, lats, lons)
    d18o_argo = salinity_to_d18o_sw(psal_insitu, lats, model=salinity_model)

    valid = (
        np.isfinite(temp_insitu)
        & np.isfinite(d18o_argo)
        & np.isfinite(sst_oisst_matched)
        & np.isfinite(d18o_giss_matched)
        & np.isfinite(grad_mag)
    )
    idx_valid = np.where(valid)[0]
    n_val = len(idx_valid)

    # Meridional inversion grid: -42 to -20 in 0.25 deg steps
    lat_prof = np.linspace(-42.0, -20.0, 89)

    dc_combined = barnacle_forward_d18o(temp_insitu[idx_valid], d18o_argo[idx_valid], model=barnacle_model)
    dc_sst_only = barnacle_forward_d18o(temp_insitu[idx_valid], d18o_giss_matched[idx_valid], model=barnacle_model)
    dc_sw_only = barnacle_forward_d18o(sst_oisst_matched[idx_valid], d18o_argo[idx_valid], model=barnacle_model)
    dc_oisst_giss_at_pt = barnacle_forward_d18o(
        sst_oisst_matched[idx_valid], d18o_giss_matched[idx_valid], model=barnacle_model
    )
    # True calcite residual: positive means real barnacle is HEAVIER than OISST+GISS prediction
    ddc_total = dc_combined - dc_oisst_giss_at_pt

    dlat_comb_local = np.full(n_val, np.nan)
    dlat_comb_blind = np.full(n_val, np.nan)
    dlat_sst_local = np.full(n_val, np.nan)
    dlat_sw_local = np.full(n_val, np.nan)

    # Precompute meridional d18O_c profiles per valid observation for CV reuse
    merid_profiles = np.full((n_val, len(lat_prof)), np.nan, dtype=np.float64)

    for k, i in enumerate(idx_valid):
        d_idx = date_to_idx.get(str(dates[i]))
        if d_idx is None:
            continue
        lon_vec = np.full_like(lat_prof, lons[i])
        t_prof = bilinear_interp_2d(oisst_sst[d_idx], oisst_lat, oisst_lon, lat_prof, lon_vec)
        dw_prof = bilinear_interp_2d(giss_d18o_grid, giss_lat, giss_lon, lat_prof, lon_vec)
        dc_prof = barnacle_forward_d18o(t_prof, dw_prof, model=barnacle_model)
        merid_profiles[k] = dc_prof

        lat_t = float(lats[i])
        lb, ll = barnacle_inverse_latitude(float(dc_combined[k]), lat_prof, dc_prof, lat_true_hint=lat_t)
        dlat_comb_blind[k] = lb - lat_t
        dlat_comb_local[k] = ll - lat_t

        _, ll_sst = barnacle_inverse_latitude(float(dc_sst_only[k]), lat_prof, dc_prof, lat_true_hint=lat_t)
        dlat_sst_local[k] = ll_sst - lat_t

        _, ll_sw = barnacle_inverse_latitude(float(dc_sw_only[k]), lat_prof, dc_prof, lat_true_hint=lat_t)
        dlat_sw_local[k] = ll_sw - lat_t

    plat_v = platforms[idx_valid]
    lat_v = lats[idx_valid]
    lon_v = lons[idx_valid]
    grad_v = grad_mag[idx_valid]
    doy_rad = _day_of_year_rad(dates[idx_valid])

    # 5-fold float-grouped cross-validation of a ridge bias-correction surface
    uniq_floats = np.unique(plat_v)
    rng_cv = np.random.default_rng(seed + 99)
    perm_floats = rng_cv.permutation(uniq_floats)
    n_folds = min(5, len(uniq_floats))
    fold_map = {fl: idx % n_folds for idx, fl in enumerate(perm_floats)}
    fold_ids = np.array([fold_map[fl] for fl in plat_v], dtype=np.int64)

    X_raw = np.column_stack(
        [
            lat_v,
            lon_v,
            lat_v**2,
            np.sin(doy_rad),
            np.cos(doy_rad),
            grad_v,
        ]
    )
    dlat_cv_corr_local = np.full(n_val, np.nan)
    dlat_cv_corr_blind = np.full(n_val, np.nan)
    pred_ddc_oof = np.full(n_val, np.nan)

    if n_folds >= 2:
        for f in range(n_folds):
            tr = (fold_ids != f) & np.isfinite(ddc_total)
            te = (fold_ids == f) & np.isfinite(ddc_total)
            if np.sum(tr) < 10 or np.sum(te) == 0:
                continue
            mu_x = np.mean(X_raw[tr], axis=0)
            sd_x = np.maximum(np.std(X_raw[tr], axis=0), 1e-8)
            X_tr = (X_raw[tr] - mu_x) / sd_x
            X_te = (X_raw[te] - mu_x) / sd_x
            y_tr = ddc_total[tr]
            y_mean = float(np.mean(y_tr))
            # Ridge penalty lambda = 10.0 on standardized predictors
            p = X_tr.shape[1]
            beta = np.linalg.solve(X_tr.T @ X_tr + 10.0 * np.eye(p), X_tr.T @ (y_tr - y_mean))
            pred_ddc = y_mean + X_te @ beta
            pred_ddc_oof[te] = pred_ddc

            te_indices = np.where(te)[0]
            for j_local, k in enumerate(te_indices):
                dc_corr = float(dc_combined[k] - pred_ddc[j_local])
                lat_t = float(lat_v[k])
                lb, ll = barnacle_inverse_latitude(dc_corr, lat_prof, merid_profiles[k], lat_true_hint=lat_t)
                dlat_cv_corr_blind[k] = lb - lat_t
                dlat_cv_corr_local[k] = ll - lat_t

    def _deg_and_km(arr: np.ndarray, g: np.ndarray, s: int) -> dict:
        res = _summarize_residual(arr, g, n_boot=n_boot, seed=s)
        res["est_km"] = float(res["est"] * KM_PER_DEG_LAT) if np.isfinite(res["est"]) else np.nan
        res["ci_lo_km"] = float(res["ci_lo"] * KM_PER_DEG_LAT) if np.isfinite(res["ci_lo"]) else np.nan
        res["ci_hi_km"] = float(res["ci_hi"] * KM_PER_DEG_LAT) if np.isfinite(res["ci_hi"]) else np.nan
        res["rmse_km"] = float(res["rmse"] * KM_PER_DEG_LAT) if np.isfinite(res["rmse"]) else np.nan
        res["mae_km"] = float(res["mae"] * KM_PER_DEG_LAT) if np.isfinite(res["mae"]) else np.nan
        return res

    out: dict = {
        "barnacle_model": barnacle_model,
        "salinity_model": salinity_model,
        "ddc_total_permil": _summarize_residual(ddc_total, plat_v, n_boot=n_boot, seed=seed),
        "dlat_combined_local": _deg_and_km(dlat_comb_local, plat_v, seed + 1),
        "dlat_combined_blind": _deg_and_km(dlat_comb_blind, plat_v, seed + 2),
        "dlat_sst_only_local": _deg_and_km(dlat_sst_local, plat_v, seed + 3),
        "dlat_sw_only_local": _deg_and_km(dlat_sw_local, plat_v, seed + 4),
        "cv_5fold_corrected_local": _deg_and_km(dlat_cv_corr_local, plat_v, seed + 5),
        "cv_5fold_corrected_blind": _deg_and_km(dlat_cv_corr_blind, plat_v, seed + 6),
        "lat_bands_combined_local": {},
        "lat_bands_sst_only_local": {},
        "lat_bands_sw_only_local": {},
    }

    # CV improvement metrics
    m_cv = np.isfinite(dlat_comb_local) & np.isfinite(dlat_cv_corr_local)
    if np.any(m_cv):
        rmse_raw = float(np.sqrt(np.mean(dlat_comb_local[m_cv] ** 2)))
        rmse_cv = float(np.sqrt(np.mean(dlat_cv_corr_local[m_cv] ** 2)))
        mae_raw = float(np.mean(np.abs(dlat_comb_local[m_cv])))
        mae_cv = float(np.mean(np.abs(dlat_cv_corr_local[m_cv])))
        out["cv_5fold_summary"] = {
            "rmse_raw_deg": rmse_raw,
            "rmse_cv_deg": rmse_cv,
            "rmse_reduction_pct": float(100.0 * (rmse_raw - rmse_cv) / max(rmse_raw, 1e-12)),
            "mae_raw_deg": mae_raw,
            "mae_cv_deg": mae_cv,
            "mae_reduction_pct": float(100.0 * (mae_raw - mae_cv) / max(mae_raw, 1e-12)),
            "oof_r2_ddc": float(
                1.0
                - np.sum((ddc_total[m_cv] - pred_ddc_oof[m_cv]) ** 2)
                / max(np.sum((ddc_total[m_cv] - np.mean(ddc_total[m_cv])) ** 2), 1e-12)
            ),
        }

    for label, lo, hi in [("20S_28S", -28.0, -20.0), ("28S_36S", -36.0, -28.0), ("36S_42S", -42.0, -36.0)]:
        m = (lat_v >= lo) & (lat_v < hi if hi < -20.0 else lat_v <= hi)
        out["lat_bands_combined_local"][label] = _deg_and_km(dlat_comb_local[m], plat_v[m], seed + 10)
        out["lat_bands_sst_only_local"][label] = _deg_and_km(dlat_sst_local[m], plat_v[m], seed + 11)
        out["lat_bands_sw_only_local"][label] = _deg_and_km(dlat_sw_local[m], plat_v[m], seed + 12)

    return out
