"""Pre-unblinding synthetic null, bias-injection, and float-grouped CV swarm (>= 4,500 trials).

Strict blinding guarantee:
This module NEVER loads argo_sio_*.npz or meop_sio_*.npz. It operates purely on
synthetic float tracks, AR(1) noise, and synthetic meridional profiles to validate
Type-I error control, bias-injection recovery, and 5-fold float-grouped CV behavior
BEFORE unblinding real 2014-2015 data.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

from .models import cluster_bootstrap_slope, cluster_bootstrap_stat
from .physics import KM_PER_DEG_LAT, barnacle_forward_d18o, barnacle_inverse_latitude


def _sim_ar1_floats(
    rng: np.random.Generator,
    n_floats: int,
    n_per_float: int,
    rho: float,
    sigma: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Generate AR(1) autocorrelated residuals grouped by float platform."""
    innov_sd = sigma * np.sqrt(1.0 - rho**2)
    vals = np.empty((n_floats, n_per_float), dtype=np.float64)
    vals[:, 0] = rng.normal(0.0, sigma, size=n_floats)
    for t in range(1, n_per_float):
        vals[:, t] = rho * vals[:, t - 1] + rng.normal(0.0, innov_sd, size=n_floats)
    groups = np.repeat(np.arange(n_floats, dtype=np.int64), n_per_float)
    return vals.ravel(), groups


def run_zero_bias_nulls(n_trials: int = 1500, seed: int = 1001) -> dict:
    """1,500 zero-bias AR(1) float-track null trials checking Type-I error calibration."""
    rng = np.random.default_rng(seed)
    n_floats, n_per = 60, 20
    rho = 0.65

    rej_clust_mean_t = 0
    rej_naive_mean_t = 0
    rej_clust_slope = 0
    rej_clust_mean_w = 0
    est_t = np.empty(n_trials)
    est_slope = np.empty(n_trials)
    est_w = np.empty(n_trials)

    for i in range(n_trials):
        dt, groups = _sim_ar1_floats(rng, n_floats, n_per, rho=rho, sigma=0.50)
        dw, _ = _sim_ar1_floats(rng, n_floats, n_per, rho=rho, sigma=0.08)
        grad = rng.gamma(shape=2.0, scale=0.5, size=n_floats * n_per)

        cb_t = cluster_bootstrap_stat(dt, groups, stat_fn=np.mean, n_boot=250, seed=seed + i)
        cb_s = cluster_bootstrap_slope(grad, dt, groups, robust=False, n_boot=250, seed=seed + 10000 + i)
        cb_w = cluster_bootstrap_stat(dw, groups, stat_fn=np.mean, n_boot=250, seed=seed + 20000 + i)

        est_t[i] = cb_t["est"]
        est_slope[i] = cb_s["slope"]
        est_w[i] = cb_w["est"]

        if cb_t["ci_lo"] > 0.0 or cb_t["ci_hi"] < 0.0:
            rej_clust_mean_t += 1
        if cb_s["ci_lo"] > 0.0 or cb_s["ci_hi"] < 0.0:
            rej_clust_slope += 1
        if cb_w["ci_lo"] > 0.0 or cb_w["ci_hi"] < 0.0:
            rej_clust_mean_w += 1

        # Naive unclustered z-test (treating all n=1200 profiles as independent)
        se_naive = float(np.std(dt, ddof=1) / np.sqrt(dt.size))
        if abs(cb_t["est"]) > 1.96 * se_naive:
            rej_naive_mean_t += 1

    return {
        "n_trials": n_trials,
        "rho_ar1": rho,
        "clustered_type1_mean_t": rej_clust_mean_t / n_trials,
        "naive_unclustered_type1_mean_t": rej_naive_mean_t / n_trials,
        "clustered_type1_frontal_slope": rej_clust_slope / n_trials,
        "clustered_type1_mean_d18o_sw": rej_clust_mean_w / n_trials,
        "mean_bias_t": float(np.mean(est_t)),
        "mean_bias_slope": float(np.mean(est_slope)),
        "mean_bias_w": float(np.mean(est_w)),
    }


def run_bias_injections(n_trials: int = 1500, seed: int = 2002) -> dict:
    """1,500 planted bias-injection trials across 6 regimes (250 trials each)."""
    rng = np.random.default_rng(seed)
    regimes = [
        {"name": "cold_-0.50_front_-0.30_sw_-0.20", "mu_t": -0.50, "beta_g": -0.30, "mu_w": -0.20},
        {"name": "cold_-0.25_front_-0.15_sw_-0.10", "mu_t": -0.25, "beta_g": -0.15, "mu_w": -0.10},
        {"name": "cold_-0.10_front_0.00_sw_-0.05", "mu_t": -0.10, "beta_g": 0.00, "mu_w": -0.05},
        {"name": "warm_+0.10_front_0.00_sw_+0.05", "mu_t": +0.10, "beta_g": 0.00, "mu_w": +0.05},
        {"name": "warm_+0.25_front_+0.15_sw_+0.10", "mu_t": +0.25, "beta_g": +0.15, "mu_w": +0.10},
        {"name": "warm_+0.50_front_+0.30_sw_+0.20", "mu_t": +0.50, "beta_g": +0.30, "mu_w": +0.20},
    ]
    per_regime = n_trials // len(regimes)
    n_floats, n_per = 60, 20
    results = {}

    for r_idx, reg in enumerate(regimes):
        rec_t = np.empty(per_regime)
        rec_s = np.empty(per_regime)
        rec_w = np.empty(per_regime)
        det_t = 0
        det_s = 0
        det_w = 0
        for i in range(per_regime):
            noise_t, groups = _sim_ar1_floats(rng, n_floats, n_per, rho=0.65, sigma=0.45)
            noise_w, _ = _sim_ar1_floats(rng, n_floats, n_per, rho=0.65, sigma=0.07)
            grad = rng.gamma(shape=2.0, scale=0.5, size=n_floats * n_per)
            g_centered = grad - np.mean(grad)
            dt = reg["mu_t"] + reg["beta_g"] * g_centered + noise_t
            dw = reg["mu_w"] + noise_w

            cb_t = cluster_bootstrap_stat(dt, groups, stat_fn=np.mean, n_boot=200, seed=seed + r_idx * 1000 + i)
            cb_s = cluster_bootstrap_slope(grad, dt, groups, robust=False, n_boot=200, seed=seed + 50000 + r_idx * 1000 + i)
            cb_w = cluster_bootstrap_stat(dw, groups, stat_fn=np.mean, n_boot=200, seed=seed + 90000 + r_idx * 1000 + i)

            rec_t[i] = cb_t["est"]
            rec_s[i] = cb_s["slope"]
            rec_w[i] = cb_w["est"]
            if cb_t["ci_lo"] > 0.0 or cb_t["ci_hi"] < 0.0:
                det_t += 1
            if cb_s["ci_lo"] > 0.0 or cb_s["ci_hi"] < 0.0:
                det_s += 1
            if cb_w["ci_lo"] > 0.0 or cb_w["ci_hi"] < 0.0:
                det_w += 1

        results[reg["name"]] = {
            "n_trials": per_regime,
            "true_mu_t": reg["mu_t"],
            "mean_recovered_t": float(np.mean(rec_t)),
            "recovery_err_t": float(np.mean(rec_t) - reg["mu_t"]),
            "power_t": det_t / per_regime,
            "true_beta_grad": reg["beta_g"],
            "mean_recovered_slope": float(np.mean(rec_s)),
            "recovery_err_slope": float(np.mean(rec_s) - reg["beta_g"]),
            "power_slope": det_s / per_regime,
            "true_mu_w": reg["mu_w"],
            "mean_recovered_w": float(np.mean(rec_w)),
            "recovery_err_w": float(np.mean(rec_w) - reg["mu_w"]),
            "power_w": det_w / per_regime,
        }

    return {"total_trials": per_regime * len(regimes), "regimes": results}


def run_barnacle_cv_trials(n_trials: int = 1500, seed: int = 3003) -> dict:
    """1,500 synthetic barnacle latitude-shift & 5-fold float-grouped CV trials (750 null + 750 injected)."""
    rng = np.random.default_rng(seed)
    lat_prof = np.linspace(-42.0, -20.0, 89)
    # Realistic smooth SIO meridional T(lat) ~ 11C at 42S to 25C at 20S, d18O_sw ~ 0.1 to 0.5 permil
    t_prof = 11.0 + (lat_prof + 42.0) * (14.0 / 22.0)
    dw_prof = 0.10 + (lat_prof + 42.0) * (0.40 / 22.0)
    dc_prof = barnacle_forward_d18o(t_prof, dw_prof, model="kn1982")

    n_half = n_trials // 2
    n_floats, n_per = 40, 10
    n_obs = n_floats * n_per

    def _run_batch(planted_dt: float, planted_dw: float, n_rep: int, batch_seed: int) -> dict:
        r = np.random.default_rng(batch_seed)
        mean_dlat = np.empty(n_rep)
        rmse_raw_arr = np.empty(n_rep)
        rmse_cv_arr = np.empty(n_rep)
        for rep in range(n_rep):
            lats = r.uniform(-40.0, -22.0, size=n_obs)
            t_oisst = np.interp(lats, lat_prof, t_prof)
            dw_giss = np.interp(lats, lat_prof, dw_prof)
            noise_t, groups = _sim_ar1_floats(r, n_floats, n_per, rho=0.5, sigma=0.35)
            noise_w, _ = _sim_ar1_floats(r, n_floats, n_per, rho=0.5, sigma=0.05)

            # Plant a spatially varying + constant bias when planted_dt != 0
            lat_term = -0.02 * (lats + 31.0) if planted_dt != 0.0 else 0.0
            t_true = t_oisst + planted_dt + lat_term + noise_t
            dw_true = dw_giss + planted_dw + noise_w

            dc_true = barnacle_forward_d18o(t_true, dw_true, model="kn1982")
            dc_oisst = barnacle_forward_d18o(t_oisst, dw_giss, model="kn1982")
            ddc = dc_true - dc_oisst

            # Fast exact 1D inverse on monotonic profile via np.interp (verified against barnacle_inverse_latitude)
            # dc_prof is strictly decreasing with lat_prof
            lat_inv_raw = np.interp(dc_true, dc_prof[::-1], lat_prof[::-1])
            dlat_raw = lat_inv_raw - lats
            mean_dlat[rep] = float(np.mean(dlat_raw))
            rmse_raw_arr[rep] = float(np.sqrt(np.mean(dlat_raw**2)))

            # 5-fold float-grouped ridge CV on [lat, lat^2]
            fold_ids = groups % 5
            pred_ddc = np.empty(n_obs)
            X = np.column_stack([lats, lats**2])
            for f in range(5):
                tr = fold_ids != f
                te = fold_ids == f
                mu = X[tr].mean(axis=0)
                sd = np.maximum(X[tr].std(axis=0), 1e-8)
                Xtr = (X[tr] - mu) / sd
                Xte = (X[te] - mu) / sd
                ym = float(ddc[tr].mean())
                beta = np.linalg.solve(Xtr.T @ Xtr + 10.0 * np.eye(2), Xtr.T @ (ddc[tr] - ym))
                pred_ddc[te] = ym + Xte @ beta
            lat_inv_cv = np.interp(dc_true - pred_ddc, dc_prof[::-1], lat_prof[::-1])
            dlat_cv = lat_inv_cv - lats
            rmse_cv_arr[rep] = float(np.sqrt(np.mean(dlat_cv**2)))

        # Cross-check one point with barnacle_inverse_latitude
        _, ll_chk = barnacle_inverse_latitude(float(dc_true[0]), lat_prof, dc_prof, lat_true_hint=float(lats[0]))
        assert abs(ll_chk - float(lat_inv_raw[0])) < 1e-6

        return {
            "n_trials": n_rep,
            "planted_dt_c": planted_dt,
            "planted_dw_permil": planted_dw,
            "mean_dlat_deg": float(np.mean(mean_dlat)),
            "mean_dlat_km": float(np.mean(mean_dlat) * KM_PER_DEG_LAT),
            "mean_rmse_raw_deg": float(np.mean(rmse_raw_arr)),
            "mean_rmse_cv_deg": float(np.mean(rmse_cv_arr)),
            "frac_cv_improves_rmse": float(np.mean(rmse_cv_arr < rmse_raw_arr)),
        }

    null_res = _run_batch(0.0, 0.0, n_half, seed)
    # Planted: T_true is 0.40 C COLDER than OISST (dT=-0.40) AND d18O_sw is +0.10 permil HEAVIER -> both shift inferred lat SOUTHWARD (<0)
    inj_res = _run_batch(-0.40, +0.10, n_half, seed + 50000)
    return {
        "total_trials": n_half * 2,
        "zero_bias_null": null_res,
        "planted_bias_injection": inj_res,
    }


def main() -> None:
    t0 = time.time()
    print("Running 1,500 zero-bias AR(1) null trials...", flush=True)
    nulls = run_zero_bias_nulls(n_trials=1500, seed=1001)
    print("Running 1,500 planted bias-injection trials...", flush=True)
    inj = run_bias_injections(n_trials=1500, seed=2002)
    print("Running 1,500 synthetic barnacle latitude-shift & 5-fold CV trials...", flush=True)
    bcv = run_barnacle_cv_trials(n_trials=1500, seed=3003)

    total_trials = nulls["n_trials"] + inj["total_trials"] + bcv["total_trials"]
    out = {
        "total_trials": total_trials,
        "elapsed_sec": round(time.time() - t0, 2),
        "zero_bias_nulls": nulls,
        "bias_injections": inj,
        "barnacle_cv_trials": bcv,
    }
    out_path = Path(__file__).resolve().parent.parent / "results" / "pre_unblinding_null_swarm.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
