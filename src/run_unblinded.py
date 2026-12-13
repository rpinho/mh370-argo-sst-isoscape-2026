"""Frozen unblinding pipeline for 2014-2015 SIO Argo + MEOP vs OISST v2.1 & barnacle d18O.

DO NOT EXECUTE BEFORE FREEZE.md IS COMMITTED TO GIT AND PRE-UNBLINDING NULL SWARM PASSES.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

from .models import run_model_a, run_model_b, run_model_c
from .physics import match_oisst_profiles


def run_all(base_dir: Path, n_boot: int = 1000) -> dict:
    t0 = time.time()
    raw_dir = base_dir / "data" / "raw"

    oisst = np.load(raw_dir / "oisst_sio_20140308_20150729.npz", allow_pickle=True)
    giss = np.load(raw_dir / "giss_d18o_sio.npz", allow_pickle=True)
    argo = np.load(raw_dir / "argo_sio_20140308_20150729.npz", allow_pickle=True)
    meop = np.load(raw_dir / "meop_sio_20140308_20150729.npz", allow_pickle=True)

    oisst_dates = oisst["dates"]
    oisst_lat = oisst["lat"]
    oisst_lon = oisst["lon"]
    oisst_sst = oisst["sst"]

    giss_lat = giss["lat"]
    giss_lon = giss["lon"]
    giss_d18o = giss["d18o_sw"]

    # Match Argo to OISST
    argo_match = match_oisst_profiles(
        oisst_dates,
        oisst_lat,
        oisst_lon,
        oisst_sst,
        argo["date"],
        argo["lat"],
        argo["lon"],
    )

    # Model A: Argo vs OISST SST & frontal-gradient bias
    model_a_argo = run_model_a(
        platforms=argo["platform"],
        lats=argo["lat"],
        lons=argo["lon"],
        temp_insitu=argo["temp_shallow"],
        sst_bilin=argo_match["sst_bilin"],
        sst_near=argo_match["sst_near"],
        grad_mag=argo_match["grad_mag_c_per_100km"],
        laplacian=argo_match["laplacian_c_per_deg2"],
        pres_shallow=argo["pres_shallow"],
        temp_mean=argo["temp_mean"],
        modes=argo["mode"],
        n_boot=n_boot,
        seed=101,
    )

    # Independent MEOP Seal CTD cross-check (Model A & Model B)
    meop_match = match_oisst_profiles(
        oisst_dates,
        oisst_lat,
        oisst_lon,
        oisst_sst,
        meop["date"],
        meop["lat"],
        meop["lon"],
    )
    model_a_meop = run_model_a(
        platforms=meop["platform"],
        lats=meop["lat"],
        lons=meop["lon"],
        temp_insitu=meop["temp_shallow"],
        sst_bilin=meop_match["sst_bilin"],
        sst_near=meop_match["sst_near"],
        grad_mag=meop_match["grad_mag_c_per_100km"],
        laplacian=meop_match["laplacian_c_per_deg2"],
        pres_shallow=meop["pres_shallow"],
        n_boot=n_boot,
        seed=151,
    )

    # Model B: Argo salinity -> d18O_sw vs GISS climatology
    model_b_argo = run_model_b(
        platforms=argo["platform"],
        dates=argo["date"],
        lats=argo["lat"],
        lons=argo["lon"],
        psal=argo["psal_shallow"],
        sst_oisst=argo_match["sst_bilin"],
        giss_lat=giss_lat,
        giss_lon=giss_lon,
        giss_d18o_grid=giss_d18o,
        n_boot=n_boot,
        seed=202,
    )
    model_b_meop = run_model_b(
        platforms=meop["platform"],
        dates=meop["date"],
        lats=meop["lat"],
        lons=meop["lon"],
        psal=meop["psal_shallow"],
        sst_oisst=meop_match["sst_bilin"],
        giss_lat=giss_lat,
        giss_lon=giss_lon,
        giss_d18o_grid=giss_d18o,
        n_boot=n_boot,
        seed=252,
    )

    # Model C: Forward/inverse barnacle d18O latitude shift & 5-fold float-grouped CV
    model_c_kn_io = run_model_c(
        platforms=argo["platform"],
        dates=argo["date"],
        lats=argo["lat"],
        lons=argo["lon"],
        temp_insitu=argo["temp_shallow"],
        psal_insitu=argo["psal_shallow"],
        sst_oisst_matched=argo_match["sst_bilin"],
        grad_mag=argo_match["grad_mag_c_per_100km"],
        oisst_dates=oisst_dates,
        oisst_lat=oisst_lat,
        oisst_lon=oisst_lon,
        oisst_sst=oisst_sst,
        giss_lat=giss_lat,
        giss_lon=giss_lon,
        giss_d18o_grid=giss_d18o,
        barnacle_model="kn1982",
        salinity_model="legrande2006_io",
        n_boot=n_boot,
        seed=303,
    )
    # Sensitivity 1: Piecewise Indian/Southern Ocean salinity-d18O relation
    model_c_kn_pw = run_model_c(
        platforms=argo["platform"],
        dates=argo["date"],
        lats=argo["lat"],
        lons=argo["lon"],
        temp_insitu=argo["temp_shallow"],
        psal_insitu=argo["psal_shallow"],
        sst_oisst_matched=argo_match["sst_bilin"],
        grad_mag=argo_match["grad_mag_c_per_100km"],
        oisst_dates=oisst_dates,
        oisst_lat=oisst_lat,
        oisst_lon=oisst_lon,
        oisst_sst=oisst_sst,
        giss_lat=giss_lat,
        giss_lon=giss_lon,
        giss_d18o_grid=giss_d18o,
        barnacle_model="kn1982",
        salinity_model="legrande2006_piecewise",
        n_boot=n_boot,
        seed=304,
    )
    # Sensitivity 2: Linear Al-Qattan et al. (2023) Lepas anatifera slope (-0.23 permil/C)
    model_c_aq_io = run_model_c(
        platforms=argo["platform"],
        dates=argo["date"],
        lats=argo["lat"],
        lons=argo["lon"],
        temp_insitu=argo["temp_shallow"],
        psal_insitu=argo["psal_shallow"],
        sst_oisst_matched=argo_match["sst_bilin"],
        grad_mag=argo_match["grad_mag_c_per_100km"],
        oisst_dates=oisst_dates,
        oisst_lat=oisst_lat,
        oisst_lon=oisst_lon,
        oisst_sst=oisst_sst,
        giss_lat=giss_lat,
        giss_lon=giss_lon,
        giss_d18o_grid=giss_d18o,
        barnacle_model="alqattan2023_linear",
        salinity_model="legrande2006_io",
        n_boot=n_boot,
        seed=305,
    )

    return {
        "elapsed_sec": round(time.time() - t0, 2),
        "n_boot": n_boot,
        "model_a_argo": model_a_argo,
        "model_a_meop": model_a_meop,
        "model_b_argo": model_b_argo,
        "model_b_meop": model_b_meop,
        "model_c_primary_kn1982_io": model_c_kn_io,
        "model_c_sens_kn1982_piecewise": model_c_kn_pw,
        "model_c_sens_alqattan2023_io": model_c_aq_io,
    }


def main() -> None:
    base_dir = Path(__file__).resolve().parent.parent
    res = run_all(base_dir, n_boot=1000)
    out_path = base_dir / "results" / "unblinded_results.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(res, indent=2) + "\n")
    print(f"Saved unblinded results to {out_path} in {res['elapsed_sec']}s")
    print("Headline Model A (Argo - OISST):", json.dumps(res["model_a_argo"]["overall_bilinear"], indent=2))
    print("Headline Model A Frontal Slope:", json.dumps(res["model_a_argo"]["frontal_regression"]["ols_grad_mag"], indent=2))
    print("Headline Model B (d18O_sw Argo - GISS):", json.dumps(res["model_b_argo"]["overall_dd18o_sw_io"], indent=2))
    print("Headline Model C (Combined dlat local):", json.dumps(res["model_c_primary_kn1982_io"]["dlat_combined_local"], indent=2))
    print("Headline Model C (CV summary):", json.dumps(res["model_c_primary_kn1982_io"].get("cv_5fold_summary", {}), indent=2))


if __name__ == "__main__":
    main()
