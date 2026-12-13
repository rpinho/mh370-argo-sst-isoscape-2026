# MH370 Southern Indian Ocean Argo/MEOP SST & $\delta^{18}\text{O}_{sw}$ Isoscape Audit (2026)

> **SOCIAL EMBARGO: no X/social until Ricardo's green light**
> Do NOT post anything to X, Instagram, TikTok, or any other social media, and do NOT contact any search operator, government agency, or family member.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25166560.svg)](https://doi.org/10.5281/zenodo.25166560)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

> **AI-Assistance & Peer-Review Disclosure:** Directed by Ricardo Pinho (`ORCID: 0009-0006-2744-2599`); analysis, code, and independent blind `CLEAN_ROOM` refereeing (R1 `VERDICT: ACCEPT`) were performed by AI agents; all headline numbers were reproduced bit-for-bit from an isolated fresh clone (`9/9` pytest passing; `0` diffs across `1,363` unblinded fields and `106` null-swarm fields). **Not externally peer-reviewed.**

## Overview

Barnacle $\delta^{18}\text{O}_c$ paleothermometry applied to MH370 flaperon and debris shells reconstructs drift latitudes by inverting satellite sea-surface temperature (NOAA OISST v2.1) combined with a gridded seawater oxygen-isotope climatology (NASA GISS $\delta^{18}\text{O}_{sw}$ v1.1). This repository provides a strictly pre-registered (`FREEZE.md`), blinded, float-clustered validation of **both** inputs across the exact MH370 drift window (`2014-03-08` to `2015-07-29`) and Southern Indian Ocean domain (`20°S–42°S, 50°E–115°E`) using **`7,851` Argo GDAC surface profiles (`263` unique floats)** and **`23` MEOP Southern elephant seal CTD profiles (`1` seal, qualitative spot-check)**, calibrated across **`4,500` pre-unblinding synthetic null, bias-injection, and barnacle-CV trials** (`results/pre_unblinding_null_swarm.json`).

---

## Key Verified Findings (R1 `VERDICT: ACCEPT`, Commit `87396c2a`)

- **NOAA OISST v2.1 Mean SST Bias Is Tiny (`+0.0583 °C`), Below the `0.15 °C` Practical Threshold:** Across `7,850` bilinearly matched Argo surface profiles (`263` float clusters), mean $T_{\text{in-situ}} - T_{\text{OISST}}$ is **`+0.0583 °C`** (float-clustered 95% CI **`[+0.0436, +0.0730] °C`**, RMSE `0.4655 °C`), corroborated by nearest-neighbor (`+0.0541 °C`, `n = 7,851`), delayed-mode `D` only (`+0.0581 °C`, `n = 7,835`, `262` floats, RMSE `0.4657 °C`), and the MEOP seal CTD spot-check (`-0.0320 °C`, `n = 23`, $N_c = 1$).
- **No Frontal-Gradient Mean Bias, but Strong Frontal Scatter (`2.15×` RMSE) & OI Curvature Damping:** Frontal-gradient regression shows no systematic mean bias (OLS slope `-0.0277 °C / (°C/100km)`, `p = 0.308`; Huber `-0.0099`, `p = 0.635`), but single-profile RMSE inflates **`2.15×`** from low-gradient waters (`< 0.75 °C/100km`: **`0.3802 °C`**) to strong fronts (`>= 1.50 °C/100km`: **`0.8166 °C`**, 95th pct $|\Delta T| = 1.49\,^\circ\text{C}$), surviving within-latitude-band stratification (`1.79×–2.42×`), alongside significant OI Laplacian smoothing (`-0.0366 °C / (°C/deg²)`, `p < 0.001`).
- **$\delta^{18}\text{O}_{sw}$ Isoscape Specification — Not OISST SST Bias — Dominates Barnacle Latitude Uncertainty:**
  - **SST-only shift** (Argo vs OISST, GISS fixed): **`+0.197°` (`+21.9 km`)** northward (95% CI `[+0.152°, +0.241°]`, RMSE `1.290° / 143.6 km`).
  - **$\delta^{18}\text{O}_{sw}$-only shift** (LeGrande & Schmidt 2006 Indian Ocean `0.16*S - 5.31` vs GISS v1.1, `n = 7,595`, `256` floats): **`+1.166°` (`+129.8 km`)** northward (95% CI `[+1.105°, +1.229°]`, RMSE `1.538° / 171.2 km`), driven by a `-0.1198 ‰` (`[-0.1256, -0.1138]`) mean offset.
  - **Combined shift:** **`+1.206°` (`+134.3 km`)** under KN1982 + IO (`+1.208°` under Al-Qattan 2023 linear), rising to **`+1.650°` (`+183.7 km`)** overall and **`+2.698°` (`+300.4 km`)** in `36°S–42°S` under the piecewise Indian/Southern Ocean transition (`-0.3205 ‰` offset).
  - **Epistemic Mismatch, Not a 2014–2015 Freshening Anomaly (`GRIEF.md`):** Seasonal variation across `2014-MAM` to `2015-JJA` is only `0.0146 ‰` peak-to-peak, and within-`2°×2°`-cell 2014–2015 Argo salinity variability (`0.1627 PSU`) implies temporal/eddy $\delta^{18}\text{O}_{sw}$ scatter of only `0.0260 ‰` (`0.113 °C`). The `-0.120 ‰` to `-0.321 ‰` offset is **epistemic model-specification mismatch** between GISS v1.1 and regional `S–δ¹⁸O` calibrations.
- **Strictly Blind Forward-Profile 5-Fold Float-Grouped CV (`REFEREE_R1.md`):** Eliminating `lat_true` from test-time bias evaluation reduces barnacle latitude RMSE by **`-29.9%`** for the Indian Ocean isoscape (`1.7578° → 1.2316°`; original CV `-26.7%`) and **`-38.0%`** for the piecewise isoscape (`2.2478° → 1.3934°`; original CV `-39.2%`), confirming that calibrating the isoscape offset removes the bulk of the systematic error.

| Component / Model (`n = 7,595`, 256 floats) | Mean `Δlat` (deg) | Mean `Δlat` (km) | Float-Clustered 95% CI | RMSE (deg / km) |
|---|---:|---:|---|---:|
| **SST-only (Argo vs OISST, GISS fixed)** | **+0.197°** | **+21.9 km** | `[+0.152°, +0.241°]` | `1.290° / 143.6 km` |
| **$\delta^{18}\text{O}_{sw}$-only (IO formula vs GISS)** | **+1.166°** | **+129.8 km** | `[+1.105°, +1.229°]` | `1.538° / 171.2 km` |
| **Combined (KN1982 + IO, local root)** | **+1.206°** | **+134.3 km** | `[+1.133°, +1.275°]` | `1.758° / 195.7 km` |
| Combined (Al-Qattan 2023 linear + IO) | +1.208° | +134.5 km | `[+1.141°, +1.276°]` | `1.756° / 195.5 km` |
| Combined (KN1982 + Piecewise, overall) | +1.650° | +183.7 km | `[+1.545°, +1.767°]` | `2.248° / 250.2 km` |
| Combined (KN1982 + Piecewise, `36°S–42°S`) | **+2.698°** | **+300.4 km** | — | — |
| **Blind Forward-Profile 5-Fold CV (IO)** | — | — | — | **`1.232°` (`-29.9%` RMSE)** |
| **Blind Forward-Profile 5-Fold CV (Piecewise)** | — | — | — | **`1.393°` (`-38.0%` RMSE)** |

---

## Repository Structure

- `FREEZE.md` — Pre-registration frozen strictly prior to unblinding (`cb264009`, verified unaltered).
- `ASSUMPTIONS.md` — Explicit physical, oceanographic, and statistical assumptions.
- `GRIEF.md` — Harsh self-audit covering epistemic isoscape mismatch vs salinity anomaly, near-surface depth stratification, `0.5°` OISST stride, MEOP $N_c = 1$ limitation, finite-cluster bootstrap coverage, and Apple Silicon BLAS warning audit.
- `REFEREE_R1.md` — Independent blind `CLEAN_ROOM` referee report (**`VERDICT: ACCEPT`**; fresh-clone bit-for-bit reproducibility + within-latitude-band frontal check + strictly blind forward-profile CV).
- `STATUS.md` — Summary of data acquisition, 4,500-trial pre-unblinding null swarm, and unblinded Model A/B/C results.
- `LAUNCH_FACTS.md` — Canonical verified numbers, SHA-256 checksums, and social embargo notice.
- `src/` — Public ERDDAP data fetcher (`fetch_data.py`), paleothermometry & interpolation physics (`physics.py`), float-clustered Models A/B/C (`models.py`), 4,500-trial null swarm (`null_swarm.py`), and unblinding runner (`run_unblinded.py`).
- `tests/test_pipeline.py` — `9` permanent pytest regression tests (all run without raw data).
- `results/` — Committed JSON outputs (`pre_unblinding_null_swarm.json`, `unblinded_results.json`).

---

## Quick Reproduction

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy pytest
pytest -v
```

Raw oceanographic archives (including the `17 MB` `oisst_sio_20140308_20150729.npz` grid) are omitted from git; `python -m src.fetch_data` acquires the public IFREMER Argo GDAC and EMODnet MEOP ERDDAP profiles, and placing the matching NOAA OISST v2.1 and NASA GISS $\delta^{18}\text{O}_{sw}$ v1.1 grids in `data/raw/` allows re-running `python -m src.null_swarm` and `python -m src.run_unblinded` bit-for-bit.

---

## Citation

See `CITATION.cff` or cite as:

> Pinho, R. (2026). *Pre-Registered Validation of NOAA OISST v2.1 and Seawater $\delta^{18}\text{O}_{sw}$ Isoscapes Against 2014–2015 Southern Indian Ocean Argo and MEOP Seal Profiles for MH370 Barnacle Paleothermometry* (Version 1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25166560 (Concept DOI: `10.5281/zenodo.25166559`)

## License

Licensed under [CC-BY-4.0](LICENSE).
