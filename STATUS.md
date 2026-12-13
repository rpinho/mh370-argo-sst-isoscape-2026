# Lane Status — `mh370_argo_seal_sst` (Lead #55)

**Last Updated (UTC):** 2026-12-13T20:38:00Z  
**Repository:** `rpinho/mh370-argo-sst-isoscape-2026`  
**Social Embargo:** STRICTLY PRIVATE (MH370 lane — zero external posts/outreach)  
**Pre-Unblinding Freeze Commit:** `cb2640093e444eb79c8f5f8094008bb9837e2871`

## 1. Real Public Datasets Acquired (`2014-03-08` to `2015-07-29`, `20°S–42°S, 50°E–115°E`)
- **Argo GDAC (`0–10 dbar`, IFREMER ERDDAP `ArgoFloats`):** `30,260` raw rows → `28,068` QC-passed → **`7,851` profiles** across **`263` unique floats** (`7,655` valid salinity, `7,836` delayed-mode `D`).
- **MEOP Seal CTD (`0–10 dbar`, EMODnet Physics ERDDAP `EP_ERD_MEO_ALLP_AL_PP_GLO`):** **`23` QC-passed profiles** from **`1` Southern elephant seal** (`00044070`, `2014-07-25` to `2014-08-09`, `39°S–42°S, 87°E–90°E`; spot-check only, $N_{\text{clusters}} = 1$).
- **NOAA OISST v2.1 (SIO):** `509` daily slices (`0.5° × 0.5°`, `oisst_sio_20140308_20150729.npz`).
- **NASA GISS $\delta^{18}\text{O}_{sw}$ v1.1 (LeGrande & Schmidt 2006):** Static `1.0° × 1.0°` climatology (`giss_d18o_sio.npz`).

## 2. Pre-Unblinding Verification (Before Commit `cb26400`)
- **Pytest (`tests/test_pipeline.py`):** **`9/9 PASSED`** (`0.28s` on M4).
- **4,500 Synthetic Trials (`results/pre_unblinding_null_swarm.json`, `14.4s` on M4):**
  - 1,500 zero-bias AR(1) ($\rho=0.65$) null trials: float-clustered Type-I error `7.47%` (mean T), `6.27%` (frontal slope), `7.20%` (mean $\delta^{18}\text{O}_{sw}$) vs **`33.33%`** naive unclustered.
  - 1,500 planted bias-injection trials: recovery error `< 0.002 °C`, `< 0.0025` slope, `< 0.0004 ‰`; power **`100%`** at $|\Delta T| \ge 0.25\,^\circ\text{C}$, $|\beta_{\nabla T}| \ge 0.15$, $|\Delta\delta_w| \ge 0.05\text{ ‰}$.
  - 1,500 synthetic barnacle latitude-shift & 5-fold float-grouped CV trials: zero-bias null `-0.0014° (-0.15 km)`, no CV overfitting; planted bias (`-0.40 °C, +0.10 ‰`) recovers `-1.468° (-163.5 km)` with `100%` CV RMSE improvement (`1.651° → 0.736°`).

## 3. Unblinded Results (`results/unblinded_results.json`, `22.57s` on M4)

### Model A — Matched Space-Time Argo/MEOP vs OISST v2.1 SST & Frontal Bias
| Subset | `n` (`clusters`) | Mean `T_insitu - T_OISST` (°C) | Float-Clustered 95% CI | Median / Huber (°C) | RMSE (°C) |
|---|---:|---:|---|---:|---:|
| **Argo Overall (bilinear)** | 7,850 (263) | **+0.0583** | `[+0.0436, +0.0730]` | `+0.0725 / +0.0681` | **0.4655** |
| Argo Overall (nearest) | 7,851 (263) | +0.0541 | `[+0.0385, +0.0703]` | `+0.0650 / +0.0627` | 0.4928 |
| Argo Delayed-Mode `D` only | 7,835 (262) | +0.0581 | `[+0.0429, +0.0727]` | `+0.0723 / +0.0679` | 0.4657 |
| Argo `20°S–28°S` | 3,342 | +0.0926 | `[+0.0716, +0.1127]` | — | 0.4079 |
| Argo `28°S–36°S` (7th-Arc core) | 2,718 | +0.0392 | `[+0.0164, +0.0649]` | — | 0.4654 |
| Argo `36°S–42°S` (Frontal) | 1,790 | +0.0231 | `[-0.0055, +0.0546]` | — | 0.5573 |
| Low gradient (`<0.75 °C/100km`) | 4,562 | +0.0660 | `[+0.0502, +0.0822]` | — | 0.3802 |
| High gradient (`>=1.50 °C/100km`) | 545 | +0.0326 | `[-0.0489, +0.1206]` | — | **0.8166** |
| **MEOP Seal CTD (`39°S–42°S`)** | 23 (1) | **-0.0320** | N/A ($N_c=1$) | `-0.0438` | 0.2735 |

- **Frontal-gradient regression:** OLS slope `-0.0277 °C / (°C/100km)` (`[-0.0765, +0.0206]`, `p = 0.308`); Huber slope `-0.0099` (`[-0.0551, +0.0325]`, `p = 0.635`) → **NO systematic frontal-gradient mean bias**.
- **OI Laplacian smoothing ($\nabla^2 T$):** OLS slope **`-0.0366 °C / (°C/deg²)`** (`[-0.0436, -0.0295]`, `p < 0.001`) → real curvature damping of warm/cold eddy cores, plus **2.15× RMSE inflation** in strong fronts (`0.380 → 0.817 °C`, 95th pct `|ΔT| = 1.49 °C`).
- **Pre-registered decision (Model A):** Mean OISST bias (`+0.058 °C`) is **below** the `0.15 °C` practical threshold.

### Model B — Argo Surface Salinity → $\delta^{18}\text{O}_{sw}$ vs Static GISS Climatology
- **Indian Ocean `0.16*S - 5.31` vs GISS v1.1 (`n = 7,619`, 257 floats):** **`-0.1198 ‰`** (`[-0.1256, -0.1138]`, equiv `ΔT = +0.5227 °C` KN1982 / `+0.5208 °C` Al-Qattan 2023).
- **Piecewise Indian/Southern Ocean vs GISS v1.1:** **`-0.1803 ‰`** overall (`[-0.1912, -0.1695]`), reaching **`-0.3205 ‰`** (`[-0.3361, -0.3036]`) in `36°S–42°S` (MEOP spot-check: `-0.050 ‰` IO / `-0.397 ‰` piecewise).
- **Critical `GRIEF.md` Audit:** Seasonal variation across `2014-MAM` to `2015-JJA` is only **`0.0146 ‰` peak-to-peak** (`-0.1132` to `-0.1278 ‰`), and within-`2°×2°`-cell 2014–2015 Argo salinity variability (`std = 0.1627 PSU`) implies temporal/eddy $\delta^{18}\text{O}_{sw}$ scatter of only **`0.0260 ‰` (`0.113 °C`)**. Therefore, the `-0.120 ‰` (`-0.321 ‰` in `36°S–42°S`) offset is **epistemic model-specification mismatch** between GISS v1.1 (`mean +0.469 ‰`) and published regional `S–δ¹⁸O` formulas (`+0.349 ‰`), NOT a 2014–2015 ocean freshening anomaly!

### Model C — Forward/Inverse Barnacle $\delta^{18}\text{O}$ Latitude Shift & 5-Fold Float-Grouped CV (`n = 7,595`, 256 floats)
| Component / Model | Mean `Δlat` (deg) | Mean `Δlat` (km) | 95% CI (deg) | RMSE (deg / km) |
|---|---:|---:|---|---:|
| **SST-only (Argo vs OISST, GISS fixed)** | **+0.197°** | **+21.9 km** | `[+0.152°, +0.241°]` | `1.290° / 143.6 km` |
| **$\delta^{18}\text{O}_{sw}$-only (IO formula vs GISS)** | **+1.166°** | **+129.8 km** | `[+1.105°, +1.229°]` | `1.538° / 171.2 km` |
| **Combined (KN1982 + IO, local root)** | **+1.206°** | **+134.3 km** | `[+1.133°, +1.275°]` | `1.758° / 195.7 km` |
| Combined (KN1982 + IO, blind posterior) | +0.985° | +109.7 km | `[+0.913°, +1.057°]` | `1.556° / 173.2 km` |
| Combined (Al-Qattan 2023 linear + IO) | +1.208° | +134.5 km | `[+1.141°, +1.276°]` | `1.756° / 195.5 km` |
| Combined (KN1982 + Piecewise, overall) | +1.650° | +183.7 km | `[+1.545°, +1.767°]` | `2.248° / 250.2 km` |
| Combined (KN1982 + Piecewise, `36°S–42°S`) | **+2.698°** | **+300.4 km** | — | — |
| **5-Fold Float-Grouped CV Corrected (IO)** | **+0.046°** | **+5.2 km** | `[-0.006°, +0.101°]` | **`1.289°` (`-26.7%` RMSE)** |
| **5-Fold Float-Grouped CV Corrected (Piecewise)** | **+0.052°** | **+5.7 km** | `[-0.020°, +0.126°]` | **`1.368°` (`-39.2%` RMSE)** |

## 4. Scientific Conclusion
1. **NOAA OISST v2.1 is well-calibrated in the mean** across the 2014–2015 SIO (`+0.058 °C`, `22 km` barnacle latitude shift; no frontal-gradient mean bias; corroborated by MEOP seal CTD `-0.032 °C`), **but** exhibits strong mesoscale/frontal scatter (`RMSE = 0.817 °C` in fronts `>= 1.5 °C/100km`, `144 km` single-barnacle SST RMSE) and significant OI Laplacian curvature damping (`p < 0.001`).
2. **Real 2014–2015 temporal salinity variability is tiny** (`0.026 ‰` std → `0.11 °C`), **whereas epistemic uncertainty in the $\delta^{18}\text{O}_{sw}$ isoscape** (GISS v1.1 vs regional `S–δ¹⁸O` calibrations) is **6×–14× larger** (`-0.120` to `-0.321 ‰` → **`130–300 km`** systematic barnacle latitude shift!), making $\delta^{18}\text{O}_{sw}$ isoscape specification — not OISST SST bias — the dominant systematic uncertainty in SIO barnacle paleothermometry.
