# Pre-Unblinding Analysis Freeze (`FREEZE.md`)

**Status:** FROZEN BEFORE UNBLINDING REAL 2014–2015 ARGO / MEOP vs OISST / GISS RESIDUALS  
**Lane:** `mh370_argo_seal_sst` (Lead #55)  
**Blinding Protocol:** No Argo-vs-OISST temperature residual, no Argo-salinity-vs-GISS $\delta^{18}\text{O}_{sw}$ anomaly, and no barnacle latitude-shift statistic has been computed on real 2014–2015 data prior to this git commit.

## 1. Frozen Datasets & QC Criteria
1. **NOAA OISST v2.1 (SIO subset):** `data/raw/oisst_sio_20140308_20150729.npz` — 509 daily slices (`2014-03-08` to `2015-07-29`), `0.5° × 0.5°` grid (`44.875°S–9.875°S, 45.125°E–115.125°E`).
2. **NASA GISS Gridded $\delta^{18}\text{O}_{sw}$ v1.1 (LeGrande & Schmidt 2006):** `data/raw/giss_d18o_sio.npz` — static `1.0° × 1.0°` climatology (`45.5°S–9.5°S, 44.5°E–115.5°E`).
3. **Argo GDAC Surface Profiles (`0–10 dbar`):** `data/raw/argo_sio_20140308_20150729.npz` fetched from IFREMER ERDDAP `ArgoFloats` (`20°S–42°S, 50°E–115°E`, `2014-03-08` to `2015-07-29`).
   - QC rule: `position_qc in {1, 2}`; prefer delayed/adjusted (`data_mode in {D, A}`, `*_adjusted_qc in {1, 2}`), else raw (`*_qc in {1, 2}`); physical bounds `0 <= pres <= 10 dbar`, `-2 <= temp <= 35 °C`, `30 <= psal <= 40 PSU`.
   - Metadata verified blind: **7,851 unique profiles**, **263 unique floats**, **7,655 valid salinity**, **7,836 delayed-mode (`D`)**.
4. **MEOP Seal CTD Surface Profiles (`0–10 dbar`):** `data/raw/meop_sio_20140308_20150729.npz` fetched from EMODnet Physics ERDDAP `EP_ERD_MEO_ALLP_AL_PP_GLO` (same domain/window/QC).
   - Metadata verified blind: **23 unique profiles**, **1 Southern elephant seal** (`00044070`, `2014-07-25` to `2014-08-09`). Treated strictly as an independent corroborating spot-check ($N_{\text{clusters}} = 1$).

## 2. Frozen Three-Model Specification (`src/models.py`, `src/physics.py`, `src/run_unblinded.py`)
- **Model A (SST & Frontal-Gradient Bias):** Matched space-time bilinear (primary) and nearest-neighbor (sensitivity) residual $\Delta T = T_{\text{Argo}} - T_{\text{OISST}}$; domain-wide, latitudinal bands (`20°S–28°S`, `28°S–36°S`, `36°S–42°S`), longitudinal sectors (`50°E–80°E`, `80°E–100°E`, `100°E–115°E`), gradient strata (`<0.75`, `0.75–1.50`, `>=1.50 °C/100km`), OLS & Huber IRLS frontal-gradient slope vs $|\nabla T|$ and Laplacian $\nabla^2 T$; depth (`0–5 m` vs `5–10 m`, `0–10 m` mean) and delayed-mode-only sensitivities; independent MEOP Seal CTD cross-check.
- **Model B (Salinity → $\delta^{18}\text{O}_{sw}$ Anomaly vs GISS):** $\Delta\delta_w = \delta^{18}\text{O}_{sw,\text{Argo}}(S) - \delta^{18}\text{O}_{sw,\text{GISS}}$ under LeGrande & Schmidt (2006) Indian Ocean relation ($0.16 S - 5.31$, primary) and smooth Indian/Southern Ocean piecewise blend ($0.24 S - 8.45$ south of `40°S`, sensitivity); equivalent barnacle paleothermometry temperature offset under both Killingley & Newman (1982) quadratic and Al-Qattan et al. (2023) linear ($-0.23\text{ ‰ }^\circ\text{C}^{-1}$); latitudinal and seasonal breakdowns.
- **Model C (Barnacle $\delta^{18}\text{O}$ Latitude Shift & 5-Fold Float-Grouped CV):** Exact forward/inverse meridional barnacle latitude shift $\Delta\phi = \hat{\phi}_{\text{OISST+GISS}} - \phi_{\text{true}}$ (both local-root and zero-hint Gaussian posterior mean) decomposed into SST-only, $\delta^{18}\text{O}_{sw}$-only, and combined effects; 5-fold float-grouped ridge CV (`lambda = 10.0` on standardized `[lat, lon, lat^2, sin(doy), cos(doy), |grad T|]`) evaluating out-of-sample latitude RMSE/MAE reduction; sensitivities under piecewise $\delta^{18}\text{O}_{sw}$ and Al-Qattan et al. (2023) calibration.
- **Inference Rule:** All CIs and two-sided p-values use float-clustered block bootstrap (`n_boot = 1000`, resampling whole `platform_number`s).

## 3. Pre-Unblinding Gate Verification (`results/pre_unblinding_null_swarm.json`)
- **Pytest regression suite (`tests/test_pipeline.py`):** `9/9 PASSED` in `0.28s`.
- **4,500 Synthetic Trials Completed Blind (`14.4s` on M4):**
  - 1,500 zero-bias AR(1) ($\rho=0.65$) null trials: float-clustered Type-I error `7.47%` (mean T), `6.27%` (frontal slope), `7.20%` (mean $\delta^{18}\text{O}_{sw}$) vs catastrophic **`33.33%`** for naive unclustered inference.
  - 1,500 planted bias-injection trials (6 regimes): recovery bias `< 0.002 °C`, `< 0.0025` slope, `< 0.0004 ‰`; power **`100%`** at $|\Delta T| \ge 0.25\,^\circ\text{C}$, $|\beta_{\nabla T}| \ge 0.15$, $|\Delta\delta_w| \ge 0.05\text{ ‰}$ (`95.6%–96.4%` at $|\Delta T|=0.10\,^\circ\text{C}$).
  - 1,500 synthetic barnacle latitude-shift & 5-fold CV trials: zero-bias null yields `mean_dlat = -0.0014° (-0.15 km)` with no CV overfitting (`0.736°` vs `0.731°` raw RMSE); planted bias (`-0.40 °C, +0.10 ‰`) recovers `-1.468° (-163.5 km)` and CV cuts held-out RMSE from `1.651°` to `0.736°` in `100%` of trials.

## 4. Pre-Registered Decision Thresholds
- **Practically meaningful SST or frontal bias:** Float-clustered 95% CI excludes `0` AND magnitude $|\Delta T| \ge 0.15\,^\circ\text{C}$ (or frontal shift $\ge 0.20\,^\circ\text{C}$ in `|\nabla T| >= 1.5 °C/100km`).
- **Practically meaningful barnacle latitude shift:** Float-clustered 95% CI excludes `0` AND $|\Delta\phi| \ge 0.25^\circ$ (`~28 km`), OR 5-fold float-grouped CV reduces held-out latitude RMSE by `>= 5%`.
