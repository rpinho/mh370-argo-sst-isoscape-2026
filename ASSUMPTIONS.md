# Implicit Assumptions Audit (`ASSUMPTIONS.md`)

Every implicit assumption in the `mh370_argo_seal_sst` pipeline is enumerated below, along with either its mathematical/numerical proof or a concrete counterexample / sensitivity test.

## 1. Depth Alignment: Argo 0–10 dbar Bulk Temperature vs Satellite Foundation SST & Barnacle Depth
- **Assumption:** Shallowest QC-passed Argo CTD temperature in `0–10 dbar` (typically `~2–6 m`) represents the mixed-layer temperature experienced by neustonic gooseneck barnacles (*Lepas anatifera*, `0–1 m` on floating debris) and is comparable to NOAA OISST v2.1 (which calibrates satellite IR/microwave skin retrievals to in-situ buoy/ship bulk SST at `~0.2–1 m`).
- **Potential failure mode (counterexample):** Under calm summer daytime winds, diurnal warm layers can heat the top `0–2 m` by `+0.3` to `+1.0 °C` relative to `5–10 m`, producing a cold bias (`T_Argo - T_OISST < 0`) that is purely vertical stratification rather than an OISST error.
- **Test / Verification:** Model A explicitly splits profiles into `0–5 dbar` vs `5–10 dbar` and compares `temp_shallow` vs `temp_mean(0–10 m)`. Any true vertical stratification bias must manifest as a systematic difference between `0–5 dbar` and `5–10 dbar` residuals.

## 2. OISST Grid Subsampling (`0.5°` Stride) & Bilinear Interpolation Error
- **Assumption:** The raw public OISST file `oisst_sio_20140308_20150729.npz` has `0.5° × 0.5°` spatial resolution (`lat: -44.875..-9.875`, `lon: 45.125..115.125`). Bilinear interpolation accurately estimates OISST at exact Argo coordinates without introducing systematic warm/cold bias.
- **Proof & Counterexample:** Bilinear interpolation is exact to machine precision on any affine plane (`tests/test_pipeline.py::test_bilinear_interp_exact_on_affine_plane`), so it has zero bias on constant-gradient fronts. However, across curved fronts (nonzero Laplacian $\nabla^2 T$), bilinear interpolation and OI smoothing systematically damp extrema by $\propto \frac{1}{8} h^2 \nabla^2 T$.
- **Test / Verification:** Model A compares bilinear vs nearest-neighbor interpolation AND explicitly regresses $\Delta T$ against both $|\nabla T|$ and the 2D Laplacian $\nabla^2 T$.

## 3. Intra-Float Temporal & Spatial Autocorrelation
- **Assumption:** Sequential 10-day cycles from the same Argo float are NOT independent observations (they sample the same water mass / eddy / sensor calibration offset).
- **Counterexample (proven numerically in `src/null_swarm.py`):** Under AR(1) intra-float correlation $\rho = 0.65$ with 60 floats × 20 profiles, naive unclustered z-tests suffer catastrophic Type-I error inflation (false-positive rate far above nominal 5%), whereas float-clustered block bootstrap (resampling whole `platform_number`s) restores nominal ~5% Type-I error.
- **Test / Verification:** All confidence intervals and p-values in Models A, B, and C use float-clustered block bootstrap (`cluster_bootstrap_stat` / `cluster_bootstrap_slope`), and Model C cross-validation is strictly float-grouped (5-fold CV by `platform_number`).

## 4. Indian Ocean Salinity–$\delta^{18}\text{O}_{sw}$ Linear Relation
- **Assumption:** In-situ seawater $\delta^{18}\text{O}_{sw}$ in the Southern Indian Ocean (`20°S–42°S, 50°E–115°E`) is well-approximated by LeGrande & Schmidt (2006) Indian Ocean linear regression: $\delta^{18}\text{O}_{sw} = 0.16 \cdot S - 5.31$.
- **Counterexample / Boundary Regime:** South of the Subtropical Front (~`35°S–40°S`), Subantarctic / Southern Ocean waters exhibit a steeper salinity–$\delta^{18}\text{O}_{sw}$ slope (`0.24 * S - 8.45` in LeGrande & Schmidt 2006). Applying the pure Indian Ocean slope at `36°S–42°S` could systematically overestimate $\delta^{18}\text{O}_{sw}$ relative to Southern Ocean water masses (and relative to the GISS gridded field, which blends regional regressions!).
- **Test / Verification:** Model B and Model C run BOTH `legrande2006_io` (pure Indian Ocean) AND `legrande2006_piecewise` (smooth cosine transition from Indian Ocean north of `35°S` to Southern Ocean south of `40°S`), disclosing any discrepancy in `GRIEF.md` and `STATUS.md`.

## 5. Barnacle Calcite Paleothermometry Calibration (`kn1982` vs `alqattan2023_linear`)
- **Assumption:** *Lepas anatifera* calcite $\delta^{18}\text{O}_c$ responds to ambient $(T, \delta^{18}\text{O}_{sw})$ via the Killingley & Newman (1982) quadratic equation $T = 22.14 - 4.37(\delta_c - \delta_w) + 0.07(\delta_c - \delta_w)^2$ (local slope $\partial \delta_c/\partial T \approx -0.229\text{ ‰ }^\circ\text{C}^{-1}$ at $18^\circ\text{C}$).
- **Proof & Counterexample:** Exact forward/inverse round-trip identity is verified to $10^{-11}\,^\circ\text{C}$ in `tests/test_pipeline.py::test_barnacle_forward_inverse_roundtrip`. Because *Lepas anatifera* is a stalked barnacle rather than a balanomorph, Al-Qattan et al. (2023) derived a *Lepas*-specific linear slope ($\approx -0.23\text{ ‰ }^\circ\text{C}^{-1}$). Note that any constant species vital-effect offset cancels identically in $\Delta \delta_c = \delta_{c,\text{in-situ}} - \delta_{c,\text{OISST+GISS}}$; only the **slope** $b = \partial \delta_c / \partial T$ affects the relative weighting of $\Delta T$ vs $\Delta \delta_w$.
- **Test / Verification:** Model C runs BOTH `kn1982` (quadratic) and `alqattan2023_linear` ($b = -0.23\text{ ‰ }^\circ\text{C}^{-1}$).

## 6. 1D Meridional Inversion & Non-Monotonicity
- **Assumption:** Inverting a single barnacle $\delta^{18}\text{O}_c$ value to latitude at fixed `(date, lon)` captures the latitude shift induced by OISST/GISS bias.
- **Counterexample:** Mesoscale eddies or warm-core Agulhas rings can make $\delta_c(\phi)$ locally non-monotonic along a meridian, creating multiple latitude roots.
- **Test / Verification:** `barnacle_inverse_latitude` reports BOTH (a) `lat_local_root` (local branch crossing nearest `lat_true`, measuring exact local gradient sensitivity without eddy branch jumps) and (b) `lat_posterior_blind` (Gaussian likelihood-weighted posterior mean using ZERO knowledge of `lat_true`).

## 7. MEOP Seal CTD Platform Sample Size ($N_{\text{clusters}} = 1$)
- **Assumption:** MEOP Seal CTD profiles in `20°S–42°S, 50°E–115°E` during `2014-03-08` to `2015-07-29` come from only 1 Southern elephant seal (`00044070`, 23 profiles, `39°S–42°S, 87°E–90°E`).
- **Implication:** With $N_{\text{clusters}} = 1$, cluster-bootstrapped CIs are undefined (`NaN`); MEOP is strictly an independent corroborating spot-check in the Subtropical Front, never pooled with Argo for inferential claims.

## 8. Argo Assimilation Circularity (Non-Independence of OISST v2.1)
- **Assumption (Critical Scientific Caveat):** NOAA OISST v2.1 assimilates satellite AVHRR IR retrievals bias-corrected against **ships, drifting buoys, and moored buoys** (and Argo near-surface floats in some versions/diagnostics, though OISST v2.1 primarily uses ICOADS ships + drifters/moorings, NOT Argo floats directly in the primary bias adjustment — Reynolds et al. 2007; Huang et al. 2021). However, Argo floats and drifters sample overlapping mesoscale features, and any systematic buoy-vs-Argo offset (typically `< 0.05 °C`) or sub-grid frontal smoothing remains directly testable.
