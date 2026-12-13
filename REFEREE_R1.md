# Blind Clean-Room Referee Report — Round 1 (`REFEREE_R1.md`)

**Target Repository:** `mh370_argo_seal_sst` (Lead #55; archival release `rpinho/mh370-argo-sst-isoscape-2026`)  
**Audited Commit:** `87396c2a46f3fc7380e194a87b634ab5b13ec15a` (`HEAD`)  
**Pre-Unblinding Freeze Commit:** `cb2640093e444eb79c8f5f8094008bb9837e2871`  
**Audit Date (UTC):** 2026-12-13  
**Social Embargo:** STRICTLY PRIVATE (MH370 lane — GitHub + Zenodo only after `VERDICT: ACCEPT`; NO X/social)

---

## **VERDICT: ACCEPT**

All pre-registration, null-swarm, data-provenance, statistical-methodology, and fresh-clone bit-for-bit reproducibility gates pass. Two non-blocking methodological notes (forward-profile CV evaluation and `-20°S` northern boundary clipping) and two minor transcription typos in a single sensitivity row of `STATUS.md:28` are documented below for completeness before archival release.

---

## 1. Git Pre-Registration Ordering & Blinding Integrity — **PASS**

- **`cb2640093e444eb79c8f5f8094008bb9837e2871`** (`2026-12-13 15:33:41 -0500`): Commits `FREEZE.md`, `ASSUMPTIONS.md`, `src/{fetch_data,physics,models,null_swarm,run_unblinded}.py`, `tests/test_pipeline.py`, `data/raw/*`, and `results/pre_unblinding_null_swarm.json` (`4,500` synthetic trials: `1,500` zero-bias AR(1) nulls + `1,500` bias injections + `1,500` barnacle CV trials).
- **`87396c2a46f3fc7380e194a87b634ab5b13ec15a`** (`2026-12-13 15:36:23 -0500`): Adds **only** `results/unblinded_results.json`, `GRIEF.md`, and `STATUS.md`. Zero lines of `src/`, `tests/`, `data/raw/`, or `FREEZE.md` were altered after the freeze commit.
- **Blinding verification:** `src/null_swarm.py:1-262` never loads `argo_sio_*.npz` or `meop_sio_*.npz`; `src/fetch_data.py:1-363` only fetches, QC-filters, and logs metadata counts without touching OISST or GISS.

---

## 2. Fresh-Clone `pytest` & Bit-for-Bit Reproducibility on M4 — **PASS**

Executed on Apple Silicon (M4) from an isolated fresh `git clone` of `87396c2a`:
- **`python3 -m pytest -v`:** **`9/9 PASSED`** in `0.48s` (`tests/test_pipeline.py:25-146`).
- **`python3 -m src.run_unblinded`:** Completed in `25.35s`. Comparing all **`1,363`** numeric fields (excluding `elapsed_sec`) against committed `results/unblinded_results.json`: **`nonzero_diffs = 0`**, **`max_abs_diff = 0.000e+00`** (`<= 1e-12`).
- **`python3 -m src.null_swarm`:** Completed in `12.21s`. Comparing all **`106`** numeric fields (excluding `elapsed_sec`) against committed `results/pre_unblinding_null_swarm.json`: **`nonzero_diffs = 0`**, **`max_abs_diff = 0.000e+00`** (`<= 1e-12`).
- Confirmed the macOS Accelerate BLAS `RuntimeWarning` in `src/models.py:74` and `src/models.py:482` (disclosed in `GRIEF.md:28-30`) produces zero NaNs/Infs and identical IEEE-754 outputs.

---

## 3. Critical Scientific & Methodological Audit

### (a) Raw Data Provenance & Integrity — **PASS**
- **Argo GDAC (`data/raw/argo_sio_20140308_20150729.npz`, `src/fetch_data.py:69-221`):** Confirmed `7,851` profiles, `263` unique platforms, dates `2014-03-08` to `2015-07-29`, `lat ∈ [-41.995, -20.000]`, `lon ∈ [50.003, 114.999]`, `pres_shallow ∈ [0.07, 10.0]` dbar (`median = 4.4` dbar), `7,655` finite salinity (`33.723–36.102` PSU), modes `D = 7,836`, `A = 8`, `R = 7`. Live spot-check against IFREMER ERDDAP `ArgoFloats` for `2014-03-08` returned `12` rows / `7` platforms with `6/6` exact platform overlap with the `.npz` (the 7th fails QC).
- **MEOP Seal CTD (`data/raw/meop_sio_20140308_20150729.npz`, `src/fetch_data.py:224-351`):** Confirmed `23` profiles, `1` Southern elephant seal (`00044070`, `2014-07-25` to `2014-08-09`, `lat ∈ [-41.942, -39.181]`, `lon ∈ [87.402, 90.019]`, `pres = 5.0` dbar). Live query to EMODnet Physics ERDDAP `EP_ERD_MEO_ALLP_AL_PP_GLO` returned **`23` rows**, exact match. Appropriately restricted to qualitative spot-check ($N_{\text{clusters}} = 1$, `ci_lo/ci_hi = NaN`).
- **OISST (`data/raw/oisst_sio_20140308_20150729.npz`) & GISS (`data/raw/giss_d18o_sio.npz`):** Verified `509` daily slices (`2014-03-08..2015-07-29`, `0.5° × 0.5°`, `97.9%` ocean finite) and `1.0° × 1.0°` GISS grid (`96.7%` ocean finite).
- **Dropped-profile accounting verified:** `1` profile falls on an OISST bilinear land-adjacent NaN (`7,850` bilinear vs `7,851` nearest); `35` profiles have NaN gradient (`7,816` frontal regression); `196` missing salinity + `36` GISS coastal NaNs yield `7,619` valid Model B profiles (`257` floats) and `7,595` valid Model C profiles (`256` floats).

### (b) Model A — Float-Clustered OISST Bias & `2.15×` Frontal RMSE — **PASS**
- **Mean bias (`results/unblinded_results.json:5-17`, `src/models.py:217-282`):** `+0.0583 °C` (`[+0.0436, +0.0730] °C`, `263` float clusters), below the pre-registered `0.15 °C` threshold (`FREEZE.md:30`); corroborated by nearest-neighbor (`+0.0541 °C`), delayed-mode-only (`+0.0581 °C`), and MEOP (`-0.0320 °C`).
- **Frontal gradient & Laplacian (`results/unblinded_results.json:121-152`):** OLS (`-0.0277`, `p = 0.308`) and Huber (`-0.0099`, `p = 0.635`) show no systematic frontal-gradient mean bias, while Laplacian smoothing is highly significant (`-0.0366 °C / (°C/deg²)`, `p < 0.001`).
- **Adversarial confounding check on `2.15×` frontal RMSE (`0.3802 → 0.8166 °C`, `95th pct |ΔT| = 1.486 °C`):** To rule out latitude confounding (stronger fronts occurring further south), we stratified RMSE by gradient *within* each latitude band:
  - `20°S–28°S`: `<0.75` RMSE `0.3769 °C` (`n=2376`) → `>=1.5` RMSE `0.7018 °C` (`n=76`, **`1.86×`**)
  - `28°S–36°S`: `<0.75` RMSE `0.3821 °C` (`n=1356`) → `>=1.5` RMSE `0.6855 °C` (`n=210`, **`1.79×`**)
  - `36°S–42°S`: `<0.75` RMSE `0.3863 °C` (`n=830`) → `>=1.5` RMSE `0.9368 °C` (`n=259`, **`2.42×`**)
  - Low-gradient RMSE is virtually invariant across latitude (`0.377–0.386 °C`), confirming the `2.15×` RMSE inflation is genuinely driven by SST front gradients rather than latitude.

### (c) Model B — Epistemic `S–δ¹⁸O` vs GISS v1.1 Offset vs Temporal Scatter — **PASS**
- **Offset (`results/unblinded_results.json:481-624`, `src/physics.py:162-187`):** `-0.1198 ‰` (`[-0.1256, -0.1138]`) under LeGrande & Schmidt (2006) Indian Ocean (`0.16*S - 5.31`) and `-0.1803 ‰` overall / `-0.3205 ‰` (`[-0.3361, -0.3036]`) in `36°S–42°S` under the piecewise Indian/Southern Ocean transition.
- **Verification of `GRIEF.md` Attack 1 (`GRIEF.md:5-10`):** Independently verified `mean S = 35.3689 PSU`, `mean GISS = +0.4688 ‰`, `mean IO = +0.3490 ‰`, implied intercept at slope `0.16` = `-5.1902` (vs `-5.31`), and direct OLS `GISS ~ 0.1356*S - 4.3284` (`R² = 0.421`). Seasonal variation across `2014_MAM..2015_JJA` is only `0.0146 ‰` peak-to-peak (`results/unblinded_results.json:625-710`), and within-`2°×2°`-cell 2014–2015 Argo salinity scatter is `0.1625 PSU` (`n = 7,611`, Model B valid set) → **`0.0260 ‰`** (`0.113 °C` equiv T). The conclusion that this is epistemic isoscape specification uncertainty rather than a 2014–2015 salinity anomaly is completely sound.

### (d) Model C — Barnacle Latitude Shift & 5-Fold Float-Grouped CV — **PASS (with 2 methodological notes)**
- **Headline decomposition (`results/unblinded_results.json:891-966`):** SST-only shift is `+0.197° (+21.9 km, RMSE 1.290°)`, $\delta^{18}\text{O}_{sw}$-only shift is `+1.166° (+129.8 km, RMSE 1.538°)`, and combined KN1982+IO shift is `+1.206° (+134.3 km, RMSE 1.758°)` (virtually identical under Al-Qattan 2023 linear: `+1.208°`, and `+1.650°` overall / `+2.698°` in `36°S–42°S` under piecewise).
- **Adversarial Check 1 — `lat_true` evaluation in 5-fold CV (`src/models.py:453-491`):** In `run_model_c`, `pred_ddc = y_mean + X_te @ beta` evaluates the ridge bias surface at the held-out profile's *true* latitude `lat_v` and `grad_v`, subtracting `pred_ddc` from `dc_combined[k]` before inversion. In a strictly blind barnacle inversion, `lat_true` is unknown and the bias surface must instead be added to the candidate meridional profile `merid_profiles[k] + pred_ddc(lat_prof, lon, doy, grad(lat_prof))`. We independently tested **both** strictly blind forward-profile CV and constant-offset-only CV (`y_mean` only):
  - **`legrande2006_io`:** Raw RMSE `1.7578°` → Original CV `1.2892°` (`-26.7%`) → **Strictly Blind Forward-Profile CV `1.2316°` (`-29.9%`; blind posterior `1.0823°`)** → Constant-only CV `1.2861°` (`-26.8%`).
  - **`legrande2006_piecewise`:** Raw RMSE `2.2478°` → Original CV `1.3677°` (`-39.2%`) → **Strictly Blind Forward-Profile CV `1.3934°` (`-38.0%`; blind posterior `1.2607°`)** → Constant-only CV `1.5621°` (`-30.5%`).
  - **Result:** Eliminating `lat_true` from test-time evaluation preserves (and for IO slightly improves!) the headline RMSE reduction. Moreover, for IO, a constant scalar offset achieves `-26.8%`, reinforcing that the gain is removal of the global isoscape specification offset.
- **Adversarial Check 2 — Northern boundary clipping (`src/models.py:399`):** `lat_prof = np.linspace(-42.0, -20.0, 89)` clips `492/7,595` (`6.5%`) of northward-shifted inversions at `-20.0°S` (`39/7,595 = 0.5%` at `-42.0°S`). In the unclipped interior (`-38°S` to `-24°S`), the raw IO shift is `+1.385°` (vs `+1.206°` overall), so boundary clipping makes the reported shift conservative.

---

## 4. Minor Editorial Discrepancies (Non-Blocking)

1. **`STATUS.md:28` (`Argo Delayed-Mode D only` row):** Reports `7,835 (263)` clusters and `RMSE = 0.4654`. The exact values in `results/unblinded_results.json:246-251` are `n = 7,835`, **`n_clusters = 262`**, and `rmse = 0.465689` (rounds to **`0.4657`**).
2. **`src/models.py:482-491` (note for any future release):** If Model C is extended to real barnacle track inversion, apply `pred_ddc(lat_prof)` directly to the forward meridional profile rather than subtracting `pred_ddc(lat_true)` from `dc_combined`.
