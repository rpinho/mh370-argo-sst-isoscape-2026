# LAUNCH_FACTS.md — MH370 Southern Indian Ocean Argo/MEOP SST & $\delta^{18}\text{O}_{sw}$ Isoscape Audit (2026)

> **SOCIAL EMBARGO: no X/social until Ricardo's green light**
> Do NOT post anything to X, Instagram, TikTok, or any other social media, and do NOT contact any search operator, government agency, or family member.

## Publication & Provenance
- **Repository:** https://github.com/rpinho/mh370-argo-sst-isoscape-2026
- **Zenodo DOI:** https://doi.org/10.5281/zenodo.25166560 (Concept DOI: `10.5281/zenodo.25166559`; Record: https://zenodo.org/records/25166560)
- **Author:** Ricardo Pinho (ORCID: `0009-0006-2744-2599`)
- **AI-Assistance Disclosure:** Directed by Ricardo Pinho; analysis, code, and independent blind `CLEAN_ROOM` refereeing (R1) were performed by AI agents; all headline numbers were reproduced bit-for-bit from an isolated fresh clone (`9/9` pytest passed; `0` diffs across `1,363` unblinded fields and `106` null-swarm fields). Not externally peer-reviewed.
- **Independent Blind Referee Verdict:** R1 **`VERDICT: ACCEPT`** (`9/9` pytest passed; fresh-clone bit-for-bit reproducibility verified for `pre_unblinding_null_swarm.json` and `unblinded_results.json` — see `REFEREE_R1.md`).
- **License:** CC-BY-4.0 (`LICENSE`).
- **Pre-Registration & Audited Commits:** `FREEZE.md` committed strictly prior to unblinding (`cb2640093e444eb79c8f5f8094008bb9837e2871`, verified unaltered); R1 audited commit `87396c2a46f3fc7380e194a87b634ab5b13ec15a` (Lead #55).
- **Canonical Determinism SHA-256:**
  - `results/pre_unblinding_null_swarm.json`: `bdecf520945b7d4a1ea5ee732bb584c354b549c053dbc226fa2ff6b05529d746`
  - `results/unblinded_results.json`: `c3f37c834eef49adea9d93a85ba957d212064e86c767e11628944e5b88bc187f`

## Verified R1 Headline Numbers

### Executive Verdict
**Does satellite OISST v2.1 bias or seawater $\delta^{18}\text{O}_{sw}$ isoscape specification dominate systematic latitude error in 2014–2015 Southern Indian Ocean (`20°S–42°S, 50°E–115°E`) barnacle paleothermometry?**

1. **Datasets (`2014-03-08` to `2015-07-29`, `0–10 dbar`):**
   - **Argo GDAC (IFREMER ERDDAP `ArgoFloats`):** **`7,851` QC-passed profiles** across **`263` unique floats** (`7,850` bilinearly matched to OISST; `7,835` delayed-mode `D` across `262` floats; `7,619` valid Model B profiles across `257` floats; `7,595` valid Model C profiles across `256` floats).
   - **MEOP Seal CTD (EMODnet Physics ERDDAP):** **`23` QC-passed profiles** from `1` Southern elephant seal (`00044070`, `39°S–42°S, 87°E–90°E`; qualitative spot-check only, $N_c = 1$).
   - **NOAA OISST v2.1 (`509` daily slices, `0.5° × 0.5°`)** and **NASA GISS $\delta^{18}\text{O}_{sw}$ v1.1 (`1.0° × 1.0°`)**.
2. **Model A — OISST v2.1 SST & Frontal Bias:**
   - **Mean OISST bias is tiny:** **`+0.0583 °C`** (float-clustered 95% CI **`[+0.0436, +0.0730] °C`**, RMSE `0.4655 °C`), below the pre-registered `0.15 °C` practical threshold; corroborated by nearest-neighbor (`+0.0541 °C`), delayed-mode `D` (`+0.0581 °C`, `262` floats, RMSE `0.4657 °C`), and MEOP (`-0.0320 °C`).
   - **No frontal-gradient mean bias** (OLS slope `-0.0277 °C / (°C/100km)`, `p = 0.308`; Huber `-0.0099`, `p = 0.635`), **but `2.15×` frontal RMSE inflation** (`0.3802 °C` for `< 0.75 °C/100km` → **`0.8166 °C`** for `>= 1.50 °C/100km`, surviving within-latitude-band stratification `1.79×–2.42×`) and significant OI Laplacian curvature damping (`-0.0366 °C / (°C/deg²)`, `p < 0.001`).
3. **Model B & C — $\delta^{18}\text{O}_{sw}$ Isoscape Specification Dominates Barnacle Latitude Shift:**
   - **SST-only shift (Argo vs OISST, GISS fixed):** **`+0.197°` (`+21.9 km`)** northward (`[+0.152°, +0.241°]`, RMSE `1.290° / 143.6 km`).
   - **$\delta^{18}\text{O}_{sw}$-only shift (LeGrande & Schmidt 2006 IO `0.16*S - 5.31` vs GISS v1.1):** **`+1.166°` (`+129.8 km`)** northward (`[+1.105°, +1.229°]`, RMSE `1.538° / 171.2 km`; mean offset `-0.1198 ‰` `[-0.1256, -0.1138]`).
   - **Combined shift:** **`+1.206°` (`+134.3 km`)** under KN1982 + IO (`+1.208°` under Al-Qattan 2023 linear), rising to **`+1.650°` (`+183.7 km`)** overall and **`+2.698°` (`+300.4 km`)** in `36°S–42°S` under the piecewise Indian/Southern Ocean transition (`-0.3205 ‰` offset).
   - **Blind forward-profile 5-fold float-grouped CV (`REFEREE_R1.md`):** **`-29.9%`** RMSE reduction for IO (`1.7578° → 1.2316°`; original CV `-26.7%`) and **`-38.0%`** for piecewise (`2.2478° → 1.3934°`; original CV `-39.2%`).
4. **Honest Qualifications & Caveats (`GRIEF.md`, `REFEREE_R1.md`):**
   - **Epistemic isoscape mismatch, NOT a 2014–2015 salinity anomaly:** Seasonal `dd18o_sw_io` varies by only `0.0146 ‰` peak-to-peak across `2014-MAM..2015-JJA`, and within-`2°×2°`-cell 2014–2015 Argo salinity variability (`0.1627 PSU`) implies temporal/eddy $\delta^{18}\text{O}_{sw}$ scatter of only `0.0260 ‰` (`0.113 °C`).
   - **Northern boundary clipping (`-20°S`):** Clips `6.5%` (`492/7,595`) of northward-shifted inversions; in the unclipped interior (`-38°S` to `-24°S`), the raw IO shift is `+1.385°` (making the reported `+1.206°` conservative).
   - **OISST `0.5°` stride & MEOP $N_c = 1$:** Explicitly disclosed in `GRIEF.md`.
