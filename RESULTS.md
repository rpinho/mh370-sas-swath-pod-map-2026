# RESULTS.md — MH370 Phase-2 5 m SAS/SSS Swath Footprint & Terrain-Degraded POD Map

**SOCIAL EMBARGO: no X/social until Ricardo's green light**  
**Pre-Unblinding Freeze Commit:** `3e2fcf4` (schema/regression fix `d946e6d`, streaming optimization `c80e609`)  
**Compute Host:** M4 (`Ricardos-Mac-mini.local`), native ~5 m pixel-level band-streaming across all 4 AusSeabed Phase-2 COGs (5.5 GiB compressed / ~60B native pixels).

---

## 1. Pre-Unblinding Synthetic Controls (`N = 5,000 >= 4,500`) — ALL 8 GATES PASSED
Executed prior to unblinding (`results/synthetic_controls.json`, seed `20261213`, runtime `20.04 s`):

| Control Suite | Trials | Key Metric | Measured Value | Pass Gate | Status |
|---|---:|---|---:|---|---|
| **Positive Control 1:** Planted Swath Holidays | 2,000 | Mean TPR / P05 TPR | **1.0000 / 1.0000** | `> 0.95` | **PASS** |
| **Positive Control 1:** Planted Swath Holidays | 2,000 | Max Relative Area Error | **`8.03e-15`** | `< 1.0%` | **PASS** |
| **Positive Control 1:** Planted Swath Holidays | 400 | Rank-1 Holiday Pocket Rate | **1.0000** | `> 0.95` | **PASS** |
| **Positive Control 2:** Planted Steep Canyons | 2,000 | Mean TPR (Model B / Model C) | **1.0000 / 1.0000** | `> 0.95` | **PASS** |
| **Positive Control 2:** Planted Steep Canyons | 400 | Rank-1 Canyon Localization Rate | **1.0000** | `> 0.95` | **PASS** |
| **Negative Control:** Clean Flat Mosaic | 1,000 | Spurious Gap FPR / Pocket FPR | **0.0000 / 0.0000** | `== 0.0` | **PASS** |

---

## 2. Model A — Exact Pixel-Level 4-Layer 5 m Coverage vs Zero-Hole WFS Polygons & ATSB `120,000 km²`

Replacing AusSeabed's public WFS coverage polygons with the **exact 5 m pixel-level bitwise union** of all 4 Phase-2 COGs (`Deep Tow SSS`, `GoPhoenix SAS`, `DHJ SAS`, `Fugro AUV SSS`) resolves a massive `77,851 km²` public-metadata discrepancy and reconciles the real imaged footprint to within **`+0.45%`** of ATSB's stated `120,000 km²`:

| Metric | Area (km²) | Δ vs ATSB `120,000 km²` | Notes |
|---|---:|---:|---|
| **ATSB Stated Phase-2 Search Area** | **120,000.0** | `0.0` (`0.00%`) | Official benchmark |
| **Naive WFS Union (3 AusSeabed WFS Layers)** | **197,851.2** | **`+77,851.2` (`+64.88%`)** | Inflated by zero-hole bounding boxes (`all_touched` = `199,210.5 km²`, `+0.69%`) |
| — `wfs_deeptow_sss` (6,758 rings) | 103,972.1 | — | Accurately polygonized (matches pixel area to `0.001%`) |
| — `wfs_gophoenix_sas` (1 zero-hole box) | 82,719.9 | — | **5.66× overstatement** vs real `14,623.5 km²` pixels |
| — `wfs_dhj_sas` (4 zero-hole boxes) | 46,887.1 | — | **14.81× overstatement** vs real `3,165.4 km²` pixels |
| **Real 4-Layer 5 m Pixel Union (Total)** | **120,536.7** | **`+536.7` (`+0.45%`)** | Exact native ~5 m bitwise union, zero double-counting |
| — Real 5 m Pixel Union inside WFS | **119,654.8** | **`-345.2` (`-0.29%`)** | — |
| — Real 5 m Pixel Union outside WFS | **881.9** | — | AUV & Deep Tow extensions beyond WFS polygons |
| **Internal Holidays inside WFS Envelope** | **78,196.4** | **`39.52%` of WFS** | `77,386.3 km²` zero-coverage cells + `774.5 km²` partial-gap missing pixels (`+ 35.6 km²` in `>=95%` cells) |
| **Per-Layer 5 m Pixel Areas:** | | | |
| — Deep Tow SSS (`2014–2016`) | 103,973.2 | — | Primary workhorse layer |
| — Fugro AUV SSS (`2015–2017`) | 16,170.5 | — | Includes **`819.1 km²` AUV-only gap infill** missed by Deep Tow & SAS |
| — GoPhoenix SAS (`2014–2015`) | 14,623.5 | — | Northeastern corridor (`32.7°–35.3° S`) |
| — DHJ SAS (`2016`) | 3,165.4 | — | `uint16`, `nodata=256` + `0` padding properly excluded |

---

## 3. Models B & C — Terrain-Degraded Effective POD Shift

GMRT high-resolution bathymetry across the WFS corridor (`mean depth = -3,994.5 m`, range `-5,132.6 m` to `-2,284.6 m`) reveals rugged fracture-zone topography (Diamantina / Broken Ridge escarpments): **`mean slope = 3.01°`**, `median = 2.14°`, **`P95 = 8.48°`**, **`max = 36.34°`**, with **`3.15%`** of the corridor exceeding `10°` and **`0.86%`** exceeding `15°` (`mean 5×5 relief σ_z = 35.8 m`, `P95 = 89.5 m`; `mean TRI = 22.4 m`, `P95 = 59.0 m`).

| Estimator | Effective Cleared Area (km²) | Shift vs Naive WFS (`178,066 km²`) | Shift vs Naive ATSB (`108,000 km²`) | Effective Mean POD (on `119,655 km²` imaged inside WFS) |
|---|---:|---:|---:|---:|
| **Naive Zero-Hole WFS (`POD₀ = 0.90`)** | 178,066.1 | `0.0%` | `+64.88%` | — |
| **Naive ATSB Flat (`120,000 × 0.90`)** | 108,000.0 | `-39.35%` | `0.0%` | `0.900` (flat nominal) |
| **Flat 4-Layer Pixel Union (with `k_eff`, no terrain)** | 109,354.6 | `-38.59%` | `+1.25%` | `0.914` (multi-pass overlap gain) |
| **Model B (Koopman Exponential, `θ_c=15°`, `σ_c=150 m`)** | **85,232.6** (`85,883.6` total) | **`-92,833.5 km²` (`-52.13%`)** | **`-22,767.4 km²` (`-21.08%`)** | **`0.712`** (`0.713` total/total; `-18.8 pp` terrain loss) |
| **Model C (Logistic + TRI + Correlated Miss)** | **93,143.2** | **`-84,922.9 km²` (`-47.69%`)** | **`-14,856.8 km²` (`-13.76%`)** | **`0.778`** (`-12.2 pp` terrain loss) |

- **Exact Decomposition of Model B's `-92,833.5 km²` Shift vs Naive WFS:**
  1. **`-68,711.5 km²` (`74.0%`)** from replacing zero-hole WFS bounding boxes with real 5 m pixel footprints.
  2. **`-24,122.0 km²` (`26.0%`)** from real bathymetric slope/roughness acoustic shadowing & clutter across the imaged corridor.
- **Cross-Model Agreement (Model B vs Model C):** Cell-by-cell Spearman rank correlation across the corridor is **`ρ = 0.9774`**, confirming that spatial priority rankings are highly invariant to the specific POD functional form.

---

## 4. Top-15 Ranked Un-Cleared Residual Priority Pockets (`results/top15_pockets.csv`)

The Top-15 connected components (`M_C >= 0.50`, area `>= 25 km²`) cleanly split into **two distinct scientific classes**:
- **Ranks #1–#4 (`78,907 km²`, `91–99%` missing pixels):** WFS zero-hole bounding-box artifacts (GoPhoenix & DHJ rectangular footprints enclosing unsearched ocean adjacent to the diagonal 7th-Arc corridor).
- **Ranks #5–#15 (`1,127 km²`, `99.6–100.0%` pixel-covered):** **Genuine in-corridor steep terrain-shadow pockets** along the Diamantina / Broken Ridge canyon walls where sonar swaths passed over the seafloor (`f_union ≈ 1.0`) yet extreme slopes (`12.2°–20.7°` mean, up to `36.3°` max) and relief (`127–216 m` `σ_z`) crush effective POD to **`0.11–0.26`** (Model B) / **`0.23–0.36`** (Model C):

| Rank | Cause | Lat Bounds (°S) | Lon Bounds (°E) | Centroid (Lat, Lon) | Area (km²) | Missing px (%) | Eff. Un-cleared (km²) | Mean Slope / Max (°) | Mean `POD_B` / `POD_C` |
|---:|---|---|---|---:|---:|---:|---:|---:|---:|
| 1 | `swath_holiday` (GoPhoenix WFS box) | `-35.318` to `-32.713` | `92.713` to `95.848` | `-33.963, 94.323` | 66,390.8 | 98.80% | 66,021.0 | 2.95 / 35.3 | 0.003 / 0.006 |
| 2 | `swath_holiday` (DHJ WFS box) | `-37.713` to `-36.173` | `90.373` to `92.238` | `-37.218, 91.626` | 11,393.0 | 98.76% | 11,276.9 | 2.89 / 28.2 | 0.005 / 0.010 |
| 3 | `swath_holiday` (DHJ WFS edge) | `-36.548` to `-36.238` | `89.643` to `90.138` | `-36.350, 89.813` | 786.1 | 95.83% | 765.3 | 4.17 / 35.0 | 0.016 / 0.027 |
| 4 | `swath_holiday` (DHJ WFS edge) | `-35.768` to `-35.538` | `92.488` to `92.803` | `-35.678, 92.673` | 337.0 | 90.80% | 319.2 | 3.24 / 23.0 | 0.029 / 0.053 |
| **5** | **`terrain_shadow` (#1 In-Corridor)** | **`-38.383` to `-37.383`** | **`87.773` to `88.713`** | **`-37.933, 88.266`** | **226.9** | **0.00%** | **175.8** | **20.66 / 36.3** | **0.109 / 0.225** |
| **6** | **`terrain_shadow` (#2 In-Corridor)** | **`-37.373` to `-36.913`** | **`88.673` to `89.068`** | **`-37.135, 88.897`** | **155.1** | **0.34%** | **113.8** | **14.04 / 31.9** | **0.171 / 0.266** |
| **7** | **`terrain_shadow` (#3 In-Corridor)** | **`-37.108` to `-36.668`** | **`89.218` to `89.633`** | **`-36.871, 89.435`** | **166.2** | **0.00%** | **112.4** | **12.39 / 32.8** | **0.245 / 0.324** |
| **8** | **`terrain_shadow` (#4 In-Corridor)** | **`-39.023` to `-38.758`** | **`87.698` to `87.978`** | **`-38.937, 87.856`** | **107.1** | **0.01%** | **77.6** | **15.38 / 28.4** | **0.201 / 0.275** |
| **9** | **`terrain_shadow` (#5 In-Corridor)** | **`-39.363` to `-39.108`** | **`87.473` to `87.663`** | **`-39.243, 87.574`** | **77.2** | **0.33%** | **54.2** | **12.89 / 32.1** | **0.210 / 0.298** |
| **10** | **`terrain_shadow` (#6 In-Corridor)** | **`-38.463` to `-38.333`** | **`88.218` to `88.343`** | **`-38.387, 88.273`** | **66.7** | **0.00%** | **50.3** | **16.26 / 35.6** | **0.171 / 0.246** |
| **11** | **`terrain_shadow` (#7 In-Corridor)** | **`-35.513` to `-35.433`** | **`91.628` to `92.028`** | **`-35.481, 91.834`** | **68.7** | **0.39%** | **50.2** | **14.66 / 25.6** | **0.162 / 0.269** |
| **12** | **`terrain_shadow` (#8 In-Corridor)** | **`-36.458` to `-36.343`** | **`90.188` to `90.288`** | **`-36.394, 90.235`** | **70.2** | **0.00%** | **48.5** | **12.45 / 28.5** | **0.225 / 0.309** |
| **13** | **`terrain_shadow` (#9 In-Corridor)** | **`-38.563` to `-38.463`** | **`88.808` to `88.913`** | **`-38.519, 88.863`** | **64.6** | **0.00%** | **46.9** | **14.87 / 27.0** | **0.211 / 0.274** |
| **14** | **`terrain_shadow` (#10 In-Corridor)** | **`-38.198` to `-38.063`** | **`88.888` to `88.983`** | **`-38.129, 88.932`** | **62.5** | **0.00%** | **45.9** | **16.03 / 27.0** | **0.196 / 0.265** |
| **15** | **`terrain_shadow` (#11 In-Corridor)** | **`-37.798` to `-37.643`** | **`88.448` to `88.668`** | **`-37.703, 88.542`** | **61.7** | **0.00%** | **39.8** | **12.18 / 20.4** | **0.261 / 0.355** |

Notice how **9 of the 11 top genuine in-corridor terrain-shadow pockets** cluster along the **southern Diamantina / Broken Ridge fracture-zone scarp between `36.7°–39.4° S, 87.5°–89.6° E`**, plus one mid-corridor pocket at **`36.39° S, 90.23° E`** (Rank `#12`) and one northern canyon pocket at **`35.48° S, 91.83° E`** (Rank `#11`).

![MH370 Phase-2 4-Layer 5 m SAS/SSS Coverage & Terrain-Degraded POD Map](fig1_sas_pod_map.png)
