# FREEZE.md — Pre-Unblinding Analysis Protocol (Lead #67: MH370 SAS/SSS Swath Footprint & POD Map)

**Status:** FROZEN BEFORE UNBLINDING ON REAL TARGET DATA  
**Timestamp (UTC):** 2026-12-13T21:17:00Z  
**Blinding Rule:** No real-data coverage area, holiday area, POD shift, or pocket ranking has been computed or inspected prior to this commit. Only public dataset schemas, file sizes, and geographic bounding box (`lon=[84.5, 96.5], lat=[-40.5, -32.0]`) were inspected to size downloads and grids.

---

## 1. Public Input Datasets
1. **AusSeabed Phase-2 5 m 4-Layer Sonar Mosaic** (Geoscience Australia eCat `120969`, DOI `10.4225/25/5b0cd3b139def`, `https://files.ausseabed.gov.au/survey/MH370-Phase2-SOnarImagery-Backscatter-5m-2018.zip`):
   - Layer 1: `Deep Tow Side Scan Sonar 2014-2016 5m` (SSS COG)
   - Layer 2: `GoPhoenix Synthetic Aperture Sonar 2014-2015 5m` (SAS COG)
   - Layer 3: `DHJ Synthetic Aperture Sonar 2016 5m` (SAS COG)
   - Layer 4: `Autonomous Underwater Vehicle Side Scan Sonar 2015-2017 5m` (AUV SSS COG)
2. **AusSeabed Phase-2 WFS Coverage Polygons** (`https://warehouse.ausseabed.gov.au/geoserver/ows`):
   - `ausseabed:MH370_Phase_2_Sonar_Imagery_Backscatter_Inverse_Deep_Tow__SSS__5m_2018_L0_Coverage`
   - `ausseabed:MH370_Phase_2_Sonar_Imagery_Backscatter_Wide_GoPhoenix__SAS__5m_2018_L0_Coverage`
   - `ausseabed:MH370_Phase_2_Sonar_Imagery_Backscatter_Wide_DHJ__SAS__5m_2018_L0_Coverage`
3. **GMRT High-Resolution Bathymetry** (`https://www.gmrt.org/services/GridServer`, `layer=topo`, `resolution=high`, incorporating ATSB/GA Phase-1 150 m multibeam compilation) over `lon=[84.5, 96.5], lat=[-40.5, -32.0]`.
4. **Reference Benchmark:** ATSB stated Phase-2 underwater search area = **`120,000 km²`**.

---

## 2. Canonical Analysis Grid & Memory-Bounded Band-Streaming Architecture
- **Canonical Grid:** Geographic WGS84 (`EPSG:4326`), `lon ∈ [85.0, 96.0]`, `lat ∈ [-40.2, -32.6]`, cell size `Δ = 0.005°` (`2200 × 1520 = 3,344,000` macro-cells; ~450 m × 555 m ≈ `0.25 km²` per cell at `36° S`).
- **Exact Ellipsoidal Area:** Each macro-cell `(i, j)` uses exact WGS84 ellipsoidal area:
  $$A(\phi_i) = M(\phi_i) N(\phi_i) \cos(\phi_i) \Delta\phi \Delta\lambda$$
  with $a = 6{,}378{,}137.0\text{ m}$, $e^2 = 2f - f^2$, $f = 1/298.257223563$.
- **Band/Tile-Streaming Exact 5 m Union:** Stream native 5 m pixels in `0.25° × 0.25°` geographic tiles (`~5,000 × 5,000` native pixels per tile, `uint8` bitmasks ≈ 25 MB each), computing:
  - Per-layer valid pixel fraction $f_k(i,j) \in [0, 1]$ for $k \in \{\text{DT}, \text{GP}, \text{DHJ}, \text{AUV}\}$,
  - Exact 5 m pixel-level bitwise union fraction $f_{\text{union}}(i,j) \in [0, 1]$,
  - Exact conditional mean layer multiplicity $k_{\text{eff}}(i,j) = \frac{\sum_{(x,y)\in(i,j)} N(x,y)}{\max(1, \sum_{(x,y)\in(i,j)} \mathbf{1}[N(x,y) > 0])}$,
  - Exact AUV-only gap-infill fraction $f_{\text{AUV-only}}(i,j)$ (pixels covered ONLY by AUV and missed by DT, GP, DHJ).
- **Hard Memory Cap:** Peak process RSS must stay **`< 400 MiB`** (enforced by permanent `pytest` test).

---

## 3. Three Independent Coverage & POD Models (Frozen Parameters)

### Model A — Exact Pixel-Level Coverage vs Zero-Hole WFS Area Reconciliation
- Compare `A_WFS_union` (union of the 3 WFS polygons), `A_ATSB = 120,000 km²`, per-layer pixel-level valid areas (`A_DT`, `A_GP`, `A_DHJ`, `A_AUV`), and exact 4-layer pixel union `A_pixel_union`.
- Quantify:
  - `Δ_WFS_vs_ATSB = A_WFS_union - 120,000 km²`
  - `Δ_pixel_vs_ATSB = A_pixel_union - 120,000 km²`
  - `A_internal_holidays = A_WFS_union - A_pixel_union_inside_WFS` (total missing-pixel area inside WFS envelope)
  - Breakdown into complete-gap cells (`f_union == 0` inside WFS), partial-gap cells (`0 < f_union < 0.95`), and clean-covered cells (`f_union >= 0.95`).

### Model B — Slope/Roughness-Degraded Koopman Sweep-Width POD
- On GMRT bathymetry reprojected onto the canonical `0.005°` grid:
  - Spherical-metric central-difference slope $\theta_{ij} = \arctan\sqrt{(\partial z/\partial x)^2 + (\partial z/\partial y)^2}$ (degrees).
  - Local relief $\sigma_{z,ij}$ = 5×5 moving-window standard deviation of depth (meters).
- Frozen parameters: $\text{POD}_0 = 0.90$, $\theta_c = 15.0^\circ$, $\sigma_c = 150.0\text{ m}$.
- Terrain efficiency:
  $$\eta_B(\theta, \sigma_z) = \exp\!\left(-\left(\frac{\theta}{\theta_c}\right)^2\right) \cdot \exp\!\left(-\frac{\sigma_z}{\sigma_c}\right)$$
- Cell POD:
  $$\text{POD}_B(i,j) = f_{\text{union}}(i,j) \cdot \left[1 - \left(1 - \text{POD}_0 \cdot \eta_B(\theta_{ij}, \sigma_{z,ij})\right)^{k_{\text{eff}}(i,j)}\right]$$
- Effective cleared area: $A_{\text{eff}, B} = \sum_{i,j} A_{ij} \text{POD}_B(i,j)$ vs naive WFS flat-seabed cleared area $A_{\text{naive}} = \sum_{(i,j)\in\text{WFS}} A_{ij} \cdot \text{POD}_0$.

### Model C — Spatially Correlated Miss-Probability & Bayesian Residual Priority Map
- Independent functional form using slope $\theta_{ij}$ and Terrain Ruggedness Index $\text{TRI}_{ij}$ (mean absolute depth difference from 8 neighbors, meters):
  $$\eta_C(\theta, \text{TRI}) = \frac{1}{1 + \exp((\theta - \theta_{50}) / s_\theta)} \cdot \frac{1}{1 + (\text{TRI} / \text{TRI}_{50})^2}$$
  with frozen parameters $\theta_{50} = 12.0^\circ$, $s_\theta = 3.5^\circ$, $\text{TRI}_{50} = 80.0\text{ m}$, $\text{POD}_0 = 0.90$.
- Raw cell miss probability $M_{0,ij} = 1 - f_{\text{union}}(i,j) \cdot \left[1 - (1 - \text{POD}_0 \eta_C)^{k_{\text{eff}}}\right]$.
- Spatially correlated miss probability (Gaussian smoothing $\sigma_{\text{corr}} = 3$ cells $\approx 1.5\text{ km}$, coupling $\alpha_{\text{corr}} = 0.25$):
  $$M_{C,ij} = \text{clip}\!\left((1 - \alpha_{\text{corr}}) M_{0,ij} + \alpha_{\text{corr}} (G_{\sigma_{\text{corr}}} * M_0)_{ij},\; 0,\; 1\right), \quad \text{POD}_C = 1 - M_C$$
- Bayesian posterior containment probability inside the ATSB Phase-2 corridor (uniform prior $\pi_{ij} \propto A_{ij}$ inside WFS union envelope; plus 7th-Arc Gaussian cross-track prior sensitivity):
  $$P_{\text{post}}(i,j) = \frac{A_{ij} M_{C,ij}}{\sum_{(u,v)\in\text{WFS}} A_{uv} M_{C,uv}}$$
- **Residual Pocket Extraction:** 8-connected components of cells inside the WFS union envelope with $M_{C,ij} \ge 0.50$ and total component area $\ge 25.0\text{ km}^2$, ranked by integrated un-cleared area $\int M_C\,dA$ (equivalent to Bayesian posterior residual mass).

---

## 4. Pre-Unblinding Synthetic Control Suite (`N = 5,000 >= 4,500`)
Must pass ALL gates BEFORE running on real data:
1. **Positive Control 1 (2,000 trials — Planted Swath Holidays):** Random missing swath strips + multi-layer overlap + AUV infill. **Gate:** `TPR > 0.95`, relative area recovery error `< 1.0%`.
2. **Positive Control 2 (2,000 trials — Planted Steep Canyon Shadows):** 100%-imaged mosaic over planted steep canyon/scarp (`slope 18°–35°`, `relief 150–400 m`). **Gate:** `TPR > 0.95` for both Model B & Model C, planted canyon ranked #1 residual pocket in `> 95%` of trials.
3. **Negative Control (1,000 trials — Clean Flat Fully-Imaged Mosaic):** 100%-imaged flat seafloor (`slope < 1°`, `relief < 5 m`). **Gate:** `0.00%` spurious gaps (`FPR == 0.0`), `0` spurious residual pockets, `0.000%` area error.
