# MH370 Phase-2 5 m SAS/SSS Swath Footprint & Terrain-Degraded POD Map (2026)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25168338.svg)](https://doi.org/10.5281/zenodo.25168338)

> **SOCIAL EMBARGO: no X/social until Ricardo's green light**
> Do NOT post anything to X, Instagram, TikTok, or any other social media, and do NOT contact any search operator, government agency, or family member.

**Author:** Ricardo Pinho (ORCID: [0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))  
**License:** [CC-BY-4.0](LICENSE)  
**Audit Status:** Independent Blind `CLEAN_ROOM` Referee R2 **`VERDICT: ACCEPT`** (audited commit `5b96e3a`; see [REFEREE_R1.md](REFEREE_R1.md) and [REFEREE_R2.md](REFEREE_R2.md))

---

## Scientific Question

When zero-hole public WFS sonar outlines (`warehouse.ausseabed.gov.au`) are replaced with **real pixel-level SAS/SSS swath footprints** extracted directly from the public 4-layer 5 m AusSeabed mosaic (Geoscience Australia eCat `120969`, DOI `10.4225/25/5b0cd3b139def`) combined with real GMRT high-resolution bathymetric slope and roughness, how much does the true effective **Coverage & Probability of Detection (POD)** shift across the ATSB Phase-2 corridor (`120,000 km²` stated), and which exact sub-corridor pockets retain the highest un-cleared search-theory value?

---

## Key Verified Findings (R2 `VERDICT: ACCEPT`)

1. **Zero-Hole WFS Overstatement vs. Exact 5 m Pixel Reconciliation (Model A):**
   - Naive public AusSeabed WFS polygon union claims **`197,851.2 km²`** (**`+64.88%`** / `+77,851.2 km²` above ATSB's stated `120,000 km²`) because the `GoPhoenix` (`5.66×`: `82,720 km²` WFS vs. `14,623 km²` pixels) and `DHJ` (`14.81×`: `46,887 km²` WFS vs. `3,165 km²` pixels) WFS layers are coarse zero-hole bounding boxes enclosing **`78,196.4 km²`** (`39.52%`) of unimaged ocean.
   - Streaming the exact 4-layer 5 m pixel-level bitwise union (`Deep Tow SSS`, `GoPhoenix SAS`, `DHJ SAS`, `Fugro AUV SSS`) yields **`120,536.7 km²`** — reconciling ATSB's stated `120,000 km²` to **`+0.45%`** (`+536.7 km²`), with **`819.1 km²`** of AUV-only gap infill and `774.5 km²` of partial-swath missing pixels.
2. **Terrain-Degraded Effective POD Shift (Models B & C):**
   - Combining the 4-layer 5 m pixel footprint with real GMRT seafloor slope (`max = 36.34°`, `P95 = 8.48°`) and roughness reduces effective cleared area from **`178,066 km²`** (naive WFS at `POD₀ = 0.90`) and **`108,000 km²`** (flat ATSB at `POD₀ = 0.90`) down to:
     - **Model B (Slope + Roughness Shadowing):** **`85,232.6 km²`** (**`-21.08%`** vs. flat ATSB; `-52.13%` vs. naive WFS; effective mean **`POD = 0.712`** inside-WFS / **`0.713`** total).
     - **Model C (Alternative Steep-Slope Attenuation):** **`93,143.2 km²`** (`-13.76%` vs. flat ATSB; `-47.69%` vs. naive WFS; cross-model Spearman **`ρ = 0.9774`**).
3. **Top Genuine In-Corridor Un-Cleared Pockets:**
   - Excluding the 4 WFS bounding-box artifacts (`#1–#4`), the top 11 genuine in-corridor un-cleared pockets (`#5–#15`) comprise **`1,127 km²`** (`99.6–100.0%` pixel-covered) of steep **Diamantina / Broken Ridge canyon-shadow pockets** (`12.2°–20.7°` mean slope, up to `36.3°` max; **`POD_B = 0.11–0.26`**), led by **`lat [-38.383°, -37.383°], lon [87.773°, 88.713°]`** (`226.9 km²`, `175.8` eff. un-cleared km²).
4. **Pre-Unblinding Controls & Reproducibility:**
   - **Pre-unblinding synthetic controls (`N = 5,000`, commit `3e2fcf4`):** `8/8` gates PASS (`TPR = 1.0000`, `FPR = 0.0000`, rank-1 localization `1.0000`).
   - **Memory-bounded streaming & fresh-clone verification:** Tile-streaming peak RSS **`288.95 MiB`** (`< 400 MiB` budget enforced in `results/real_results.json`), **`8/8`** permanent `pytest` tests passing, and **`0.000000%` bit-for-bit fresh-clone match** across all headline metrics.

---

## Repository Structure

- `FREEZE.md` — Pre-unblinding protocol, model specifications, and pass gates (frozen at commit `3e2fcf4`).
- `ASSUMPTIONS.md` — Audited physical, geodetic, and raster assumptions.
- `RESULTS.md` — Complete unblinded tables, holiday decomposition, and top-15 pocket coordinates.
- `GRIEF.md` — Adversarial critique audit and explicit scope bounds.
- `STATUS.md` & `LAUNCH_FACTS.md` — Canonical summary metrics and audit provenance.
- `REFEREE_R1.md` & `REFEREE_R2.md` — Independent blind `CLEAN_ROOM` referee reports (R1 `MINOR REVISION` → R2 `VERDICT: ACCEPT`).
- `src/` — Geodesy (`geodesy.py`), POD models (`pod_models.py`), exact zero-FN tiled COG streaming (`streaming.py`), 5,000-trial synthetic controls (`controls.py`), and unblinded pipeline (`run_real_pipeline.py`).
- `tests/` — Permanent `pytest` suite (`8/8` tests: geodesy, POD models, `< 400 MiB` streaming RSS bound, `uint16 nodata=256` regression, and zero-FN overview-skip regression).
- `results/` — Compact JSON/CSV outputs (`real_results.json`, `synthetic_controls.json`, `top15_pockets.csv`). Large raw GeoTIFF/COG files (>5 MB) are excluded and fetched directly from AusSeabed (`GA eCat 120969`, DOI `10.4225/25/5b0cd3b139def`) and GMRT (`www.gmrt.org/services/GridServer`).

---

## Reproduction

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -e ".[dev]"

# 1. Run permanent regression test suite (offline, 8/8 tests)
pytest -v

# 2. Run 5,000 pre-unblinding synthetic controls (offline)
python -m src.controls

# 3. Run unblinded pipeline (requires AusSeabed 4-layer 5 m COGs, WFS GeoJSONs, and GMRT bathymetry in data/)
GDAL_CACHEMAX=16 python -m src.run_real_pipeline --data-dir data --sub-factor 100 --tile-macro-cells 25
```

![MH370 Phase-2 5 m SAS/SSS Coverage & POD Map](fig1_sas_pod_map.png)

---

## Citation

If you use this code, data provenance, or analysis, please cite:

> Pinho, R. (2026). *MH370 Phase-2 5 m SAS/SSS Swath Footprint & Terrain-Degraded POD Map (2026)* (Version 1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25168338 (Concept DOI: https://doi.org/10.5281/zenodo.25168337)

---

## AI-Assistance Disclosure

Directed by Ricardo Pinho; analysis, code, and independent blind `CLEAN_ROOM` refereeing (R1 and R2) were performed by AI agents; all headline numbers were reproduced bit-for-bit (`0.000000%` drift) from an isolated fresh clone (`8/8` pytest passed; `stream_peak_rss_mib = 288.95 MiB < 400 MiB`). AI systems are not listed as authors. Not externally peer-reviewed.
