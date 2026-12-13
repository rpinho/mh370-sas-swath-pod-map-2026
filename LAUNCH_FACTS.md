# LAUNCH_FACTS.md — Lead #67: MH370 SAS/SSS Swath Footprint & POD Map

**SOCIAL EMBARGO: no X/social until Ricardo's green light**

- **Status:** Independent Blind `CLEAN_ROOM` Referee R2 **`VERDICT: ACCEPT`** (audited commit `5b96e3a`; fresh-clone verified bit-for-bit)
- **Pre-Unblinding Freeze Commit:** `3e2fcf4` (schema/regression fix `d946e6d`, streaming optimization `c80e609`, deliverables `f9636c5`)
- **Public Data Provenance:**
  - AusSeabed 4-layer 5 m Phase-2 Sonar Mosaic (GA eCat `120969`, DOI `10.4225/25/5b0cd3b139def`, `files.ausseabed.gov.au/survey/MH370-Phase2-SOnarImagery-Backscatter-5m-2018.zip`)
  - AusSeabed Phase-2 WFS Coverage Polygons (`warehouse.ausseabed.gov.au/geoserver/ows`)
  - GMRT High-Resolution Bathymetry (`www.gmrt.org/services/GridServer`, `layer=topo`, `resolution=high`)
- **Synthetic Controls (`N = 5,000 >= 4,500`, pre-unblinding):** **100% PASS (8/8 gates)**
  - Planted swath holidays (2,000 trials): `mean TPR = 1.0000`, `max rel area error = 8.03e-15`, `rank-1 rate = 1.0000`
  - Planted steep canyon shadows (2,000 trials): `mean TPR_B = 1.0000`, `mean TPR_C = 1.0000`, `rank-1 localization = 1.0000`
  - Clean flat negative controls (1,000 trials): `FPR = 0.0000` (0 spurious gaps, 0 spurious pockets)
- **Exact Unblinded Numbers:**
  - Naive WFS union area: **`197,851.2 km²`** (`+77,851.2 km²` / `+64.88%` vs ATSB `120,000 km²`)
  - Real 4-layer 5 m pixel union (total): **`120,536.7 km²`** (`+536.7 km²` / `+0.45%` vs ATSB `120,000 km²`)
  - Internal holidays inside WFS envelope: **`78,196.4 km²`** (`39.52%` of WFS; dominated by GoPhoenix & DHJ zero-hole WFS bounding boxes)
  - AUV-only gap infill: **`819.1 km²`**; partial-swath missing pixels: **`774.5 km²`**
  - Model B effective cleared area: **`85,232.6 km²`** (`-52.13%` vs naive WFS `178,066 km²`; `-21.08%` vs naive ATSB `108,000 km²`; effective mean `POD = 0.713`)
  - Model C effective cleared area: **`93,143.2 km²`** (`-47.69%` vs naive WFS; `-13.76%` vs naive ATSB; cross-model Spearman **`ρ = 0.9774`**)
  - #1 genuine in-corridor un-cleared pocket (Rank #5 overall): **`lat [-38.383°, -37.383°], lon [87.773°, 88.713°]`**, `226.9 km²`, `mean slope = 20.66°` (`max = 36.34°`), `POD_B = 0.109`, `175.8 eff. un-cleared km²`
- **Permanent Pytest Suite:** `8/8` passing (`tests/test_geodesy.py`, `tests/test_pod_models.py`, `tests/test_memory_bound.py`), including `< 400 MiB` tile-streaming peak RSS enforcement (`stream_peak_rss_mib < 400.0` recorded directly in `results/real_results.json`), `uint16 nodata=256` regression test, and `test_isolated_small_patch_never_skipped_by_overview_prefilter`.
- **Fresh-Clone Reproducibility (M4):** Clean `git clone` passes `8/8` `pytest` tests and reproduces `results/real_results.json` to **`0.000000%` exact bit-for-bit match** (`wfs_union = 197,851.2430 km²`, `pixel_union = 120,536.7226 km²`, `Model B = 85,232.6239 km²`, `Model C = 93,143.2077 km²`, `Spearman ρ = 0.977442`).
