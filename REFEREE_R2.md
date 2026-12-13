# REFEREE_R2.md — Blind `CLEAN_ROOM` Referee Final Audit (Lead #67: MH370 SAS/SSS Swath Footprint & POD Map)

- **Target Repository:** `rpinho/mh370-sas-swath-pod-map-2026` (development workspace `mh370_sas_swath_pod_map`)
- **Audited Commit (`HEAD`):** `5b96e3a` (diff audited: `dc589df..5b96e3a`, including `5a729f9` + `5b96e3a`)
- **Pre-Unblinding Freeze Commit:** `3e2fcf4`
- **Verification Host:** Isolated clean-room Apple Silicon verification host (fresh git clone, isolated Python venv)
- **Timestamp (UTC):** 2026-12-13T22:43:30Z
- **Embargo:** `SOCIAL EMBARGO` honored (zero external/social/outreach actions)

## VERDICT: ACCEPT

All required R1 revisions (`R1` and `R2`) and all non-blocking polish items have been cleanly resolved, permanently regression-tested, and independently verified on a fresh clone on M4.

---

## 1. R1 Revision Checklist Verification (`git diff dc589df..5b96e3a`)

| Item | Status | Verification Evidence |
|---|---|---|
| **R1 — `RESULTS.md` Rank `#11/#12` & Prose** | **VERIFIED FIXED** | `RESULTS.md:83` updated Rank `#11` `max_slope_deg` from `27.6°` to `25.6°` (matching `results/real_results.json:421` `25.647°`). `RESULTS.md:84` updated Rank `#12` to `component_id=518` (`-36.458..-36.343°S, 90.188..90.288°E`, centroid `-36.394, 90.235`, `70.2 km²`, `48.5` eff. un-cleared km², slope `12.45° / 28.5°`, `POD_B/C = 0.225 / 0.309`), matching `results/real_results.json:427-448` and `results/top15_pockets.csv:13`. `RESULTS.md:89` updated to `"9 of the 11"` in `36.7°–39.4° S, 87.5°–89.6° E`, plus mid-corridor `36.39° S, 90.23° E` (Rank `#12`) and northern `35.48° S, 91.83° E` (Rank `#11`). |
| **R2 — Remove Lossy `Resampling.nearest` Overview Skip + Regression Test** | **VERIFIED FIXED** | `src/streaming.py:244-262` replaced the lossy `512×512` `Resampling.nearest` overview pre-skip with an exact geographic bounding-box tile-presence mask (mathematically zero-FN). Permanent regression test `test_isolated_small_patch_never_skipped_by_overview_prefilter` added at `tests/test_memory_bound.py:121-150` (plants a `4×4` valid patch in a `1600×1600` tiled raster with `Resampling.nearest` overviews and asserts exact 16-subpixel recovery). |
| **R2 — Bit-for-Bit Fresh-Clone Match (`0.000000%`)** | **VERIFIED FIXED** | `git diff dc589df..5b96e3a -- results/real_results.json` shows **ZERO changed lines** across all 593 scientific metric lines (`cog_headers`, `terrain`, `model_a`, `model_b`, `model_c`, `top15_pockets`, `sensitivity`) — exact `0.000000%` (`diff = 0.000e+00`) bit-for-bit reproduction from `5b96e3a`! |
| **Fresh-Clone `pytest` (`8/8`) on M4** | **PASS** | Clean `git clone` of `5b96e3a` on M4 ran `pytest -v`: **`8 passed in 6.70s`**. |
| **Polish 1 — Streaming RSS Telemetry in JSON** | **VERIFIED FIXED** | `src/run_real_pipeline.py:408-409` now records `"stream_peak_rss_mib": 288.95` and `"stream_rss_under_400_mib": true` directly in `results/real_results.json:4-5` (alongside full-grid `"peak_rss_mib": 1010.28`, `"rss_under_400_mib": false`). |
| **Polish 2 — Harmonized Effective Mean POD & Holiday Sum** | **VERIFIED FIXED** | `RESULTS.md:50-56` harmonized column 5 to `on 119,655 km² imaged inside WFS` (`0.914` Flat, `0.712` Model B with `0.713` total/total disclosed, `0.778` Model C). `RESULTS.md:37` added `(+ 35.6 km² in >=95% cells)` so the holiday decomposition sums cleanly to `78,196.4 km²`. |

---

## 2. Final Sign-Off
- **Final Verdict:** **`VERDICT: ACCEPT`**
- **Scope & Embargo:** Pre-unblinding discipline (`3e2fcf4`), `5,000` synthetic controls (`8/8` gates), `8/8` permanent `pytest` tests, `< 400 MiB` tile-streaming peak RSS (`288.95 MiB`), and exact `0.000000%` bit-for-bit fresh-clone reproducibility on M4 are all verified. `SOCIAL EMBARGO` remains in effect.
