# REFEREE_R1.md — Blind `CLEAN_ROOM` Referee Report (Lead #67: MH370 SAS/SSS Swath Footprint & POD Map)

- **Target Repository:** `rpinho/mh370-sas-swath-pod-map-2026` (development workspace `mh370_sas_swath_pod_map`)
- **Audited Commit (`HEAD`):** `dc589df7968117962b13d98ff748163e1e0819b1`
- **Pre-Unblinding Freeze Commit:** `3e2fcf41aad25790038b55df3544f06bf361810e`
- **Verification Host:** Isolated clean-room Apple Silicon verification host (fresh git clone, isolated Python venv)
- **Timestamp (UTC):** 2026-12-13T22:16:00Z
- **Embargo:** `SOCIAL EMBARGO` honored (zero external/social/outreach actions)

## VERDICT: MINOR REVISION

The underlying scientific analysis, pre-registration discipline, synthetic control suite, and headline numerical findings are **independently verified and scientifically sound**. However, the blind audit uncovered **two concrete defects** that require targeted fixes before `ACCEPT`: (1) a **table/data transcription mismatch in `RESULTS.md:83-84,89`** where Rank `#12` does not match `results/real_results.json` or `results/top15_pockets.csv`, and (2) the **`Resampling.nearest` overview pre-skip added post-run in `src/streaming.py:244-270`**, which contradicts its own `"exact zero-FN skip"` comment and explains the `0.00035%–0.00055%` fresh-clone drift.

---

## 1. Independent Verification Summary (M4 Clean Fresh Clone)

A clean `git clone` of `dc589df` was created on M4 (`/tmp/referee_r1_mh370_sas`), symlinked to the read-only public `data/` directory, and verified end-to-end:

| Check | Status | Exact Independent Measurement (M4) |
|---|---|---|
| **Git Pre-Registration Ordering** | **PASS** | `3e2fcf4` (`FREEZE.md`, `ASSUMPTIONS.md`, 3 POD models, `5,000` controls) committed `16:20:10 -0500`; pre-unblinding schema/streaming fixes `d946e6d` (`16:22:11`) & `c80e609` (`16:33:14`); unblinding `f9636c5` (`16:55:50`); final telemetry `dc589df` (`17:05:25`). |
| **Fresh-Clone `pytest`** | **PASS** | **`7 passed in 9.64s`** (`test_geodesy.py`, `test_memory_bound.py`, `test_pod_models.py`). |
| **Synthetic Controls (`N = 5,000`)** | **PASS** | **Bit-for-bit identical** to `results/synthetic_controls.json` (`8/8` gates PASS; only `elapsed_seconds` differed: `23.66s` vs `20.04s`). |
| **Naive WFS Union Area** | **PASS (Exact)** | `197,851.243011 km²` vs committed `197,851.243011 km²` (`0.000000%` diff; `+64.88%` vs ATSB `120,000 km²`). |
| **Real 4-Layer 5 m Pixel Union** | **PASS (`-0.00035%`)** | `120,536.296156 km²` (fresh clone) vs `120,536.722633 km²` (committed exhaustive; `+0.45%` vs ATSB `120,000 km²`). Diff = `-0.426477 km²` (see Finding #2). |
| **AUV-Only Gap Infill** | **PASS (`-0.052%`)** | `818.648446 km²` (fresh clone) vs `819.074924 km²` (committed exhaustive). Diff = `-0.426477 km²`. |
| **Model B Effective Cleared Area** | **PASS (`-0.00047%`)** | `85,232.224535 km²` (fresh clone) vs `85,232.623855 km²` (committed; `POD = 0.713` total/total, `0.712` inside-WFS). |
| **Model C Effective Cleared Area** | **PASS (`-0.00047%`)** | `93,142.768951 km²` (fresh clone) vs `93,143.207677 km²` (committed). |
| **Cross-Model Spearman `ρ`** | **PASS (`+0.0005%`)** | `0.977447` (fresh clone) vs `0.977442` (committed). |
| **Top Canyon-Shadow Pockets (`#5–#7`)** | **PASS (Exact)** | Ranks `#2–#15` match committed `results/real_results.json` to `< 1e-4 km²` (`#5` at `-38.383°..-37.383°S`, `#6` at `-37.373°..-36.913°S`, `#7` at `-37.108°..-36.668°S`). Only Rank `#1` (GoPhoenix WFS box) shifted by `+0.5035 km²` due to the missed AUV patch. |
| **Streaming vs Full-Grid Peak RSS** | **PASS (Disclosed)** | Streaming peak RSS = **`307.4 MiB`** (`< 400 MiB`, matching `GRIEF.md:20` `294.0–303.8 MiB`); post-streaming full-grid peak RSS = **`974.6 MiB`** (matching `GRIEF.md:18-20` `974.9–1,019.6 MiB`). |

---

## 2. Required Revisions (Must Fix for `ACCEPT`)

### R1. Table & Prose Mismatch in `RESULTS.md:83-84,89` vs `results/real_results.json` & `results/top15_pockets.csv`
- **Locations:**
  - `RESULTS.md:84` vs `results/real_results.json:427-448` and `results/top15_pockets.csv:13`
  - `RESULTS.md:83` vs `results/real_results.json:421` and `results/top15_pockets.csv:12`
  - `RESULTS.md:89`
- **Defect:**
  1. **`RESULTS.md:84` (Rank `#12`)** reports a completely different pocket (`lat -38.248° to -38.018°`, `lon 88.538° to 88.748°`, centroid `(-38.128, 88.641)`, area `69.9 km²`, eff. un-cleared `48.9 km²`, slope `13.57° / 29.1°`, `POD_B/C = 0.205 / 0.300`) than what is actually in `results/real_results.json:427-448` and `results/top15_pockets.csv:13` (`component_id=518`, `lat -36.458° to -36.343°`, `lon 90.188° to 90.288°`, centroid `(-36.394, 90.235)`, area `70.2 km²`, eff. un-cleared `48.5 km²`, slope `12.45° / 28.5°`, `POD_B/C = 0.225 / 0.309`).
  2. **`RESULTS.md:83` (Rank `#11`)** lists `max_slope_deg = 27.6°`, whereas `results/real_results.json:421` and `results/top15_pockets.csv:12` report `25.647°` (`25.6°`).
  3. **`RESULTS.md:89`** states `"10 of the 11 top genuine in-corridor terrain-shadow pockets cluster along the southern Diamantina / Broken Ridge fracture-zone scarp between 36.7°–39.4° S, 87.5°–89.6° E, with a single northern canyon pocket at 35.48° S, 91.83° E."` With Rank `#12` corrected to `-36.394° S, 90.235° E`, the true count is **9 of 11** in `36.7°–39.4° S, 87.5°–89.6° E`, plus one mid-corridor pocket at `-36.39° S, 90.23° E` and one northern pocket at `-35.48° S, 91.83° E`.
- **Required Fix:** Regenerate the Top-15 Markdown table in `RESULTS.md:71-89` directly from `results/real_results.json` / `results/top15_pockets.csv` (eliminating manual transcription) and update `RESULTS.md:89` accordingly.

### R2. Root Cause of `0.00035%–0.00055%` Fresh-Clone Drift & False `"exact zero-FN"` Claim (`src/streaming.py:244-270`)
- **Location:** `src/streaming.py:244-270` (specifically line 244 comment and line 256 `Resampling.nearest`)
- **Diagnosis:**
  - The fresh-clone drift is **100% deterministic** (zero float/parallel nondeterminism; `deeptow_sss`, `gophoenix_sas`, `dhj_sas`, and `wfs_union_km2` match to `0.000000%`).
  - `results/real_results.json` was produced by commit `c80e609` (exhaustive tile streaming, `1167.49 s`), and then commit `f9636c5` added a `512×512` `Resampling.nearest` overview pre-skip (`src/streaming.py:244-270`) with the comment `"exact zero-FN skip for empty ocean tiles"`.
  - Because `Resampling.nearest` subsamples a single pixel per ~2 km × 2 km overview cell, it **falsely skips** an isolated `0.8824 km²` AUV patch (`0.4265 km²` AUV-only) inside the GoPhoenix WFS box. While scientifically negligible (`0.00035%`), it breaks exact bit-for-bit fresh-clone reproducibility (`SWARM_IT_RULES.md` #7) and renders the comment at `src/streaming.py:244` factually false.
- **Required Fix:**
  - Replace `Resampling.nearest` at `src/streaming.py:256` with `Resampling.max` (or remove the lossy `nearest` pre-skip; note for `uint16 nodata=256` DHJ, `Resampling.max` would smear `256`, so either mask/exclude `nodata` or only skip when a layer has `nodata in (None, 0)` with `Resampling.max`, or simply remove the `512×512` `nearest` pre-skip / guard it behind a flag).
  - Add a permanent `pytest` regression test in `tests/test_memory_bound.py` verifying that a small isolated valid patch is never falsely skipped by `stream_aggregate_layers`.
  - Confirm that a fresh clone of the revised `HEAD` reproduces `results/real_results.json` to **`0.000000%`** (or regenerate `results/real_results.json` from `HEAD` if `HEAD` changes).

---

## 3. Minor Observations & Recommended Polish (Non-Blocking)

1. **Machine-Verifiable Streaming RSS Telemetry (`src/run_real_pipeline.py:244,405-410`):**
   - `run_real_pipeline.py:244` computes `rss_after_stream = get_peak_rss_mib()` and prints it to stdout, but lines `405-410` only write total `peak_rss_mib` (`1019.61`, `rss_under_400_mib: false`) to `results/real_results.json`. Adding `"stream_peak_rss_mib": round(rss_after_stream, 2)` and `"stream_rss_under_400_mib": rss_after_stream < 400.0` to `summary` will make the `< 400 MiB` tile-streaming bound machine-verifiable directly in `results/real_results.json`.
2. **Effective Mean POD Denominator Consistency (`RESULTS.md:50-56`):**
   - Column 5 of `RESULTS.md:50` is labeled `Effective Mean POD (on 120,537 km² imaged)`. Using `120,536.7 km²` (total imaged) as denominator with inside-WFS numerators gives `109,354.6 / 120,536.7 = 0.907` (Flat) and `93,143.2 / 120,536.7 = 0.773` (Model C), whereas Model B uses total/total (`85,883.6 / 120,536.7 = 0.713`; inside-WFS/total is `0.707`, inside-WFS/inside-WFS is `85,232.6 / 119,654.8 = 0.712`). Using a consistent inside-WFS denominator (`119,654.8 km²` → `0.914`, `0.712`, `0.778`) or reporting total cleared area for Model C too avoids a `~0.5 pp` denominator mismatch.
3. **Internal Holidays Decomposition Note (`RESULTS.md:37`):**
   - `zero_gap_cells_km2` (`77,386.3 km²`) + `partial_gap_missing_km2` (`774.5 km²`) = `78,160.8 km²`, which is `35.6 km²` less than `internal_holidays_km2` (`78,196.4 km²`). The remaining `35.6 km²` comes from cells in the `clean_cov` bucket (`0.95 <= f_union < 1.0`). Worth adding a 5-word parenthetical (`+ 35.6 km² in >=95% cells`) so the table sums cleanly.

---

## 4. Sign-Off
- **Verdict:** **`VERDICT: MINOR REVISION`**
- **Action Required:** Fix R1 (`RESULTS.md:83-84,89` Rank `#11/#12` mismatch) and R2 (`src/streaming.py:244-270` `Resampling.nearest` FN skip + regression test + bit-for-bit fresh-clone match), then resubmit for R2 spot-check.
