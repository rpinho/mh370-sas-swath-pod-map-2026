# STATUS.md — Lead #67: MH370 SAS/SSS Swath Footprint & POD Map

**SOCIAL EMBARGO: no X/social until Ricardo's green light**

- **Last Updated (UTC):** 2026-12-13T22:42:00Z
- **Phase:** COMPLETE — Independent Blind `CLEAN_ROOM` Referee R2 **`VERDICT: ACCEPT`** (audited commit `5b96e3a`)
- **Completed:**
  - Pre-unblinding `FREEZE.md` + `ASSUMPTIONS.md` + `5,000` synthetic controls (8/8 PASS) committed at `3e2fcf4`.
  - Addressed all R1 referee items (`REFEREE_R1.md`):
    - **R1:** Fixed Rank `#11` (`max_slope = 25.6°`), Rank `#12` (`component_id=518`, `-36.458°..-36.343°S, 90.188°..90.288°E`, `70.2 km²`, `48.5` eff. un-cleared km²), and summary sentence ("9 of 11" + mid-corridor + northern) in `RESULTS.md`.
    - **R2:** Removed lossy `Resampling.nearest` overview pre-skip in `src/streaming.py` (replaced with exact geographic bounding-box overlap, 100% zero-FN) + added permanent regression test `test_isolated_small_patch_never_skipped_by_overview_prefilter` (`8/8` pytest).
    - **Polish:** Recorded `stream_peak_rss_mib = 288.95` and `stream_rss_under_400_mib = true` in `results/real_results.json`, harmonized inside-WFS effective mean POD denominator (`119,654.8 km²`), and added `+ 35.6 km² in >=95% cells` note in `RESULTS.md`.
  - **R2 Fresh-Clone Verification (M4):** Clean `git clone` passed **`8/8` `pytest`** (7.46s) and reproduced ALL 7 headline metrics to **`0.000e+00` (`0.000000%` bit-for-bit exact match)** with `stream_peak_rss_mib = 288.95 MiB < 400 MiB`.
- **Next:** Archived to public GitHub (`rpinho/mh370-sas-swath-pod-map-2026`) and Zenodo under `SOCIAL EMBARGO: no X/social until Ricardo's green light`.
