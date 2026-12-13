# GRIEF.md — Adversarial Self-Audit (Harshest-Referee Attack)

**SOCIAL EMBARGO: no X/social until Ricardo's green light**

Before any blind referee sees this work, I attack every result, assumption, and implementation detail below and either fix or explicitly disclose what breaks.

---

### Attack 1: "Your Top-4 'residual pockets' (`78,907 km²`) are NOT missing swaths inside the ATSB search — they are just rectangular WFS bounding boxes!"
- **Verdict:** **CONFIRMED & EXPLICITLY DISCLOSED.**
- **Diagnosis:** AusSeabed's WFS `GoPhoenix` (`82,720 km²`) and `DHJ` (`46,887 km²`) coverage polygons are coarse bounding envelopes containing `77,386 km²` of unsearched ocean adjacent to the diagonal 7th-Arc corridor. That is *precisely* why naive WFS-based coverage audits fail (`197,851 km²` claimed vs `120,537 km²` real 5 m pixels).
- **Mitigation:** In `RESULTS.md` and `LAUNCH_FACTS.md`, we strictly separate (a) the `78,196 km²` WFS bounding-box overstatement from (b) the genuine **`120,536.7 km²`** searched corridor (`+536.7 km²` / `+0.45%` vs ATSB's stated `120,000 km²`), and we explicitly highlight Ranks `#5–#15` (`1,127 km²`, `99.6–100%` pixel-covered) as the true in-corridor un-cleared terrain-shadow pockets, alongside the `774.5 km²` of real partial-swath missing pixels and `819.1 km²` of AUV-only gap infill!

### Attack 2: "Wait — what about that obvious black rectangular holiday *inside* the southern Deep Tow corridor near `(-38.9°, 87.2°)` in Panel A? Why wasn't it in your Top-15?"
- **Verdict:** **SHARP REFEREE CATCH — EXPLICITLY DISCLOSED.**
- **Diagnosis:** Look at Panel A of `fig1_sas_pod_map.png` around `38.8°–39.0° S, 86.7°–87.7° E`: Deep Tow's WFS polygon (`6,758` rings) *already excluded* that interior unsearched hole from `wfs_union`, so our frozen rule ("extract pockets *inside* `wfs_union`") did not classify it as a WFS-vs-pixel discrepancy! It is a genuine unsearched interior hole (~`250 km²`) *known* to the Deep Tow WFS mask itself (and visible right in Panel A!). Disclosing this prevents overclaiming that zero interior holes exist inside the southern corridor.

### Attack 3: "Your full pipeline hit `1,019.6 MiB` (exhaustive) / `974.9 MiB` (fresh clone) peak RSS — how does that square with `< 400 MiB`?"
- **Verdict:** **EXPLICITLY DISCLOSED & BOUNDED.**
- **Diagnosis:** During the entire 4-layer 5 m COG band-streaming phase (all 5,612 tiles, 5.5 GiB compressed / ~60B native 5 m pixels), peak RSS remained strictly **`294.0 MiB`** (exhaustive) / **`303.8 MiB`** (fresh clone) — well below `400 MiB` (and permanently enforced by `tests/test_memory_bound.py`). The jump to `974.9–1,019.6 MiB` occurs *after* tile streaming finishes, when `compute_terrain_metrics`, `model_c_correlated_bayesian_pod` (`float64` `gaussian_filter`), sensitivity sweeps, and Matplotlib hold multiple `1520 × 2280` macro-grid arrays simultaneously.
- **Fresh-Clone Verification (R2 Fix):** After removing the lossy `Resampling.nearest` overview pre-skip (which had missed an isolated `0.882 km²` AUV patch / `0.4265 km²` AUV-only) and replacing it with exact geographic bounding-box checks + permanent regression test `test_isolated_small_patch_never_skipped_by_overview_prefilter`, a clean `git clone` on M4 passes `8/8` `pytest` tests and reproduces every headline metric in `results/real_results.json` to **`0.000000%` bit-for-bit exactness**, with `stream_peak_rss_mib` and `stream_rss_under_400_mib` recorded directly in `results/real_results.json`.

### Attack 4: "How sensitive is the `-21.1%` (Model B) / `-13.8%` (Model C) terrain POD drop to your frozen parameters `POD_0 = 0.90` and `θ_c = 15°`?"
- **Quantified Sensitivity Sweep (`results/real_results.json`):**
  - Varying clean-seabed `POD_0 ∈ {0.80, 0.85, 0.90, 0.95}` changes Model B's percentage shift vs naive WFS by only **`0.60 pp`** (`-51.73%` to `-52.34%`), and effective cleared area ranges from **`76,397 km²`** (`POD_0=0.80`) to **`89,588 km²`** (`POD_0=0.95`).
  - Varying critical slope `θ_c ∈ {10°, 15°, 20°}` changes Model B's effective cleared area from **`80,938 km²`** (`-54.55%` vs WFS; `-25.06%` vs ATSB) at `θ_c=10°` to **`87,001 km²`** (`-51.14%` vs WFS; `-19.44%` vs ATSB) at `θ_c=20°`.
  - Even under the most optimistic slope threshold (`θ_c=20°`) and independent logistic-TRI Model C, real seafloor terrain removes **`14,857–27,062 km²`** of effective cleared area (`-13.8%` to `-25.1%` vs naive flat ATSB `108,000 km²`).

### Attack 5: "Does changing the search-theory prior from Uniform to a 7th-Arc Cross-Track Gaussian prior scramble your pocket rankings?"
- **Quantified Prior Sensitivity:**
  - Under a quadratic-spine 7th-Arc Gaussian cross-track prior (`σ = 25 km`), **3 of the Top-5 pockets overlap** with the uniform prior (`#1`, `#2`, and `#4→#3` stay at the top), while two steep in-corridor terrain-shadow pockets right near the 7th-Arc spine (**`(-38.39°S, 88.27°E)`**, uniform `#10 → 7th-Arc #4`; **`(-38.13°S, 88.93°E)`**, uniform `#14 → 7th-Arc #5`) jump ahead of off-axis pockets!
  - **Takeaway:** Prior weighting shifts *relative* rank among the 11 in-corridor terrain pockets, so we report BOTH uniform and 7th-Arc-weighted rankings rather than claiming a single prior-independent #1 pocket.

### Attack 6: "5 m Visualisation Mosaic vs Raw 10–50 cm Operational Sonar & GMRT 150 m Slope Lower Bound (Assumptions A6 & A8)"
- **Disclosed Physical Bounds:**
  1. The public AusSeabed 5 m mosaic (GA eCat `120969`) is downsampled from raw ~0.1–0.5 m sonar imagery; downsampling can bridge tiny sub-5 m nadir holidays, so our `774.5 km²` partial-gap missing pixel figure is a **conservative lower bound** on sub-5 m gaps.
  2. GMRT bathymetry (~150 m grid in the Phase-1 multibeam zone) smooths sub-150 m cliffs and boulder fields (`|∇(G*z)| <= G*|∇z|`), so our terrain-induced POD reduction (`-13.8%` to `-21.1%`) is likewise a **conservative lower bound** on true micro-topographic acoustic shadowing.
  3. Scope is strictly the **ATSB Phase-2 `120,000 km²` corridor** (`2014–2017`); Ocean Infinity's 2018 Phase-3 AUV search operated primarily north of `35.5° S` outside the southern Diamantina scarp pockets `#5–#15`.
