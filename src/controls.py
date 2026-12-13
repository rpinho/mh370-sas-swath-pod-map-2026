"""Pre-unblinding synthetic control suite (N = 5,000 >= 4,500 trials).

1. Positive Control 1 (2,000 trials): Planted swath holidays (missing strips + multi-layer overlap + AUV infill).
2. Positive Control 2 (2,000 trials): Planted steep canyon/scarp shadows (100% pixel coverage over steep terrain).
3. Negative Control (1,000 trials): Clean flat fully-imaged mosaic (must yield 0% spurious gaps & 0 spurious pockets).
"""
from __future__ import annotations

import json
import time
from pathlib import Path
import numpy as np

from .geodesy import cell_area_km2_per_row, compute_terrain_metrics
from .pod_models import (
    ModelBParams,
    ModelCParams,
    extract_residual_pockets,
    model_a_reconciliation,
    model_b_koopman_pod,
    model_c_correlated_bayesian_pod,
)


def run_synthetic_controls(
    n_holiday_trials: int = 2000,
    n_canyon_trials: int = 2000,
    n_negative_trials: int = 1000,
    seed: int = 20261213,
    out_json: str | Path | None = None,
) -> dict:
    """Execute >= 4,500 synthetic controls and verify all pre-unblinding pass gates."""
    t0 = time.time()
    rng = np.random.default_rng(seed)

    # Synthetic corridor patch: 64 x 64 cells at 0.005 deg (~32 km x 35 km = ~1,000 km^2)
    nrows, ncols = 64, 64
    res_deg = 0.005
    lat_max = -35.0
    lon_min = 90.0
    lats = lat_max - (np.arange(nrows) + 0.5) * res_deg
    lons = lon_min + (np.arange(ncols) + 0.5) * res_deg
    area_row = cell_area_km2_per_row(lats, res_deg, res_deg)
    area_2d = np.broadcast_to(area_row[:, None], (nrows, ncols))
    wfs_mask = np.ones((nrows, ncols), dtype=bool)
    b_params = ModelBParams()
    c_params = ModelCParams()

    # -------------------------------------------------------------------------
    # 1. POSITIVE CONTROL 1: Planted Swath Holidays (2,000 trials)
    # -------------------------------------------------------------------------
    hol_tprs = np.empty(n_holiday_trials, dtype=np.float64)
    hol_area_rel_errs = np.empty(n_holiday_trials, dtype=np.float64)
    hol_auv_errs = np.empty(n_holiday_trials, dtype=np.float64)
    hol_pocket_hit = 0

    flat_slope = np.full((nrows, ncols), 0.5, dtype=np.float32)
    flat_relief = np.full((nrows, ncols), 2.0, dtype=np.float32)
    flat_tri = np.full((nrows, ncols), 1.5, dtype=np.float32)

    for t in range(n_holiday_trials):
        # Create a 2-layer mosaic (Deep Tow + AUV infill) with planted missing swath strips
        dt = np.ones((nrows, ncols), dtype=np.float32)
        auv = np.zeros((nrows, ncols), dtype=np.float32)

        # Plant 1 to 3 swath holiday strips of width 4..10 cells and length 20..50 cells
        n_strips = int(rng.integers(1, 4))
        planted_gap = np.zeros((nrows, ncols), dtype=bool)
        for _ in range(n_strips):
            w = int(rng.integers(4, 11))
            l = int(rng.integers(24, 52))
            if rng.random() < 0.5:
                r0 = int(rng.integers(4, nrows - l - 4))
                c0 = int(rng.integers(4, ncols - w - 4))
                dt[r0 : r0 + l, c0 : c0 + w] = 0.0
                planted_gap[r0 : r0 + l, c0 : c0 + w] = True
            else:
                r0 = int(rng.integers(4, nrows - w - 4))
                c0 = int(rng.integers(4, ncols - l - 4))
                dt[r0 : r0 + w, c0 : c0 + l] = 0.0
                planted_gap[r0 : r0 + w, c0 : c0 + l] = True

        # Optional partial AUV infill covering 20% of one edge of the gap
        infill_mask = np.zeros((nrows, ncols), dtype=bool)
        if rng.random() < 0.5:
            gr, gc = np.nonzero(planted_gap)
            n_fill = max(1, len(gr) // 5)
            infill_mask[gr[:n_fill], gc[:n_fill]] = True
            auv[infill_mask] = 1.0

        true_remaining_gap = planted_gap & (~infill_mask)
        f_union = np.maximum(dt, auv)
        k_eff = np.where(f_union > 0, 1.0, 0.0).astype(np.float32)
        f_auv_only = infill_mask.astype(np.float32)

        rec = model_a_reconciliation(
            wfs_union_mask=wfs_mask,
            f_union=f_union,
            per_layer_f={"dt": dt, "auv": auv},
            f_auv_only=f_auv_only,
            area_km2_row=area_row,
        )
        true_gap_km2 = float(np.sum(area_2d[true_remaining_gap]))
        est_gap_km2 = rec["internal_holidays_km2"]
        hol_area_rel_errs[t] = abs(est_gap_km2 - true_gap_km2) / max(true_gap_km2, 1e-9)

        true_auv_km2 = float(np.sum(area_2d[infill_mask]))
        hol_auv_errs[t] = abs(rec["auv_only_infill_km2"] - true_auv_km2)

        pod_b, _ = model_b_koopman_pod(f_union, k_eff, flat_slope, flat_relief, b_params)
        pod_c, miss_c, post = model_c_correlated_bayesian_pod(
            f_union, k_eff, flat_slope, flat_tri, wfs_mask, area_row, c_params
        )

        # Detection TPR on planted remaining gap cells (miss_c >= 0.50)
        detected = miss_c >= 0.50
        tp = int(np.sum(detected & true_remaining_gap))
        n_pos = int(np.sum(true_remaining_gap))
        hol_tprs[t] = tp / max(n_pos, 1)

        # Check pocket extraction on a subset (every 10th trial for speed, or all if fast -> fast enough for all!)
        if t < 400:
            pockets = extract_residual_pockets(
                wfs_mask, f_union, pod_b, pod_c, miss_c, post,
                flat_slope, flat_relief, flat_tri, area_row, lats, lons,
                miss_threshold=0.50, min_area_km2=10.0, top_k=5,
            )
            if pockets and pockets[0]["cause"] == "swath_holiday":
                hol_pocket_hit += 1

    # -------------------------------------------------------------------------
    # 2. POSITIVE CONTROL 2: Planted Steep Canyon / Scarp Shadows (2,000 trials)
    # -------------------------------------------------------------------------
    can_tpr_b = np.empty(n_canyon_trials, dtype=np.float64)
    can_tpr_c = np.empty(n_canyon_trials, dtype=np.float64)
    can_rank1_hits = 0
    full_cov = np.ones((nrows, ncols), dtype=np.float32)
    k_one = np.ones((nrows, ncols), dtype=np.float32)

    for t in range(n_canyon_trials):
        # Base flat seafloor at -4000 m + tiny noise
        depth = -4000.0 + rng.normal(0.0, 2.0, size=(nrows, ncols))
        # Plant a steep canyon/scarp ridge with slope ~20-35 deg
        # At 0.005 deg (~500 m cell), 1000 m drop over 4 cells = 250 m / 500 m -> ~26.5 deg!
        cw = int(rng.integers(6, 12))
        cl = int(rng.integers(20, 44))
        r0 = int(rng.integers(6, nrows - cl - 6))
        c0 = int(rng.integers(6, ncols - cw - 6))
        amp = float(rng.uniform(750.0, 1400.0))

        # V-shaped steep canyon cross-section
        x_prof = np.linspace(-1.0, 1.0, cw)
        canyon_prof = -amp * (1.0 - np.abs(x_prof))
        depth[r0 : r0 + cl, c0 : c0 + cw] += canyon_prof[None, :]

        slope_deg, relief_m, tri_m = compute_terrain_metrics(depth, lats, res_deg, res_deg)
        # True steep canyon interior cells (where planted slope >= 18 deg)
        steep_truth = np.zeros((nrows, ncols), dtype=bool)
        steep_truth[r0 + 1 : r0 + cl - 1, c0 + 1 : c0 + cw - 1] = (
            slope_deg[r0 + 1 : r0 + cl - 1, c0 + 1 : c0 + cw - 1] >= 18.0
        )
        n_steep = int(np.sum(steep_truth))

        pod_b, _ = model_b_koopman_pod(full_cov, k_one, slope_deg, relief_m, b_params)
        pod_c, miss_c, post = model_c_correlated_bayesian_pod(
            full_cov, k_one, slope_deg, tri_m, wfs_mask, area_row, c_params
        )

        can_tpr_b[t] = float(np.sum((pod_b < 0.50) & steep_truth)) / max(n_steep, 1)
        can_tpr_c[t] = float(np.sum((pod_c < 0.50) & steep_truth)) / max(n_steep, 1)

        if t < 400:
            pockets = extract_residual_pockets(
                wfs_mask, full_cov, pod_b, pod_c, miss_c, post,
                slope_deg, relief_m, tri_m, area_row, lats, lons,
                miss_threshold=0.50, min_area_km2=10.0, top_k=5,
            )
            if pockets:
                p0 = pockets[0]
                # Verify centroid falls inside planted canyon bounding box
                lat_lo = lats[r0 + cl - 1]
                lat_hi = lats[r0]
                lon_lo = lons[c0]
                lon_hi = lons[c0 + cw - 1]
                if (lat_lo <= p0["centroid_lat"] <= lat_hi) and (lon_lo <= p0["centroid_lon"] <= lon_hi):
                    can_rank1_hits += 1

    # -------------------------------------------------------------------------
    # 3. NEGATIVE CONTROL: Clean Flat Fully-Imaged Mosaic (1,000 trials)
    # -------------------------------------------------------------------------
    neg_spurious_gap_trials = 0
    neg_spurious_pocket_trials = 0
    neg_max_area_err = 0.0
    neg_min_pod_b = 1.0
    neg_min_pod_c = 1.0

    for t in range(n_negative_trials):
        depth = -4200.0 + rng.normal(0.0, 1.5, size=(nrows, ncols))
        slope_deg, relief_m, tri_m = compute_terrain_metrics(depth, lats, res_deg, res_deg)

        rec = model_a_reconciliation(
            wfs_union_mask=wfs_mask,
            f_union=full_cov,
            per_layer_f={"dt": full_cov},
            f_auv_only=np.zeros((nrows, ncols), dtype=np.float32),
            area_km2_row=area_row,
        )
        if rec["internal_holidays_km2"] > 1e-9:
            neg_spurious_gap_trials += 1
        neg_max_area_err = max(neg_max_area_err, abs(rec["internal_holidays_km2"]))

        pod_b, _ = model_b_koopman_pod(full_cov, k_one, slope_deg, relief_m, b_params)
        pod_c, miss_c, post = model_c_correlated_bayesian_pod(
            full_cov, k_one, slope_deg, tri_m, wfs_mask, area_row, c_params
        )
        neg_min_pod_b = min(neg_min_pod_b, float(np.min(pod_b)))
        neg_min_pod_c = min(neg_min_pod_c, float(np.min(pod_c)))

        if np.any(miss_c >= 0.50):
            neg_spurious_pocket_trials += 1

    elapsed_s = time.time() - t0
    total_trials = n_holiday_trials + n_canyon_trials + n_negative_trials

    hol_mean_tpr = float(np.mean(hol_tprs))
    hol_max_rel_err = float(np.max(hol_area_rel_errs))
    can_mean_tpr_b = float(np.mean(can_tpr_b))
    can_mean_tpr_c = float(np.mean(can_tpr_c))
    can_rank1_rate = can_rank1_hits / 400.0
    hol_pocket_rate = hol_pocket_hit / 400.0
    neg_fpr = neg_spurious_gap_trials / float(n_negative_trials)
    neg_pocket_fpr = neg_spurious_pocket_trials / float(n_negative_trials)

    gates = {
        "total_trials_ge_4500": total_trials >= 4500,
        "pos1_holiday_tpr_gt_95pct": hol_mean_tpr > 0.95,
        "pos1_area_err_lt_1pct": hol_max_rel_err < 0.01,
        "pos2_canyon_tpr_b_gt_95pct": can_mean_tpr_b > 0.95,
        "pos2_canyon_tpr_c_gt_95pct": can_mean_tpr_c > 0.95,
        "pos2_canyon_rank1_gt_95pct": can_rank1_rate > 0.95,
        "neg_zero_spurious_gaps": neg_fpr == 0.0,
        "neg_zero_spurious_pockets": neg_pocket_fpr == 0.0,
    }
    all_passed = all(gates.values())

    report = {
        "seed": seed,
        "total_trials": total_trials,
        "elapsed_seconds": round(elapsed_s, 2),
        "all_gates_passed": all_passed,
        "gates": gates,
        "positive_control_1_swath_holidays": {
            "n_trials": n_holiday_trials,
            "mean_tpr": hol_mean_tpr,
            "p05_tpr": float(np.percentile(hol_tprs, 5)),
            "max_relative_area_error": hol_max_rel_err,
            "max_auv_infill_abs_err_km2": float(np.max(hol_auv_errs)),
            "rank1_holiday_pocket_rate_n400": hol_pocket_rate,
        },
        "positive_control_2_canyon_shadows": {
            "n_trials": n_canyon_trials,
            "mean_tpr_model_b": can_mean_tpr_b,
            "mean_tpr_model_c": can_mean_tpr_c,
            "rank1_canyon_localization_rate_n400": can_rank1_rate,
        },
        "negative_control_clean_flat": {
            "n_trials": n_negative_trials,
            "spurious_gap_fpr": neg_fpr,
            "spurious_pocket_fpr": neg_pocket_fpr,
            "max_area_error_km2": neg_max_area_err,
            "min_pod_b": neg_min_pod_b,
            "min_pod_c": neg_min_pod_c,
        },
    }

    if out_json is not None:
        out_path = Path(out_json)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(report, indent=2), encoding="utf-8")

    return report


if __name__ == "__main__":
    rep = run_synthetic_controls(out_json="results/synthetic_controls.json")
    print(json.dumps(rep, indent=2))
    if not rep["all_gates_passed"]:
        raise SystemExit(1)
