"""Permanent unit tests for Models A, B, C and residual pocket extraction."""
from __future__ import annotations

import numpy as np
from src.geodesy import cell_area_km2_per_row
from src.pod_models import (
    ModelBParams,
    ModelCParams,
    extract_residual_pockets,
    model_a_reconciliation,
    model_b_koopman_pod,
    model_c_correlated_bayesian_pod,
)


def test_model_a_exact_reconciliation_no_double_counting():
    nrows, ncols = 20, 20
    lats = -36.0 - np.arange(nrows) * 0.005
    area_row = cell_area_km2_per_row(lats, 0.005, 0.005)
    wfs = np.ones((nrows, ncols), dtype=bool)

    # Layer 1 covers left half + middle strip (cols 0..11), Layer 2 covers middle strip + right gap fill (cols 8..15)
    # Cols 16..19 are a true holiday!
    l1 = np.zeros((nrows, ncols), dtype=np.float32)
    l2 = np.zeros((nrows, ncols), dtype=np.float32)
    l1[:, :12] = 1.0
    l2[:, 8:16] = 1.0
    f_union = np.maximum(l1, l2)
    f_auv_only = ((l2 > 0) & (l1 == 0)).astype(np.float32)

    rec = model_a_reconciliation(wfs, f_union, {"dt": l1, "auv": l2}, f_auv_only, area_row)
    expected_wfs = float(np.sum(area_row) * ncols)
    expected_union = float(np.sum(area_row) * 16)
    expected_holiday = float(np.sum(area_row) * 4)
    expected_auv_only = float(np.sum(area_row) * 4)

    assert np.isclose(rec["wfs_union_km2"], expected_wfs, rtol=1e-6)
    assert np.isclose(rec["pixel_union_inside_wfs_km2"], expected_union, rtol=1e-6)
    assert np.isclose(rec["internal_holidays_km2"], expected_holiday, rtol=1e-6)
    assert np.isclose(rec["auv_only_infill_km2"], expected_auv_only, rtol=1e-6)
    assert np.isclose(rec["internal_holiday_pct_of_wfs"], 20.0, atol=1e-6)


def test_model_b_and_c_monotonicity_and_posterior_normalization():
    nrows, ncols = 30, 30
    lats = -36.0 - np.arange(nrows) * 0.005
    lons = 90.0 + np.arange(ncols) * 0.005
    area_row = cell_area_km2_per_row(lats, 0.005, 0.005)
    wfs = np.ones((nrows, ncols), dtype=bool)
    f_union = np.ones((nrows, ncols), dtype=np.float32)
    k_eff = np.ones((nrows, ncols), dtype=np.float32)

    slope_flat = np.zeros((nrows, ncols), dtype=np.float32)
    slope_steep = np.full((nrows, ncols), 25.0, dtype=np.float32)
    rel_flat = np.zeros((nrows, ncols), dtype=np.float32)
    rel_steep = np.full((nrows, ncols), 250.0, dtype=np.float32)

    pod_b_flat, _ = model_b_koopman_pod(f_union, k_eff, slope_flat, rel_flat, ModelBParams())
    pod_b_steep, _ = model_b_koopman_pod(f_union, k_eff, slope_steep, rel_steep, ModelBParams())
    assert float(np.mean(pod_b_flat)) > 0.89
    assert float(np.mean(pod_b_steep)) < 0.05

    # Multi-pass k=2 must strictly increase POD over k=1 where 0 < POD < 1
    pod_b_k2, _ = model_b_koopman_pod(f_union, np.full_like(k_eff, 2.0), slope_flat, rel_flat, ModelBParams())
    assert np.all(pod_b_k2 > pod_b_flat)

    pod_c, miss_c, post = model_c_correlated_bayesian_pod(
        f_union, k_eff, slope_steep, rel_steep, wfs, area_row, ModelCParams()
    )
    assert np.isclose(float(np.sum(post)), 1.0, atol=1e-5)
    assert float(np.mean(pod_c)) < 0.05

    pockets = extract_residual_pockets(
        wfs, f_union, pod_b_steep, pod_c, miss_c, post,
        slope_steep, rel_steep, rel_steep, area_row, lats, lons,
        miss_threshold=0.50, min_area_km2=10.0, top_k=5,
    )
    assert len(pockets) == 1
    assert pockets[0]["cause"] == "terrain_shadow"


def test_7th_arc_prior_peaks_along_corridor_centerline():
    from src.run_real_pipeline import build_7th_arc_prior

    nrows, ncols = 40, 40
    lats = -33.0 - np.arange(nrows) * 0.05
    lons = 88.0 + np.arange(ncols) * 0.05
    wfs = np.zeros((nrows, ncols), dtype=bool)
    # Diagonal corridor spine: col == row +/- 3
    for r in range(nrows):
        c0 = max(0, r - 3)
        c1 = min(ncols, r + 4)
        wfs[r, c0:c1] = True

    prior = build_7th_arc_prior(wfs, lats, lons)
    assert prior.shape == (nrows, ncols)
    # Centerline cells must have higher prior weight than corridor-edge cells
    center_vals = [prior[r, r] for r in range(5, 35)]
    edge_vals = [prior[r, min(ncols - 1, r + 3)] for r in range(5, 35)]
    assert float(np.mean(center_vals)) > float(np.mean(edge_vals))
    assert float(np.max(prior)) <= 1.0001
    assert float(np.min(prior)) >= 0.0

