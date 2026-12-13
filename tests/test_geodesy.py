"""Permanent unit tests for WGS84 geodesy, Assumption A1, and terrain derivatives."""
from __future__ import annotations

import numpy as np
from src.geodesy import (
    GridSpec,
    cell_area_km2_per_row,
    compute_terrain_metrics,
    spherical_cell_area_km2_per_row,
    wgs84_radii_m,
)


def test_assumption_a1_ellipsoidal_vs_spherical_and_planar_counterexample():
    grid = GridSpec()
    a_ellip = cell_area_km2_per_row(grid.lats_center, grid.res_deg, grid.res_deg)
    a_sph = spherical_cell_area_km2_per_row(grid.lats_center, grid.res_deg, grid.res_deg)

    # Proof: WGS84 ellipsoidal and authalic spherical areas agree to < 0.35% across MH370 corridor
    rel_diff = np.abs(a_ellip - a_sph) / a_ellip
    assert float(np.max(rel_diff)) < 0.0035

    # Counterexample: Naive planar approximation ignoring cos(lat) overstates area by > 20% at 36S
    idx_36 = int(np.argmin(np.abs(grid.lats_center - (-36.0))))
    M, N = wgs84_radii_m(np.array([-36.0]))
    naive_planar_km2 = float(M[0] * N[0] * np.deg2rad(grid.res_deg) ** 2 * 1e-6)
    overstatement = naive_planar_km2 / float(a_ellip[idx_36]) - 1.0
    assert overstatement > 0.23  # ~23.6% error if cos(lat) is omitted


def test_analytical_slope_on_inclined_plane():
    # Construct a 40x40 grid with exact 20-degree eastward slope
    nrows, ncols = 40, 40
    res_deg = 0.005
    lats = -36.0 - np.arange(nrows) * res_deg
    _, N = wgs84_radii_m(lats)
    dx_m = N * np.cos(np.deg2rad(lats)) * np.deg2rad(res_deg)

    target_slope_deg = 20.0
    tan_theta = np.tan(np.deg2rad(target_slope_deg))
    col_idx = np.arange(ncols, dtype=np.float64)[None, :]
    depth = -4000.0 + tan_theta * dx_m[:, None] * col_idx

    slope_deg, relief_m, tri_m = compute_terrain_metrics(depth, lats, res_deg, res_deg)
    # Interior pixels should recover 20.0 degrees to < 0.05 deg
    interior = slope_deg[3:-3, 3:-3]
    assert np.allclose(interior, target_slope_deg, atol=0.05)
    assert float(np.mean(relief_m[3:-3, 3:-3])) > 100.0
    assert float(np.mean(tri_m[3:-3, 3:-3])) > 100.0
