"""Three independent Coverage & POD models + Bayesian residual pocket extraction."""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from scipy.ndimage import gaussian_filter, label

ATSB_STATED_KM2 = 120000.0


@dataclass(frozen=True)
class ModelBParams:
    pod0: float = 0.90
    theta_c_deg: float = 15.0
    sigma_c_m: float = 150.0


@dataclass(frozen=True)
class ModelCParams:
    pod0: float = 0.90
    theta_50_deg: float = 12.0
    s_theta_deg: float = 3.5
    tri_50_m: float = 80.0
    sigma_corr_cells: float = 3.0
    alpha_corr: float = 0.25


def model_a_reconciliation(
    wfs_union_mask: np.ndarray,
    f_union: np.ndarray,
    per_layer_f: dict[str, np.ndarray],
    f_auv_only: np.ndarray,
    area_km2_row: np.ndarray,
) -> dict[str, float]:
    """Model A: Exact pixel-level coverage vs zero-hole WFS polygon area reconciliation."""
    area_2d = np.broadcast_to(area_km2_row[:, None], f_union.shape)
    wfs = wfs_union_mask.astype(bool)

    a_wfs_union = float(np.sum(area_2d[wfs]))
    a_pixel_union_total = float(np.sum(area_2d * f_union))
    a_pixel_union_inside_wfs = float(np.sum(area_2d[wfs] * f_union[wfs]))
    a_pixel_union_outside_wfs = a_pixel_union_total - a_pixel_union_inside_wfs
    a_internal_holidays = a_wfs_union - a_pixel_union_inside_wfs

    # Breakdown of internal holidays inside WFS envelope
    zero_gap = wfs & (f_union == 0.0)
    partial_gap = wfs & (f_union > 0.0) & (f_union < 0.95)
    clean_cov = wfs & (f_union >= 0.95)

    a_zero_gap_cells = float(np.sum(area_2d[zero_gap]))
    a_partial_gap_missing = float(np.sum(area_2d[partial_gap] * (1.0 - f_union[partial_gap])))
    a_partial_gap_cell_footprint = float(np.sum(area_2d[partial_gap]))
    a_clean_cov_cells = float(np.sum(area_2d[clean_cov]))
    a_auv_only_km2 = float(np.sum(area_2d * f_auv_only))

    out: dict[str, float] = {
        "atsb_stated_km2": ATSB_STATED_KM2,
        "wfs_union_km2": a_wfs_union,
        "pixel_union_total_km2": a_pixel_union_total,
        "pixel_union_inside_wfs_km2": a_pixel_union_inside_wfs,
        "pixel_union_outside_wfs_km2": a_pixel_union_outside_wfs,
        "internal_holidays_km2": a_internal_holidays,
        "internal_holiday_pct_of_wfs": (100.0 * a_internal_holidays / a_wfs_union) if a_wfs_union > 0 else 0.0,
        "delta_wfs_vs_atsb_km2": a_wfs_union - ATSB_STATED_KM2,
        "delta_pixel_total_vs_atsb_km2": a_pixel_union_total - ATSB_STATED_KM2,
        "delta_pixel_inside_wfs_vs_atsb_km2": a_pixel_union_inside_wfs - ATSB_STATED_KM2,
        "zero_gap_cells_km2": a_zero_gap_cells,
        "partial_gap_missing_km2": a_partial_gap_missing,
        "partial_gap_cell_footprint_km2": a_partial_gap_cell_footprint,
        "clean_cov_cells_km2": a_clean_cov_cells,
        "auv_only_infill_km2": a_auv_only_km2,
    }
    for name, f_lyr in per_layer_f.items():
        out[f"layer_{name}_pixel_km2"] = float(np.sum(area_2d * f_lyr))
    return out


def model_b_koopman_pod(
    f_union: np.ndarray,
    k_eff: np.ndarray,
    slope_deg: np.ndarray,
    relief_std_m: np.ndarray,
    params: ModelBParams = ModelBParams(),
) -> tuple[np.ndarray, np.ndarray]:
    """Model B: Slope/roughness-degraded Koopman sweep-width POD map.

    Returns:
        pod_b (float32), eta_b (float32).
    """
    eta_b = np.exp(-((slope_deg.astype(np.float64) / params.theta_c_deg) ** 2)) * np.exp(
        -(relief_std_m.astype(np.float64) / params.sigma_c_m)
    )
    k = np.maximum(1.0, k_eff.astype(np.float64))
    single = np.clip(params.pod0 * eta_b, 0.0, 1.0)
    cum_pod = 1.0 - np.power(1.0 - single, k)
    pod_b = np.clip(f_union.astype(np.float64) * cum_pod, 0.0, 1.0)
    return pod_b.astype(np.float32), eta_b.astype(np.float32)


def model_c_correlated_bayesian_pod(
    f_union: np.ndarray,
    k_eff: np.ndarray,
    slope_deg: np.ndarray,
    tri_m: np.ndarray,
    wfs_union_mask: np.ndarray,
    area_km2_row: np.ndarray,
    params: ModelCParams = ModelCParams(),
    prior_weights: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Model C: Logistic-shadow + TRI + spatially correlated miss-probability & Bayesian posterior.

    Returns:
        pod_c (float32), miss_c (float32), posterior_prob (float32, sums to 1 inside WFS).
    """
    s = slope_deg.astype(np.float64)
    t = tri_m.astype(np.float64)
    eta_slope = 1.0 / (1.0 + np.exp(np.clip((s - params.theta_50_deg) / params.s_theta_deg, -40.0, 40.0)))
    eta_tri = 1.0 / (1.0 + (t / params.tri_50_m) ** 2)
    eta_c = eta_slope * eta_tri

    k = np.maximum(1.0, k_eff.astype(np.float64))
    single = np.clip(params.pod0 * eta_c, 0.0, 1.0)
    pod_raw = np.clip(f_union.astype(np.float64) * (1.0 - np.power(1.0 - single, k)), 0.0, 1.0)
    miss_raw = 1.0 - pod_raw

    # Spatial correlation only within WFS mask using normalized convolution so outside-WFS doesn't bleed in
    wfs_f = wfs_union_mask.astype(np.float64)
    if params.sigma_corr_cells > 0 and params.alpha_corr > 0:
        num = gaussian_filter(miss_raw * wfs_f, sigma=params.sigma_corr_cells, mode="constant", cval=0.0)
        den = gaussian_filter(wfs_f, sigma=params.sigma_corr_cells, mode="constant", cval=0.0)
        miss_smooth = np.where(den > 1e-9, num / np.maximum(den, 1e-9), miss_raw)
        miss_c = np.clip((1.0 - params.alpha_corr) * miss_raw + params.alpha_corr * miss_smooth, 0.0, 1.0)
    else:
        miss_c = miss_raw

    pod_c = (1.0 - miss_c).astype(np.float32)

    area_2d = np.broadcast_to(area_km2_row[:, None], f_union.shape)
    if prior_weights is None:
        prior = area_2d * wfs_f
    else:
        prior = area_2d * wfs_f * prior_weights.astype(np.float64)

    unnorm_post = prior * miss_c
    total_post = float(np.sum(unnorm_post))
    if total_post > 0.0:
        posterior = (unnorm_post / total_post).astype(np.float32)
    else:
        posterior = np.zeros_like(pod_c, dtype=np.float32)

    return pod_c, miss_c.astype(np.float32), posterior


def extract_residual_pockets(
    wfs_union_mask: np.ndarray,
    f_union: np.ndarray,
    pod_b: np.ndarray,
    pod_c: np.ndarray,
    miss_c: np.ndarray,
    posterior_prob: np.ndarray,
    slope_deg: np.ndarray,
    relief_std_m: np.ndarray,
    tri_m: np.ndarray,
    area_km2_row: np.ndarray,
    lats_center: np.ndarray,
    lons_center: np.ndarray,
    miss_threshold: float = 0.50,
    min_area_km2: float = 25.0,
    top_k: int = 15,
) -> list[dict[str, float]]:
    """Extract and rank contiguous un-cleared residual priority pockets inside WFS corridor."""
    area_2d = np.broadcast_to(area_km2_row[:, None], f_union.shape)
    mask = wfs_union_mask.astype(bool) & (miss_c >= miss_threshold)
    structure = np.ones((3, 3), dtype=np.int32)  # 8-connectivity
    labeled, n_comp = label(mask, structure=structure)
    if n_comp == 0:
        return []

    pockets: list[dict[str, float]] = []
    # Fast vectorized bounding-box / index extraction via bincount & find_objects
    from scipy.ndimage import find_objects

    slices = find_objects(labeled)
    for comp_id, sl in enumerate(slices, start=1):
        if sl is None:
            continue
        sub_lbl = labeled[sl] == comp_id
        sub_area = area_2d[sl][sub_lbl]
        tot_area = float(np.sum(sub_area))
        if tot_area < min_area_km2:
            continue

        r0, r1 = sl[0].start, sl[0].stop
        c0, c1 = sl[1].start, sl[1].stop
        rows_idx, cols_idx = np.nonzero(sub_lbl)
        abs_rows = rows_idx + r0
        abs_cols = cols_idx + c0

        sub_f = f_union[sl][sub_lbl]
        sub_podb = pod_b[sl][sub_lbl]
        sub_podc = pod_c[sl][sub_lbl]
        sub_missc = miss_c[sl][sub_lbl]
        sub_post = posterior_prob[sl][sub_lbl]
        sub_slope = slope_deg[sl][sub_lbl]
        sub_relief = relief_std_m[sl][sub_lbl]
        sub_tri = tri_m[sl][sub_lbl]

        missing_pixel_km2 = float(np.sum(sub_area * (1.0 - sub_f)))
        uncleared_eff_km2 = float(np.sum(sub_area * sub_missc))
        post_mass = float(np.sum(sub_post))

        # Area-weighted centroid
        w_sum = tot_area
        cent_lat = float(np.sum(lats_center[abs_rows] * sub_area) / w_sum)
        cent_lon = float(np.sum(lons_center[abs_cols] * sub_area) / w_sum)

        # Classify dominant cause: holiday-dominated vs terrain-dominated vs mixed
        holiday_frac = missing_pixel_km2 / tot_area
        if holiday_frac >= 0.60:
            cause = "swath_holiday"
        elif holiday_frac <= 0.20:
            cause = "terrain_shadow"
        else:
            cause = "mixed_holiday_terrain"

        pockets.append(
            {
                "component_id": int(comp_id),
                "cause": cause,
                "lat_min": float(lats_center[r1 - 1]),
                "lat_max": float(lats_center[r0]),
                "lon_min": float(lons_center[c0]),
                "lon_max": float(lons_center[c1 - 1]),
                "centroid_lat": cent_lat,
                "centroid_lon": cent_lon,
                "total_area_km2": tot_area,
                "missing_pixel_km2": missing_pixel_km2,
                "missing_pixel_pct": 100.0 * holiday_frac,
                "uncleared_eff_km2": uncleared_eff_km2,
                "posterior_prob_pct": 100.0 * post_mass,
                "mean_f_union": float(np.sum(sub_f * sub_area) / w_sum),
                "mean_pod_b": float(np.sum(sub_podb * sub_area) / w_sum),
                "mean_pod_c": float(np.sum(sub_podc * sub_area) / w_sum),
                "mean_slope_deg": float(np.sum(sub_slope * sub_area) / w_sum),
                "max_slope_deg": float(np.max(sub_slope)),
                "mean_relief_std_m": float(np.sum(sub_relief * sub_area) / w_sum),
                "mean_tri_m": float(np.sum(sub_tri * sub_area) / w_sum),
            }
        )

    pockets.sort(key=lambda x: x["uncleared_eff_km2"], reverse=True)
    for rank, p in enumerate(pockets, start=1):
        p["rank"] = rank
    return pockets[:top_k]
