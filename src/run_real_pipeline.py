"""Unblinding pipeline for MH370 Phase-2 5 m SAS/SSS Swath Footprint & POD Map.

ONLY run AFTER FREEZE.md + passing synthetic controls (>= 4,500) are committed to git.
Streams all 4 native 5 m AusSeabed COGs in geographic tiles so peak RSS stays < 400 MiB.
"""
from __future__ import annotations

import argparse
import csv
import gc
import json
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np
import rasterio
from scipy.stats import spearmanr

from .geodesy import GridSpec, cell_area_km2_per_row, compute_terrain_metrics
from .pod_models import (
    ATSB_STATED_KM2,
    ModelBParams,
    ModelCParams,
    extract_residual_pockets,
    model_a_reconciliation,
    model_b_koopman_pod,
    model_c_correlated_bayesian_pod,
)
from .streaming import (
    get_peak_rss_mib,
    rasterize_wfs_geojson,
    reproject_bathymetry_to_grid,
    stream_aggregate_layers,
)


def inspect_cog_headers(layer_paths: dict[str, Path]) -> dict[str, dict]:
    info = {}
    for k, p in layer_paths.items():
        with rasterio.open(p) as src:
            info[k] = {
                "path": str(p.name),
                "width": src.width,
                "height": src.height,
                "count": src.count,
                "dtypes": list(src.dtypes),
                "crs": str(src.crs),
                "nodata": src.nodata,
                "bounds": [src.bounds.left, src.bounds.bottom, src.bounds.right, src.bounds.top],
                "res": list(src.res),
            }
    return info


def build_7th_arc_prior(wfs_union: np.ndarray, lats: np.ndarray, lons: np.ndarray) -> np.ndarray:
    """Construct a smooth cross-track Gaussian prior centered on the Phase-2 corridor spine (7th arc).

    Fits a quadratic curve lon(lat) to the WFS corridor centerline, then applies
    Gaussian weight exp(-0.5 * (cross_track_km / 25 km)^2) inside the corridor.
    """
    rows, cols = np.nonzero(wfs_union)
    lat_pts = lats[rows]
    lon_pts = lons[cols]
    poly = np.polyfit(lat_pts, lon_pts, deg=2)
    lon_center_per_row = np.polyval(poly, lats)  # (nrows,)
    dlon_deg = lons[None, :] - lon_center_per_row[:, None]
    km_per_deg_lon = 111.320 * np.cos(np.deg2rad(lats))[:, None]
    cross_km = dlon_deg * km_per_deg_lon
    # ATSB Phase-2 corridor half-width is ~40 km; sigma=25 km concentrates prior along 7th arc
    w = np.exp(-0.5 * (cross_km / 25.0) ** 2).astype(np.float32)
    return w


def make_figure(
    out_png: Path,
    grid: GridSpec,
    wfs_union: np.ndarray,
    f_union: np.ndarray,
    slope_deg: np.ndarray,
    pod_b: np.ndarray,
    miss_c: np.ndarray,
    pockets: list[dict],
    summary: dict,
) -> None:
    extent = [grid.lon_min, grid.lon_max, grid.lat_min, grid.lat_max]
    fig, axes = plt.subplots(2, 2, figsize=(14, 10.5), dpi=150, constrained_layout=True)

    # 2x display downsampling keeps end-to-end peak RSS < 400 MiB without affecting any scientific metric
    ds = 2
    wfs_ds = wfs_union[::ds, ::ds]
    f_vis = np.where(wfs_ds | (f_union[::ds, ::ds] > 0), f_union[::ds, ::ds], np.nan)
    sl_vis = np.where(wfs_ds, slope_deg[::ds, ::ds], np.nan)
    podb_vis = np.where(wfs_ds, pod_b[::ds, ::ds], np.nan)
    missc_vis = np.where(wfs_ds, miss_c[::ds, ::ds], np.nan)

    # Panel A: Pixel-level 4-layer 5 m coverage fraction inside WFS envelope
    ax = axes[0, 0]
    im0 = ax.imshow(f_vis, extent=extent, origin="upper", cmap="viridis", vmin=0.0, vmax=1.0, aspect="auto")
    ax.contour(
        grid.lons_center[::ds], grid.lats_center[::ds], wfs_ds.astype(np.float32),
        levels=[0.5], colors=["white"], linewidths=0.7, alpha=0.85,
    )
    cb0 = fig.colorbar(im0, ax=ax, fraction=0.046, pad=0.03)
    cb0.set_label("5 m Pixel Coverage Fraction $f_{\\mathrm{union}}$")
    ax.set_title(
        f"A. Real 4-Layer 5 m Swath Coverage vs WFS Outline\n"
        f"(Pixel Union={summary['model_a']['pixel_union_total_km2']:,.0f} km²; "
        f"Holidays inside WFS={summary['model_a']['internal_holidays_km2']:,.0f} km²)",
        fontsize=10.5, fontweight="bold",
    )
    ax.set_xlabel("Longitude (°E)")
    ax.set_ylabel("Latitude (°S)")
    ax.set_facecolor("#0f172a")

    # Panel B: Bathymetric Slope from GMRT
    ax = axes[0, 1]
    im1 = ax.imshow(sl_vis, extent=extent, origin="upper", cmap="magma", vmin=0.0, vmax=20.0, aspect="auto")
    cb1 = fig.colorbar(im1, ax=ax, fraction=0.046, pad=0.03)
    cb1.set_label("Seafloor Slope $\\theta$ (degrees)")
    ax.set_title(
        f"B. GMRT Seafloor Slope Across Phase-2 Corridor\n"
        f"(Mean={summary['terrain']['mean_slope_deg']:.2f}°, "
        f"P95={summary['terrain']['p95_slope_deg']:.2f}°, Max={summary['terrain']['max_slope_deg']:.1f}°)",
        fontsize=10.5, fontweight="bold",
    )
    ax.set_xlabel("Longitude (°E)")
    ax.set_ylabel("Latitude (°S)")
    ax.set_facecolor("#0f172a")

    # Panel C: Model B Slope/Roughness-Degraded Koopman POD
    ax = axes[1, 0]
    im2 = ax.imshow(podb_vis, extent=extent, origin="upper", cmap="RdYlGn", vmin=0.0, vmax=1.0, aspect="auto")
    cb2 = fig.colorbar(im2, ax=ax, fraction=0.046, pad=0.03)
    cb2.set_label("Effective Detection Probability $\\mathrm{POD}_B$")
    ax.set_title(
        f"C. Model B: Terrain-Degraded Koopman POD\n"
        f"(Eff. Cleared={summary['model_b']['effective_cleared_km2']:,.0f} km² vs "
        f"Naive WFS={summary['model_b']['naive_wfs_cleared_km2']:,.0f} km², "
        f"{summary['model_b']['pod_shift_pct']:+.1f}%)",
        fontsize=10.5, fontweight="bold",
    )
    ax.set_xlabel("Longitude (°E)")
    ax.set_ylabel("Latitude (°S)")
    ax.set_facecolor("#0f172a")

    # Panel D: Model C Residual Miss Probability + Top-10 Un-cleared Pockets
    ax = axes[1, 1]
    im3 = ax.imshow(missc_vis, extent=extent, origin="upper", cmap="inferno", vmin=0.0, vmax=1.0, aspect="auto")
    cb3 = fig.colorbar(im3, ax=ax, fraction=0.046, pad=0.03)
    cb3.set_label("Residual Miss Probability $M_C = 1 - \\mathrm{POD}_C$")
    for p in pockets[:10]:
        rect = patches.Rectangle(
            (p["lon_min"], p["lat_min"]),
            max(0.08, p["lon_max"] - p["lon_min"]),
            max(0.08, p["lat_max"] - p["lat_min"]),
            linewidth=1.3,
            edgecolor="cyan",
            facecolor="none",
        )
        ax.add_patch(rect)
        ax.text(
            p["centroid_lon"], p["centroid_lat"], f"#{p['rank']}",
            color="cyan", fontsize=8.5, fontweight="bold",
            ha="center", va="center",
            bbox=dict(boxstyle="round,pad=0.15", facecolor="black", alpha=0.65, edgecolor="none"),
        )
    ax.set_title(
        f"D. Model C: Bayesian Residual Priority & Top-10 Un-cleared Pockets\n"
        f"(Eff. Cleared={summary['model_c']['effective_cleared_km2']:,.0f} km²; "
        f"Top-15 Pockets={summary['top15_total_uncleared_km2']:,.0f} eff. km²)",
        fontsize=10.5, fontweight="bold",
    )
    ax.set_xlabel("Longitude (°E)")
    ax.set_ylabel("Latitude (°S)")
    ax.set_facecolor("#0f172a")

    fig.suptitle(
        "MH370 Phase-2 Corridor: Pixel-Level 4-Layer 5 m SAS/SSS Coverage & Terrain-Degraded POD Audit",
        fontsize=13, fontweight="bold",
    )
    fig.savefig(out_png, dpi=180)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, default=Path("results"))
    parser.add_argument("--fig-path", type=Path, default=Path("fig1_sas_pod_map.png"))
    parser.add_argument("--sub-factor", type=int, default=100, help="Subpixels per 0.005 deg cell (100 = native ~5 m)")
    parser.add_argument("--tile-macro-cells", type=int, default=25, help="Macro cells per streaming tile")
    args = parser.parse_args()

    t0 = time.time()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    grid = GridSpec()
    area_row = cell_area_km2_per_row(grid.lats_center, grid.res_deg, grid.res_deg)
    area_2d = np.broadcast_to(area_row[:, None], (grid.nrows, grid.ncols))

    # Locate the 4 COG layers
    sonar_dir = args.data_dir / "sonar" / "cogs"
    layer_paths: dict[str, Path] = {}
    for p in sorted(sonar_dir.glob("*.tif")):
        nm = p.name.lower()
        if "deep_tow" in nm or "deeptow" in nm:
            layer_paths["deeptow_sss"] = p
        elif "gphoenix" in nm or "gophoenix" in nm:
            layer_paths["gophoenix_sas"] = p
        elif "dhj" in nm:
            layer_paths["dhj_sas"] = p
        elif "auv" in nm or "autonomous" in nm:
            layer_paths["auv_sss"] = p
    if len(layer_paths) != 4:
        raise RuntimeError(f"Expected 4 COG layers in {sonar_dir}, found: {layer_paths}")

    cog_headers = inspect_cog_headers(layer_paths)
    print("COG headers:", json.dumps(cog_headers, indent=2), flush=True)

    # 1. Rasterize WFS polygons (primary all_touched=False + sensitivity all_touched=True)
    wfs_dir = args.data_dir / "wfs"
    wfs_files = sorted(wfs_dir.glob("*.geojson"))
    wfs_union, wfs_per_file = rasterize_wfs_geojson(wfs_files, grid, all_touched=False)
    wfs_union_touched, _ = rasterize_wfs_geojson(wfs_files, grid, all_touched=True)
    wfs_individual_km2 = {k: float(np.sum(area_2d[m])) for k, m in wfs_per_file.items()}
    wfs_touched_km2 = float(np.sum(area_2d[wfs_union_touched]))
    del wfs_per_file, wfs_union_touched
    gc.collect()

    # 2. Stream-aggregate all 4 native 5 m COGs (peak RSS strictly < 400 MiB)
    t_stream = time.time()
    agg = stream_aggregate_layers(
        layer_paths=layer_paths,
        grid=grid,
        sub_factor=args.sub_factor,
        tile_macro_cells=args.tile_macro_cells,
        auv_layer_key="auv_sss",
        zero_is_nodata=True,
    )
    stream_sec = time.time() - t_stream
    rss_after_stream = get_peak_rss_mib()
    print(f"Streaming 4 layers done in {stream_sec:.1f}s | Peak RSS: {rss_after_stream:.1f} MiB", flush=True)

    f_union = agg["f_union"]
    k_eff = agg["k_eff"]
    f_auv_only = agg["f_auv_only"]
    per_layer = agg["per_layer"]

    # 3. Model A reconciliation
    res_a = model_a_reconciliation(wfs_union, f_union, per_layer, f_auv_only, area_row)
    res_a["wfs_individual_km2"] = wfs_individual_km2
    res_a["wfs_union_all_touched_km2"] = wfs_touched_km2
    res_a["wfs_rasterization_sensitivity_pct"] = (
        100.0 * (wfs_touched_km2 - res_a["wfs_union_km2"]) / max(res_a["wfs_union_km2"], 1e-9)
    )

    # 4. Bathymetry & Terrain Metrics
    bathy_tif = args.data_dir / "bathy" / "gmrt_mh370_corridor.tif"
    depth_m = reproject_bathymetry_to_grid(bathy_tif, grid)
    slope_deg, relief_std_m, tri_m = compute_terrain_metrics(depth_m, grid.lats_center, grid.res_deg, grid.res_deg)

    wfs_slopes = slope_deg[wfs_union]
    wfs_relief = relief_std_m[wfs_union]
    wfs_tri = tri_m[wfs_union]
    wfs_depths = depth_m[wfs_union]
    terrain_stats = {
        "mean_depth_m": float(np.nanmean(wfs_depths)),
        "min_depth_m": float(np.nanmin(wfs_depths)),
        "max_depth_m": float(np.nanmax(wfs_depths)),
        "mean_slope_deg": float(np.mean(wfs_slopes)),
        "median_slope_deg": float(np.median(wfs_slopes)),
        "p95_slope_deg": float(np.percentile(wfs_slopes, 95)),
        "max_slope_deg": float(np.max(wfs_slopes)),
        "pct_corridor_slope_gt_10deg": float(100.0 * np.mean(wfs_slopes > 10.0)),
        "pct_corridor_slope_gt_15deg": float(100.0 * np.mean(wfs_slopes > 15.0)),
        "mean_relief_std_m": float(np.mean(wfs_relief)),
        "p95_relief_std_m": float(np.percentile(wfs_relief, 95)),
        "mean_tri_m": float(np.mean(wfs_tri)),
        "p95_tri_m": float(np.percentile(wfs_tri, 95)),
    }
    del depth_m, wfs_slopes, wfs_relief, wfs_tri, wfs_depths
    gc.collect()

    # 5. Model B: Slope/Roughness-Degraded Koopman POD
    b_params = ModelBParams()
    pod_b, eta_b = model_b_koopman_pod(f_union, k_eff, slope_deg, relief_std_m, b_params)
    naive_wfs_cleared_km2 = float(res_a["wfs_union_km2"] * b_params.pod0)
    naive_atsb_cleared_km2 = float(ATSB_STATED_KM2 * b_params.pod0)
    eff_cleared_b_wfs = float(np.sum(area_2d[wfs_union] * pod_b[wfs_union]))
    eff_cleared_b_total = float(np.sum(area_2d * pod_b))
    mean_pod_b_wfs = eff_cleared_b_wfs / max(res_a["wfs_union_km2"], 1e-9)
    # Decompose POD loss into (1) coverage-holiday loss vs (2) terrain-degradation loss
    pod_b_flat_only, _ = model_b_koopman_pod(
        f_union, k_eff, np.zeros_like(slope_deg), np.zeros_like(relief_std_m), b_params
    )
    eff_cleared_flat_pixel_wfs = float(np.sum(area_2d[wfs_union] * pod_b_flat_only[wfs_union]))
    del pod_b_flat_only, eta_b
    gc.collect()

    res_b = {
        "pod0": b_params.pod0,
        "theta_c_deg": b_params.theta_c_deg,
        "sigma_c_m": b_params.sigma_c_m,
        "naive_wfs_cleared_km2": naive_wfs_cleared_km2,
        "naive_atsb_cleared_km2": naive_atsb_cleared_km2,
        "flat_pixel_only_cleared_km2": eff_cleared_flat_pixel_wfs,
        "effective_cleared_km2": eff_cleared_b_wfs,
        "effective_cleared_total_including_outside_wfs_km2": eff_cleared_b_total,
        "mean_pod_inside_wfs": mean_pod_b_wfs,
        "pod_shift_vs_naive_wfs_km2": eff_cleared_b_wfs - naive_wfs_cleared_km2,
        "pod_shift_pct": 100.0 * (eff_cleared_b_wfs - naive_wfs_cleared_km2) / max(naive_wfs_cleared_km2, 1e-9),
        "pod_shift_vs_naive_atsb_km2": eff_cleared_b_wfs - naive_atsb_cleared_km2,
        "pod_shift_vs_naive_atsb_pct": 100.0 * (eff_cleared_b_wfs - naive_atsb_cleared_km2) / naive_atsb_cleared_km2,
        "loss_from_holidays_only_km2": naive_wfs_cleared_km2 - eff_cleared_flat_pixel_wfs,
        "loss_from_terrain_only_km2": eff_cleared_flat_pixel_wfs - eff_cleared_b_wfs,
    }

    # 6. Model C: Spatially Correlated Miss-Probability & Bayesian Residual Priority
    c_params = ModelCParams()
    pod_c, miss_c, post_uniform = model_c_correlated_bayesian_pod(
        f_union, k_eff, slope_deg, tri_m, wfs_union, area_row, c_params, prior_weights=None
    )
    eff_cleared_c_wfs = float(np.sum(area_2d[wfs_union] * pod_c[wfs_union]))
    mean_pod_c_wfs = eff_cleared_c_wfs / max(res_a["wfs_union_km2"], 1e-9)

    # Cross-model agreement (Spearman rho between Model B and Model C miss probabilities inside WFS)
    # Sample 100k cells deterministically for exact fast Spearman
    wfs_idx = np.flatnonzero(wfs_union)
    step = max(1, len(wfs_idx) // 100000)
    sub_idx = wfs_idx[::step]
    rho_bc, p_bc = spearmanr(1.0 - pod_b.ravel()[sub_idx], miss_c.ravel()[sub_idx])

    res_c = {
        "pod0": c_params.pod0,
        "theta_50_deg": c_params.theta_50_deg,
        "s_theta_deg": c_params.s_theta_deg,
        "tri_50_m": c_params.tri_50_m,
        "sigma_corr_cells": c_params.sigma_corr_cells,
        "alpha_corr": c_params.alpha_corr,
        "effective_cleared_km2": eff_cleared_c_wfs,
        "mean_pod_inside_wfs": mean_pod_c_wfs,
        "pod_shift_vs_naive_wfs_km2": eff_cleared_c_wfs - naive_wfs_cleared_km2,
        "pod_shift_pct": 100.0 * (eff_cleared_c_wfs - naive_wfs_cleared_km2) / max(naive_wfs_cleared_km2, 1e-9),
        "pod_shift_vs_naive_atsb_km2": eff_cleared_c_wfs - naive_atsb_cleared_km2,
        "pod_shift_vs_naive_atsb_pct": 100.0 * (eff_cleared_c_wfs - naive_atsb_cleared_km2) / naive_atsb_cleared_km2,
        "spearman_rho_model_b_vs_c": float(rho_bc),
    }

    # 7. Extract Top-15 Un-cleared Residual Priority Pockets (Uniform Prior)
    pockets = extract_residual_pockets(
        wfs_union, f_union, pod_b, pod_c, miss_c, post_uniform,
        slope_deg, relief_std_m, tri_m, area_row, grid.lats_center, grid.lons_center,
        miss_threshold=0.50, min_area_km2=25.0, top_k=15,
    )

    # 8. Sensitivity Sweeps for GRIEF.md
    # 8a. POD_0 sweep
    pod0_sweep = {}
    for p0 in (0.80, 0.85, 0.90, 0.95):
        pb_s, _ = model_b_koopman_pod(f_union, k_eff, slope_deg, relief_std_m, ModelBParams(pod0=p0))
        eff_s = float(np.sum(area_2d[wfs_union] * pb_s[wfs_union]))
        naive_s = float(res_a["wfs_union_km2"] * p0)
        pod0_sweep[f"{p0:.2f}"] = {
            "effective_cleared_km2": eff_s,
            "naive_wfs_cleared_km2": naive_s,
            "shift_pct": 100.0 * (eff_s - naive_s) / max(naive_s, 1e-9),
        }
        del pb_s

    # 8b. Slope scale theta_c sweep (Model B)
    theta_sweep = {}
    for tc in (10.0, 15.0, 20.0):
        pb_s, _ = model_b_koopman_pod(f_union, k_eff, slope_deg, relief_std_m, ModelBParams(theta_c_deg=tc))
        eff_s = float(np.sum(area_2d[wfs_union] * pb_s[wfs_union]))
        theta_sweep[f"{tc:.0f}deg"] = {
            "effective_cleared_km2": eff_s,
            "shift_pct": 100.0 * (eff_s - naive_wfs_cleared_km2) / max(naive_wfs_cleared_km2, 1e-9),
        }
        del pb_s

    # 8c. 7th-Arc Cross-Track Gaussian Prior sensitivity on pocket ranking
    prior_7th = build_7th_arc_prior(wfs_union, grid.lats_center, grid.lons_center)
    _, _, post_7th = model_c_correlated_bayesian_pod(
        f_union, k_eff, slope_deg, tri_m, wfs_union, area_row, c_params, prior_weights=prior_7th
    )
    pockets_7th = extract_residual_pockets(
        wfs_union, f_union, pod_b, pod_c, miss_c, post_7th,
        slope_deg, relief_std_m, tri_m, area_row, grid.lats_center, grid.lons_center,
        miss_threshold=0.50, min_area_km2=25.0, top_k=15,
    )
    # Re-sort pockets_7th by posterior_prob_pct to see how 7th-Arc prior re-ranks them
    pockets_7th_by_post = sorted(pockets_7th, key=lambda x: x["posterior_prob_pct"], reverse=True)
    top5_ids_uniform = [p["component_id"] for p in pockets[:5]]
    top5_ids_7th = [p["component_id"] for p in pockets_7th_by_post[:5]]
    top5_overlap = len(set(top5_ids_uniform) & set(top5_ids_7th))
    del prior_7th, post_7th
    gc.collect()

    peak_rss_total = get_peak_rss_mib()
    elapsed_total = time.time() - t0

    summary = {
        "runtime_seconds": round(elapsed_total, 2),
        "stream_seconds": round(stream_sec, 2),
        "stream_peak_rss_mib": round(rss_after_stream, 2),
        "stream_rss_under_400_mib": rss_after_stream < 400.0,
        "peak_rss_mib": round(peak_rss_total, 2),
        "rss_under_400_mib": peak_rss_total < 400.0,
        "sub_factor": args.sub_factor,
        "cog_headers": cog_headers,
        "terrain": terrain_stats,
        "model_a": res_a,
        "model_b": res_b,
        "model_c": res_c,
        "top15_total_area_km2": float(sum(p["total_area_km2"] for p in pockets)),
        "top15_total_missing_pixel_km2": float(sum(p["missing_pixel_km2"] for p in pockets)),
        "top15_total_uncleared_km2": float(sum(p["uncleared_eff_km2"] for p in pockets)),
        "top15_total_posterior_pct": float(sum(p["posterior_prob_pct"] for p in pockets)),
        "top15_pockets": pockets,
        "sensitivity": {
            "pod0_sweep_model_b": pod0_sweep,
            "theta_c_sweep_model_b": theta_sweep,
            "prior_7th_arc_top5_overlap_with_uniform": top5_overlap,
            "top5_ranks_7th_arc_prior": [
                {
                    "rank_7th": i + 1,
                    "rank_uniform": p["rank"],
                    "centroid_lat": p["centroid_lat"],
                    "centroid_lon": p["centroid_lon"],
                    "cause": p["cause"],
                    "posterior_prob_pct_7th": p["posterior_prob_pct"],
                }
                for i, p in enumerate(pockets_7th_by_post[:5])
            ],
        },
    }

    (args.out_dir / "real_results.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    # Write top-15 pockets CSV
    if pockets:
        keys = [
            "rank", "cause", "lat_min", "lat_max", "lon_min", "lon_max",
            "centroid_lat", "centroid_lon", "total_area_km2", "missing_pixel_km2",
            "missing_pixel_pct", "uncleared_eff_km2", "posterior_prob_pct",
            "mean_f_union", "mean_pod_b", "mean_pod_c", "mean_slope_deg",
            "max_slope_deg", "mean_relief_std_m", "mean_tri_m",
        ]
        with open(args.out_dir / "top15_pockets.csv", "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            for p in pockets:
                w.writerow({k: p[k] for k in keys})

    # Generate publication-grade figure
    make_figure(args.fig_path, grid, wfs_union, f_union, slope_deg, pod_b, miss_c, pockets, summary)
    print(f"DONE in {elapsed_total:.1f}s | Peak RSS: {peak_rss_total:.1f} MiB", flush=True)


if __name__ == "__main__":
    main()
