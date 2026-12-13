"""Permanent pytest memory-bound (<400 MiB RSS) & exact multi-layer streaming union test."""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import rasterio
from rasterio.transform import from_bounds


def test_streaming_exact_union_and_peak_rss_under_400_mib(tmp_path: Path):
    """Spawn a clean subprocess streaming synthetic 2-layer rasters and assert RSS < 400 MiB."""
    # Create two synthetic high-res uint8 COGs covering 1.0 x 1.0 deg at 0.0005 deg (2000 x 2000 px each)
    lon_min, lon_max = 90.0, 91.0
    lat_min, lat_max = -36.0, -35.0
    w, h = 2000, 2000
    transform = from_bounds(lon_min, lat_min, lon_max, lat_max, w, h)

    # Layer 1 (Deep Tow): covers left 60% (cols 0..1200)
    l1 = np.zeros((h, w), dtype=np.uint8)
    l1[:, :1200] = 180
    # Layer 2 (AUV): overlaps cols 800..1200 and infills cols 1200..1600 -> exact union = 80%, AUV-only = 20%
    l2 = np.zeros((h, w), dtype=np.uint8)
    l2[:, 800:1600] = 200

    p1 = tmp_path / "layer_dt.tif"
    p2 = tmp_path / "layer_auv.tif"
    profile = {
        "driver": "GTiff",
        "height": h,
        "width": w,
        "count": 1,
        "dtype": "uint8",
        "crs": "EPSG:4326",
        "transform": transform,
        "nodata": 0,
        "tiled": True,
        "blockxsize": 256,
        "blockysize": 256,
        "compress": "deflate",
    }
    with rasterio.open(p1, "w", **profile) as dst:
        dst.write(l1, 1)
    with rasterio.open(p2, "w", **profile) as dst:
        dst.write(l2, 1)

    repo_root = Path(__file__).resolve().parents[1]
    script = f"""
import json
from src.geodesy import GridSpec
from src.streaming import stream_aggregate_layers, get_peak_rss_mib

grid = GridSpec(lon_min=90.0, lon_max=91.0, lat_min=-36.0, lat_max=-35.0, res_deg=0.005)
res = stream_aggregate_layers(
    {{"dt": {str(p1)!r}, "auv": {str(p2)!r}}},
    grid=grid,
    sub_factor=20,
    tile_macro_cells=50,
    auv_layer_key="auv",
)
out = {{
    "mean_f_union": float(res["f_union"].mean()),
    "mean_f_dt": float(res["per_layer"]["dt"].mean()),
    "mean_f_auv": float(res["per_layer"]["auv"].mean()),
    "mean_f_auv_only": float(res["f_auv_only"].mean()),
    "mean_k_eff_covered": float(res["k_eff"][res["f_union"] > 0].mean()),
    "peak_rss_mib": float(get_peak_rss_mib()),
}}
print(json.dumps(out))
"""
    proc = subprocess.run(
        [sys.executable, "-c", script],
        cwd=str(repo_root),
        capture_output=True,
        text=True,
        check=True,
    )
    metrics = json.loads(proc.stdout.strip().splitlines()[-1])

    # Exact pixel-level union verification (Assumption A3)
    assert np.isclose(metrics["mean_f_dt"], 0.60, atol=0.005)
    assert np.isclose(metrics["mean_f_auv"], 0.40, atol=0.005)
    assert np.isclose(metrics["mean_f_union"], 0.80, atol=0.005)
    assert np.isclose(metrics["mean_f_auv_only"], 0.20, atol=0.005)
    # On covered 80%: 40% has k=1, 20% has k=2, 20% has k=1 -> mean k_eff = (40*1 + 20*2 + 20*1)/80 = 1.25
    assert np.isclose(metrics["mean_k_eff_covered"], 1.25, atol=0.01)

    # Hard memory bound assertion (Assumption A4): peak RSS strictly < 400 MiB
    assert metrics["peak_rss_mib"] < 400.0, f"Peak RSS exceeded 400 MiB: {metrics['peak_rss_mib']:.1f} MiB"


def test_uint16_nodata_256_and_zero_handling(tmp_path: Path):
    """Regression test for AusSeabed DHJ uint16 COG with nodata=256 and zero padding."""
    from src.geodesy import GridSpec
    from src.streaming import stream_aggregate_layers

    w, h = 400, 400
    transform = from_bounds(90.0, -36.0, 90.2, -35.8, w, h)
    arr = np.full((h, w), 256, dtype=np.uint16)  # nodata=256 background
    arr[:, :200] = 120  # valid 50%
    arr[:, 200:300] = 0  # zero padding 25% (must not count as valid when zero_is_nodata=True)

    p = tmp_path / "dhj_u16.tif"
    with rasterio.open(
        p, "w", driver="GTiff", height=h, width=w, count=1, dtype="uint16",
        crs="EPSG:4326", transform=transform, nodata=256,
    ) as dst:
        dst.write(arr, 1)

    grid = GridSpec(lon_min=90.0, lon_max=90.2, lat_min=-36.0, lat_max=-35.8, res_deg=0.005)
    res_z = stream_aggregate_layers({"dhj": p}, grid, sub_factor=10, tile_macro_cells=40, zero_is_nodata=True)
    res_nz = stream_aggregate_layers({"dhj": p}, grid, sub_factor=10, tile_macro_cells=40, zero_is_nodata=False)

    assert np.isclose(float(res_z["f_union"].mean()), 0.50, atol=0.01)
    assert np.isclose(float(res_nz["f_union"].mean()), 0.75, atol=0.01)


def test_isolated_small_patch_never_skipped_by_overview_prefilter(tmp_path: Path):
    """Regression test (R2): a tiny isolated valid patch must never be falsely skipped by overview pre-filter."""
    from rasterio.enums import Resampling
    from src.geodesy import GridSpec
    from src.streaming import stream_aggregate_layers

    # 1600x1600 raster with built-in max overviews and a tiny 4x4 valid patch inside an otherwise empty tile
    w, h = 1600, 1600
    transform = from_bounds(90.0, -36.0, 90.8, -35.2, w, h)
    arr = np.zeros((h, w), dtype=np.uint8)
    # Plant a tiny isolated 4x4 pixel patch far from edges (would be missed by coarse nearest-neighbor sampling)
    arr[1137:1141, 1213:1217] = 210

    p = tmp_path / "isolated_patch_cog.tif"
    with rasterio.open(
        p, "w", driver="GTiff", height=h, width=w, count=1, dtype="uint8",
        crs="EPSG:4326", transform=transform, nodata=0, tiled=True, blockxsize=256, blockysize=256,
    ) as dst:
        dst.write(arr, 1)
        dst.build_overviews([2, 4, 8, 16, 32], Resampling.nearest)

    grid = GridSpec(lon_min=90.0, lon_max=90.8, lat_min=-36.0, lat_max=-35.2, res_deg=0.005)
    res = stream_aggregate_layers({"auv": p}, grid, sub_factor=10, tile_macro_cells=25, auv_layer_key="auv")

    # Total valid pixels = 16 out of 1600*1600 = 2,560,000 -> mean f_union = 16 / 2,560,000 = 6.25e-6
    total_detected_subpixels = float(res["f_union"].sum()) * (10 * 10)
    assert np.isclose(total_detected_subpixels, 16.0, atol=1e-4), (
        f"Expected 16 valid subpixels, got {total_detected_subpixels}"
    )


