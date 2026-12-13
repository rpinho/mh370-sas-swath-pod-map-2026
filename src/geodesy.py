"""Exact WGS84 ellipsoidal geodesy and bathymetric terrain derivatives."""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from scipy.ndimage import uniform_filter

WGS84_A = 6378137.0
WGS84_F = 1.0 / 298.257223563
WGS84_E2 = 2.0 * WGS84_F - WGS84_F * WGS84_F
AUTHALIC_R = 6371007.181


@dataclass(frozen=True)
class GridSpec:
    lon_min: float = 85.0
    lon_max: float = 96.4
    lat_min: float = -40.2
    lat_max: float = -32.6
    res_deg: float = 0.005

    @property
    def ncols(self) -> int:
        return int(round((self.lon_max - self.lon_min) / self.res_deg))

    @property
    def nrows(self) -> int:
        return int(round((self.lat_max - self.lat_min) / self.res_deg))

    @property
    def lons_center(self) -> np.ndarray:
        return self.lon_min + (np.arange(self.ncols, dtype=np.float64) + 0.5) * self.res_deg

    @property
    def lats_center(self) -> np.ndarray:
        # Row 0 is north (lat_max - 0.5*res), standard rasterio north-up orientation
        return self.lat_max - (np.arange(self.nrows, dtype=np.float64) + 0.5) * self.res_deg


def wgs84_radii_m(lat_deg: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return meridional (M) and prime-vertical (N) radii of curvature in meters."""
    phi = np.deg2rad(lat_deg)
    sin_p = np.sin(phi)
    denom = 1.0 - WGS84_E2 * sin_p * sin_p
    M = WGS84_A * (1.0 - WGS84_E2) / (denom ** 1.5)
    N = WGS84_A / np.sqrt(denom)
    return M, N


def cell_area_km2_per_row(lats_deg: np.ndarray, dlat_deg: float, dlon_deg: float) -> np.ndarray:
    """Exact WGS84 ellipsoidal cell area (km^2) for each latitude row."""
    M, N = wgs84_radii_m(lats_deg)
    phi = np.deg2rad(lats_deg)
    dphi = np.deg2rad(dlat_deg)
    dlam = np.deg2rad(dlon_deg)
    area_m2 = M * N * np.cos(phi) * dphi * dlam
    return (area_m2 * 1e-6).astype(np.float64)


def spherical_cell_area_km2_per_row(lats_deg: np.ndarray, dlat_deg: float, dlon_deg: float) -> np.ndarray:
    """Authalic sphere zone area (km^2) for each latitude row (for A1 cross-check)."""
    phi_s = np.deg2rad(lats_deg - 0.5 * dlat_deg)
    phi_n = np.deg2rad(lats_deg + 0.5 * dlat_deg)
    dlam = np.deg2rad(dlon_deg)
    area_m2 = (AUTHALIC_R ** 2) * dlam * (np.sin(phi_n) - np.sin(phi_s))
    return (area_m2 * 1e-6).astype(np.float64)


def compute_terrain_metrics(
    depth_m: np.ndarray,
    lats_deg: np.ndarray,
    dlat_deg: float,
    dlon_deg: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute seafloor slope (deg), 5x5 local relief std (m), and 8-neighbor TRI (m).

    Args:
        depth_m: 2D array (nrows, ncols) of elevation/depth in meters (float32/float64).
        lats_deg: 1D array (nrows,) of row center latitudes in degrees (north-up).
        dlat_deg: Grid latitude spacing in degrees.
        dlon_deg: Grid longitude spacing in degrees.

    Returns:
        slope_deg (float32), relief_std_m (float32), tri_m (float32).
    """
    z = np.asarray(depth_m, dtype=np.float64)
    # Replace non-finite values with local median or 0 only if present
    valid = np.isfinite(z)
    if not np.all(valid):
        fill = float(np.nanmedian(z)) if np.any(valid) else 0.0
        z = np.where(valid, z, fill)

    M, N = wgs84_radii_m(lats_deg)
    dy_m = M * np.deg2rad(dlat_deg)  # (nrows,)
    dx_m = N * np.cos(np.deg2rad(lats_deg)) * np.deg2rad(dlon_deg)  # (nrows,)

    # Central differences (north-up: row index increases southward, sign does not affect slope mag)
    dz_dy = np.gradient(z, axis=0) / dy_m[:, None]
    dz_dx = np.gradient(z, axis=1) / dx_m[:, None]
    slope_deg = np.rad2deg(np.arctan(np.hypot(dz_dx, dz_dy))).astype(np.float32)

    # 5x5 local standard deviation (local relief sigma_z)
    mean_z = uniform_filter(z, size=5, mode="nearest")
    mean_z2 = uniform_filter(z * z, size=5, mode="nearest")
    var_z = np.maximum(0.0, mean_z2 - mean_z * mean_z)
    relief_std_m = np.sqrt(var_z).astype(np.float32)

    # 8-neighbor Terrain Ruggedness Index (mean absolute difference from 8 neighbors)
    zp = np.pad(z, 1, mode="edge")
    acc = np.zeros_like(z, dtype=np.float64)
    for dr in (-1, 0, 1):
        for dc in (-1, 0, 1):
            if dr == 0 and dc == 0:
                continue
            acc += np.abs(zp[1 + dr : 1 + dr + z.shape[0], 1 + dc : 1 + dc + z.shape[1]] - z)
    tri_m = (acc / 8.0).astype(np.float32)

    return slope_deg, relief_std_m, tri_m
