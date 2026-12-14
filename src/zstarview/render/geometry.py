import math

import numpy as np

from ..paths import OBSERVER_MAX_ALT_DEG, OBSERVER_MIN_ALT_DEG
from ..types import ScreenGeometry


def _altaz_to_normalized_xy_vectorized(
    alt_deg: np.ndarray,
    az_deg: np.ndarray,
    view_center_altaz_deg: tuple[float, float],
    *,
    edge_fov_deg: float = 90.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Vectorized conversion of altitude/azimuth to normalized screen coordinates."""
    center_alt, center_az = view_center_altaz_deg
    alt1, az1 = np.radians(center_alt), np.radians(center_az)
    alt2, az2 = np.radians(alt_deg), np.radians(az_deg)

    cos_theta = (
        np.sin(alt1) * np.sin(alt2)
        + np.cos(alt1) * np.cos(alt2) * np.cos(az2 - az1)
    )
    theta = np.arccos(np.clip(cos_theta, -1.0, 1.0))

    edge_fov_rad = math.radians(max(1.0e-6, float(edge_fov_deg)))
    r = theta / edge_fov_rad
    dx = np.cos(alt2) * np.sin(az2 - az1)
    dy = np.cos(alt1) * np.sin(alt2) - np.sin(alt1) * np.cos(alt2) * np.cos(az2 - az1)
    length = np.hypot(dx, dy)
    length[length == 0] = 1.0
    nx = r * dx / length
    ny = -r * dy / length
    return (nx, ny)


def _normalized_to_screen_xy_vectorized(
    nx: np.ndarray, ny: np.ndarray, geometry: ScreenGeometry
) -> tuple[np.ndarray, np.ndarray]:
    """Vectorized conversion of normalized coordinates to screen coordinates."""
    return (
        geometry.center[0] + nx * geometry.radius,
        geometry.center[1] + ny * geometry.radius,
    )


def project_altaz_arrays_to_screen(
    alt_deg: np.ndarray,
    az_deg: np.ndarray,
    *,
    view_center: tuple[float, float],
    edge_fov_deg: float,
    content_fov_deg: float,
    geometry: ScreenGeometry,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Vectorized Alt/Az -> screen (px, py, in_fov) projection."""
    center_alt, center_az = view_center
    alt1 = math.radians(float(center_alt))
    az1 = math.radians(float(center_az))
    alt2 = np.radians(np.asarray(alt_deg, dtype=np.float64))
    az2 = np.radians(np.asarray(az_deg, dtype=np.float64))

    sin_alt1 = math.sin(alt1)
    cos_alt1 = math.cos(alt1)
    sin_alt2 = np.sin(alt2)
    cos_alt2 = np.cos(alt2)
    daz = az2 - az1
    cos_daz = np.cos(daz)
    sin_daz = np.sin(daz)

    cos_theta = np.clip(
        sin_alt1 * sin_alt2 + cos_alt1 * cos_alt2 * cos_daz, -1.0, 1.0
    )
    theta = np.arccos(cos_theta)
    in_fov = np.degrees(theta) <= float(content_fov_deg)

    edge_fov_rad = math.radians(max(1.0e-6, float(edge_fov_deg)))
    r = theta / edge_fov_rad

    dx = cos_alt2 * sin_daz
    dy = cos_alt1 * sin_alt2 - sin_alt1 * cos_alt2 * cos_daz
    length = np.hypot(dx, dy)
    safe_len = np.where(length > 1.0e-12, length, 1.0)
    dx_norm = np.where(length > 1.0e-12, dx / safe_len, 0.0)
    dy_norm = np.where(length > 1.0e-12, dy / safe_len, 0.0)

    nx = r * dx_norm
    ny = -r * dy_norm
    px, py = _normalized_to_screen_xy_vectorized(nx, ny, geometry)
    return px, py, in_fov


def get_screen_geometry(
    width_px: int,
    height_px: int,
    view_alt_deg: float,
    *,
    edge_fov_deg: float = 95.0,
    content_fov_deg: float = 115.0,
    vertical_fov_deg: float | None = None,
) -> ScreenGeometry:
    """Calculate circular viewport geometry."""
    margin_x = 0
    margin_y = 0
    avail_w = max(2, int(width_px) - margin_x * 2)
    avail_h = max(2, int(height_px) - margin_y * 2)
    alt = max(OBSERVER_MIN_ALT_DEG, min(OBSERVER_MAX_ALT_DEG, float(view_alt_deg)))
    edge_fov = max(1.0e-6, float(edge_fov_deg))
    content_fov = max(edge_fov, float(content_fov_deg))

    vertical_fov = edge_fov if vertical_fov_deg is None else vertical_fov_deg
    top_fraction = vertical_fov / edge_fov
    # Express the aspect ratio relative to the wide/portrait boundary.
    relative_aspect = width_px / max(1, height_px) * top_fraction
    if relative_aspect >= 1.0:
        # At the boundary the width limit puts the center halfway down.
        # Limit the altitude adjustment so that the height cap agrees there.
        layout_angle = 90.0 if vertical_fov == edge_fov else vertical_fov
        altitude_adjustment = max(-0.5, min(1.0, alt / layout_angle))
        radius_height = avail_h / (1.0 + altitude_adjustment) / top_fraction
        radius_px = max(1, min(avail_w // 2, int(radius_height)))
        center = (int(width_px) // 2, max(1, int(radius_px * top_fraction)))
    else:
        content_fit_radius = avail_h / 2.0 * edge_fov / content_fov
        boundary_radius = avail_h / 2.0 / top_fraction
        t = max(0.0, (relative_aspect - 0.5) / 0.5)
        radius = content_fit_radius + (boundary_radius - content_fit_radius) * t
        radius_px = max(1, int(radius))
        center = (int(width_px) // 2, int(height_px) // 2)
    return ScreenGeometry(center, radius_px)


def normalized_to_screen_xy(
    nx: float, ny: float, geometry: ScreenGeometry
) -> tuple[float, float]:
    """Convert normalized coordinates to screen coordinates."""
    return geometry.center[0] + nx * geometry.radius, geometry.center[1] + ny * geometry.radius
