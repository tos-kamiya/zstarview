"""Dedicated renderer and adaptive caches for F-key hold timelapse preview."""

from __future__ import annotations

import math
import time
from dataclasses import dataclass, replace
from typing import Any

import numpy as np
from PySide6.QtCore import QLineF, QPoint, QPointF, Qt
from PySide6.QtGui import QColor, QImage, QPainter, QPainterPath, QPen, QPolygonF

from ..gui.composite import SkyCompositorCache
from ..gui.timelapse_preview import (
    DEFAULT_TIMELAPSE_CONFIG,
    TimelapsePreviewConfig,
    TimelapsePreviewSession,
)
from ..night_lights import sky_disc_ambient_sun_altitude_factor
from ..types import (
    CelestialData,
    PlanetBody,
    ScreenGeometry,
    ViewerData,
    ViewProjection,
)
from . import molecular_cloud_overlay as render_molecular_cloud_overlay
from . import pipeline as shared_pipeline
from . import sky_disc as render_sky_disc
from . import stars as render_stars
from . import time_of_day_marker as render_time_of_day_marker
from . import zstarview_pipeline
from .aerosol_profile import bundled_aod550_or_default
from .molecular_cloud_constants import MOLECULAR_CLOUD_GAMMA
from .photometry import bv_to_rgb_vectorized, planet_marker_color
from .qt_image import np_rgba_to_qimage
from .render_types import FrameContext, RenderHudState, RenderSceneData, RenderStyle

# Named rendering constants (no scattered magic numbers)
MOON_TRAIL_RGB: tuple[int, int, int] = (225, 232, 245)
SUN_MOON_BODY_NAMES: frozenset[str] = frozenset({"sun", "moon"})
ALPHA_CHANNEL_MAX = 255
MIN_RENDER_DIM_PX = 2
MIN_VISIBLE_SEGMENT_ALPHA = 2
ANGULAR_LENGTH_EPSILON = 1.0e-12
ELAPSED_SPAN_EPSILON = 1.0e-9
TIME_OF_DAY_MARKER_MAX_ALT_DEG = 3.0
TIME_OF_DAY_MARKER_SAMPLE_COUNT = 4
SIMPLIFIED_STAR_TRAIL_ALPHA_SCALE = 0.85
LANDSCAPE_TIMELAPSE_ANNOTATION_OPACITY = 1.0
MOON_LOCAL_FALLBACK_STYLE = "sphere"
MOON_EXTERNAL_IMAGE_STYLE = "image"
STAR_TRAIL_BRIGHT_TIER_ALPHA_SCALE = 1.0
STAR_TRAIL_FAINT_TIER_ALPHA_SCALE = 0.55
TERRAIN_HORIZON_CLIP_MIN_POINTS = 3
BRIGHT_STAR_DIAMOND_VMAG_LIMIT = 2.0
BRIGHT_STAR_DIAMOND_VMAG_CLIP_MAX = 4.0
BRIGHT_STAR_DIAMOND_EXPONENT_PER_MAG = 0.12
LARGE_STAR_OUTLINE_MIN_SIZE_PX = 7
LARGE_STAR_OUTLINE_WIDTH_PX = 2.0
DIAMOND_OUTLINE_WIDTH_PX = 1.0
FAINT_STAR_POINT_QUANTIZE_MASK = 0xF8


def _compute_scaled_grid_size(
    full_w: int,
    full_h: int,
    *,
    max_dim_px: int,
    min_dim_px: int,
) -> tuple[int, int]:
    """Return a reduced (width, height) preserving viewport aspect ratio."""
    fw = max(MIN_RENDER_DIM_PX, int(full_w))
    fh = max(MIN_RENDER_DIM_PX, int(full_h))
    longest = max(fw, fh)
    scale = min(1.0, float(max_dim_px) / float(longest))
    w = max(min(fw, int(min_dim_px)), int(round(fw * scale)))
    h = max(min(fh, int(min_dim_px)), int(round(fh * scale)))
    return max(MIN_RENDER_DIM_PX, w), max(MIN_RENDER_DIM_PX, h)


def _scaled_geometry(
    geometry: ScreenGeometry,
    full_w: int,
    full_h: int,
    low_w: int,
    low_h: int,
) -> ScreenGeometry:
    sx = float(low_w) / max(1.0, float(full_w))
    sy = float(low_h) / max(1.0, float(full_h))
    return ScreenGeometry(
        center=(
            int(round(float(geometry.center[0]) * sx)),
            int(round(float(geometry.center[1]) * sy)),
        ),
        radius=max(1, int(round(float(geometry.radius) * min(sx, sy)))),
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
    """Vectorized Alt/Az -> screen (px, py, in_fov) projection matching ``altaz_to_normalized_xy``."""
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
    safe_len = np.where(length > ANGULAR_LENGTH_EPSILON, length, 1.0)
    dx_norm = np.where(length > ANGULAR_LENGTH_EPSILON, dx / safe_len, 0.0)
    dy_norm = np.where(length > ANGULAR_LENGTH_EPSILON, dy / safe_len, 0.0)

    nx = r * dx_norm
    ny = -r * dy_norm
    cx, cy = geometry.center
    radius = float(geometry.radius)
    px = float(cx) + nx * radius
    py = float(cy) + ny * radius
    return px, py, in_fov


def segment_trail_points(
    px_series: np.ndarray,
    py_series: np.ndarray,
    in_fov_series: np.ndarray,
    progress_series: np.ndarray,
    *,
    max_jump_px: float,
) -> list[list[tuple[float, float, float]]]:
    """Split one body's projected trail into contiguous drawable polylines.

    Breaks segments whenever a point leaves ``content_fov_deg`` or jumps across
    the viewport by more than ``max_jump_px``.
    """
    n_pts = int(px_series.shape[0])
    if n_pts < 2:
        return []
    max_jump_sq = float(max_jump_px) * float(max_jump_px)
    polylines: list[list[tuple[float, float, float]]] = []
    current: list[tuple[float, float, float]] = []
    for idx in range(n_pts):
        if not bool(in_fov_series[idx]):
            if len(current) >= 2:
                polylines.append(current)
            current = []
            continue
        x = float(px_series[idx])
        y = float(py_series[idx])
        p = float(progress_series[idx])
        if not (math.isfinite(x) and math.isfinite(y)):
            if len(current) >= 2:
                polylines.append(current)
            current = []
            continue
        if current:
            dx = x - current[-1][0]
            dy = y - current[-1][1]
            if (dx * dx + dy * dy) > max_jump_sq:
                if len(current) >= 2:
                    polylines.append(current)
                current = [(x, y, p)]
                continue
        current.append((x, y, p))
    if len(current) >= 2:
        polylines.append(current)
    return polylines


def _gradient_alpha(
    progress: float,
    *,
    base_alpha: float,
    config: TimelapsePreviewConfig,
) -> int:
    u = max(0.0, min(1.0, float(progress)))
    min_f = max(0.0, min(1.0, float(config.trail_min_alpha_factor)))
    factor = min_f + (1.0 - min_f) * (u ** float(config.trail_gradient_exponent))
    return int(round(max(0.0, min(1.0, float(base_alpha) * factor)) * ALPHA_CHANNEL_MAX))


def _draw_gradient_polylines(
    painter: QPainter,
    polylines: list[list[tuple[float, float, float]]],
    *,
    rgb: tuple[int, int, int],
    base_alpha: float,
    line_width_px: float,
    config: TimelapsePreviewConfig,
) -> None:
    if not polylines or base_alpha <= 0.0:
        return
    pen = QPen()
    pen.setWidthF(max(0.5, float(line_width_px)))
    pen.setCapStyle(Qt.PenCapStyle.RoundCap)
    pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
    red, green, blue = rgb
    for poly in polylines:
        for idx in range(len(poly) - 1):
            x0, y0, p0 = poly[idx]
            x1, y1, p1 = poly[idx + 1]
            alpha_u8 = _gradient_alpha(
                0.5 * (p0 + p1),
                base_alpha=base_alpha,
                config=config,
            )
            if alpha_u8 < MIN_VISIBLE_SEGMENT_ALPHA:
                continue
            pen.setColor(QColor(red, green, blue, alpha_u8))
            painter.setPen(pen)
            painter.drawLine(QPointF(x0, y0), QPointF(x1, y1))


def draw_star_trails(
    painter: QPainter,
    *,
    session: TimelapsePreviewSession,
    viewer: ViewerData,
    geometry: ScreenGeometry,
    line_width_scale: float,
    opacity_scale: float = 1.0,
) -> None:
    """Draw smooth diurnal-arc gradient trails for timelapse stars using batched drawLines."""
    times, alts, azs = session.build_star_trail_series()
    if times.size < 2 or alts.shape[1] == 0:
        return

    config = session.config
    t_start = float(times[0])
    t_span = max(ELAPSED_SPAN_EPSILON, float(times[-1]) - t_start)
    progress = np.clip((times - t_start) / t_span, 0.0, 1.0)
    mid_progress = 0.5 * (progress[:-1] + progress[1:])

    px, py, in_fov = project_altaz_arrays_to_screen(
        alts,
        azs,
        view_center=viewer.view_center,
        edge_fov_deg=float(viewer.edge_fov_deg),
        content_fov_deg=float(viewer.content_fov_deg),
        geometry=geometry,
    )

    max_jump_px = float(geometry.radius) * float(config.max_screen_jump_radius_ratio)
    max_jump_sq = max_jump_px * max_jump_px
    dx = px[1:, :] - px[:-1, :]
    dy = py[1:, :] - py[:-1, :]
    seg_valid = (
        in_fov[:-1, :]
        & in_fov[1:, :]
        & np.isfinite(dx)
        & np.isfinite(dy)
        & ((dx * dx + dy * dy) <= max_jump_sq)
    )
    if not np.any(seg_valid):
        return

    bucket_count = max(1, int(config.trail_gradient_buckets))
    bucket_indices = np.clip(
        np.floor(mid_progress * bucket_count).astype(np.int32),
        0,
        bucket_count - 1,
    )
    bv_rgb = bv_to_rgb_vectorized(session.trail_star_bv)
    vmag = session.trail_star_vmag
    is_bright_tier = vmag <= float(config.star_trail_bright_vmag_split)
    base_alpha_limit = float(config.star_trail_base_alpha) * max(
        0.0, min(1.0, float(opacity_scale))
    )
    scale = max(0.5, float(line_width_scale))
    tier_widths = (
        float(config.star_trail_min_width_px) * scale,
        float(config.star_trail_max_width_px) * scale,
    )
    tier_alpha_scales = (
        max(
            float(config.star_trail_min_brightness_factor),
            STAR_TRAIL_FAINT_TIER_ALPHA_SCALE,
        ),
        STAR_TRAIL_BRIGHT_TIER_ALPHA_SCALE,
    )

    seg_rows, seg_cols = np.nonzero(seg_valid)
    x0_arr = px[seg_rows, seg_cols]
    y0_arr = py[seg_rows, seg_cols]
    x1_arr = px[seg_rows + 1, seg_cols]
    y1_arr = py[seg_rows + 1, seg_cols]

    # Group segments by (tier, bucket, rgb) so Qt draws all lines in each batch in C++
    batches: dict[tuple[int, int, int, int, int], list[QLineF]] = {}
    rows_list = seg_rows.tolist()
    cols_list = seg_cols.tolist()
    x0_list = x0_arr.tolist()
    y0_list = y0_arr.tolist()
    x1_list = x1_arr.tolist()
    y1_list = y1_arr.tolist()
    bright_list = is_bright_tier.tolist()
    bucket_list = bucket_indices.tolist()
    r_list = bv_rgb[:, 0].tolist()
    g_list = bv_rgb[:, 1].tolist()
    b_list = bv_rgb[:, 2].tolist()
    for idx in range(len(rows_list)):
        row = rows_list[idx]
        col = cols_list[idx]
        tier = 1 if bright_list[col] else 0
        bucket = bucket_list[row]
        key = (tier, bucket, r_list[col], g_list[col], b_list[col])
        line = QLineF(x0_list[idx], y0_list[idx], x1_list[idx], y1_list[idx])
        batch = batches.get(key)
        if batch is None:
            batches[key] = [line]
        else:
            batch.append(line)

    painter.save()
    painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
    try:
        pen = QPen()
        pen.setCapStyle(Qt.PenCapStyle.RoundCap)
        for (tier, bucket, red, green, blue), lines in batches.items():
            bucket_progress = (float(bucket) + 0.5) / float(bucket_count)
            alpha_u8 = _gradient_alpha(
                bucket_progress,
                base_alpha=base_alpha_limit * tier_alpha_scales[tier],
                config=config,
            )
            if alpha_u8 < MIN_VISIBLE_SEGMENT_ALPHA:
                continue
            pen.setWidthF(max(0.5, tier_widths[tier]))
            pen.setColor(QColor(red, green, blue, alpha_u8))
            painter.setPen(pen)
            painter.drawLines(lines)
    finally:
        painter.restore()


def draw_star_trail_head_segments(
    painter: QPainter,
    *,
    session: TimelapsePreviewSession,
    viewer: ViewerData,
    geometry: ScreenGeometry,
    from_alt_deg: np.ndarray,
    from_az_deg: np.ndarray,
    line_width_scale: float,
    opacity_scale: float = 1.0,
) -> None:
    """Draw only the leading segment from the cached trail timestamp to t_now."""
    cur_alt, cur_az = session.current_trail_star_altaz
    if cur_alt.size == 0 or from_alt_deg.size != cur_alt.size:
        return
    config = session.config
    alts = np.stack((from_alt_deg, cur_alt), axis=0)
    azs = np.stack((from_az_deg, cur_az), axis=0)
    px, py, in_fov = project_altaz_arrays_to_screen(
        alts,
        azs,
        view_center=viewer.view_center,
        edge_fov_deg=float(viewer.edge_fov_deg),
        content_fov_deg=float(viewer.content_fov_deg),
        geometry=geometry,
    )
    max_jump_px = float(geometry.radius) * float(config.max_screen_jump_radius_ratio)
    dx = px[1] - px[0]
    dy = py[1] - py[0]
    valid = (
        in_fov[0]
        & in_fov[1]
        & np.isfinite(dx)
        & np.isfinite(dy)
        & ((dx * dx + dy * dy) <= max_jump_px * max_jump_px)
    )
    if not np.any(valid):
        return

    bv_rgb = bv_to_rgb_vectorized(session.trail_star_bv)
    is_bright = session.trail_star_vmag <= float(config.star_trail_bright_vmag_split)
    base_alpha = float(config.star_trail_base_alpha) * max(
        0.0, min(1.0, float(opacity_scale))
    )
    scale = max(0.5, float(line_width_scale))
    tier_widths = (
        float(config.star_trail_min_width_px) * scale,
        float(config.star_trail_max_width_px) * scale,
    )
    tier_alpha_scales = (
        max(
            float(config.star_trail_min_brightness_factor),
            STAR_TRAIL_FAINT_TIER_ALPHA_SCALE,
        ),
        STAR_TRAIL_BRIGHT_TIER_ALPHA_SCALE,
    )

    indices = np.nonzero(valid)[0].tolist()
    batches: dict[tuple[int, int, int, int], list[QLineF]] = {}
    for col in indices:
        tier = 1 if bool(is_bright[col]) else 0
        key = (tier, int(bv_rgb[col, 0]), int(bv_rgb[col, 1]), int(bv_rgb[col, 2]))
        line = QLineF(
            float(px[0, col]),
            float(py[0, col]),
            float(px[1, col]),
            float(py[1, col]),
        )
        batch = batches.get(key)
        if batch is None:
            batches[key] = [line]
        else:
            batch.append(line)

    painter.save()
    painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
    try:
        pen = QPen()
        pen.setCapStyle(Qt.PenCapStyle.RoundCap)
        for (tier, red, green, blue), lines in batches.items():
            alpha_u8 = _gradient_alpha(
                1.0,
                base_alpha=base_alpha * tier_alpha_scales[tier],
                config=config,
            )
            if alpha_u8 < MIN_VISIBLE_SEGMENT_ALPHA:
                continue
            pen.setWidthF(max(0.5, tier_widths[tier]))
            pen.setColor(QColor(red, green, blue, alpha_u8))
            painter.setPen(pen)
            painter.drawLines(lines)
    finally:
        painter.restore()


def _star_rgb_to_qcolor(red_f: float, green_f: float, blue_f: float) -> QColor | None:
    """Convert premultiplied star RGB float channels to straight-alpha QColor matching stars.py."""
    r = int(min(float(ALPHA_CHANNEL_MAX), max(0.0, float(red_f))))
    g = int(min(float(ALPHA_CHANNEL_MAX), max(0.0, float(green_f))))
    b = int(min(float(ALPHA_CHANNEL_MAX), max(0.0, float(blue_f))))
    alpha = max(r, g, b)
    if alpha <= 0:
        return None
    scale = float(ALPHA_CHANNEL_MAX) / float(alpha)
    return QColor(
        min(ALPHA_CHANNEL_MAX, int(round(r * scale))),
        min(ALPHA_CHANNEL_MAX, int(round(g * scale))),
        min(ALPHA_CHANNEL_MAX, int(round(b * scale))),
        alpha,
    )


def draw_timelapse_star_bodies(
    painter: QPainter,
    *,
    session: TimelapsePreviewSession,
    celestial_data: CelestialData,
    viewer: ViewerData,
    geometry: ScreenGeometry,
    style: RenderStyle,
    line_width_scale: float,
) -> None:
    """Direct QPainter rendering for bright stars at t_now matching normal star sizing and shapes."""
    stars = celestial_data.stars
    if stars["alt"].size == 0:
        return

    outline_bright_bodies = str(style.bright_bodies_mode) == "outline"
    outline_render_scale = float(line_width_scale)
    effective_body_vmag_limit = min(
        float(session.config.star_body_vmag_limit),
        float(style.vmag_limit),
    )
    style_arrays = render_stars._star_style_arrays(
        stars,
        star_base_radius=float(style.star_base_radius),
        visibility_boost=float(style.star_visibility_boost),
        outline_bright_bodies=outline_bright_bodies,
        outline_render_scale=outline_render_scale,
        draw_vmag_limit=effective_body_vmag_limit,
        draw_vmag_min_exclusive=None,
    )
    if style_arrays is None:
        return

    if style_arrays.draw_mask is not None:
        alts = stars["alt"][style_arrays.draw_mask]
        azs = stars["az"][style_arrays.draw_mask]
    else:
        alts = stars["alt"]
        azs = stars["az"]

    px, py, in_fov = project_altaz_arrays_to_screen(
        alts,
        azs,
        view_center=viewer.view_center,
        edge_fov_deg=float(viewer.edge_fov_deg),
        content_fov_deg=float(viewer.content_fov_deg),
        geometry=geometry,
    )
    visible = np.nonzero(in_fov)[0]
    if visible.size == 0:
        return

    if float(style.sky_disc_alpha) > 0.0:
        render_stars.draw_bright_star_underlay(
            painter,
            geometry,
            celestial_data,
            viewer,
            float(style.star_base_radius),
            outline_bright_bodies=outline_bright_bodies,
            outline_render_scale=outline_render_scale,
            draw_vmag_limit=min(
                float(session.config.star_underlay_vmag_limit),
                effective_body_vmag_limit,
            ),
        )

    vmag = style_arrays.vmag
    size_px = style_arrays.size_px
    star_colors = style_arrays.star_colors
    ix_arr = np.round(px).astype(int)
    iy_arr = np.round(py).astype(int)
    vis_list = visible.tolist()
    ix_list = ix_arr.tolist()
    iy_list = iy_arr.tolist()
    vmag_list = vmag.tolist()
    size_list = size_px.tolist()
    r_list = star_colors[:, 0].tolist()
    g_list = star_colors[:, 1].tolist()
    b_list = star_colors[:, 2].tolist()

    painter.save()
    painter.setRenderHint(QPainter.RenderHint.Antialiasing, False)
    try:
        # 1. Batch 1px faint stars by quantized RGBA via drawPoints; draw >=2px as rects
        point_batches: dict[tuple[int, int, int, int], list[QPoint]] = {}
        for idx in vis_list:
            mag = float(vmag_list[idx])
            if outline_bright_bodies and mag <= BRIGHT_STAR_DIAMOND_VMAG_LIMIT:
                continue
            sz = int(size_list[idx])
            if sz <= 0:
                continue
            color = _star_rgb_to_qcolor(r_list[idx], g_list[idx], b_list[idx])
            if color is None:
                continue
            if sz == 1:
                # Quantize faint point colors slightly (step 8) to maximize batching
                rgba_key = (
                    color.red() & FAINT_STAR_POINT_QUANTIZE_MASK,
                    color.green() & FAINT_STAR_POINT_QUANTIZE_MASK,
                    color.blue() & FAINT_STAR_POINT_QUANTIZE_MASK,
                    color.alpha() & FAINT_STAR_POINT_QUANTIZE_MASK,
                )
                pt = QPoint(ix_list[idx], iy_list[idx])
                batch = point_batches.get(rgba_key)
                if batch is None:
                    point_batches[rgba_key] = [pt]
                else:
                    batch.append(pt)
                continue
            half = sz // 2
            x0 = ix_list[idx] - half
            y0 = iy_list[idx] - half
            if sz >= LARGE_STAR_OUTLINE_MIN_SIZE_PX:
                pen = QPen(color, LARGE_STAR_OUTLINE_WIDTH_PX)
                painter.setPen(pen)
                painter.setBrush(Qt.BrushStyle.NoBrush)
                painter.drawRect(x0, y0, sz - 1, sz - 1)
            else:
                painter.fillRect(x0, y0, sz, sz, color)

        if point_batches:
            point_pen = QPen()
            point_pen.setWidth(1)
            for (pr, pg, pb, pa), points in point_batches.items():
                if pa < MIN_VISIBLE_SEGMENT_ALPHA:
                    continue
                point_pen.setColor(QColor(pr, pg, pb, pa))
                painter.setPen(point_pen)
                painter.drawPoints(points)

        # 2. Bright-star diamond emphasis (vmag <= 2.0), matching stars.py
        diamond_scale = (
            render_stars._OUTLINE_DIAMOND_SCALE
            if outline_bright_bodies
            else render_stars._DIAMOND_OVERLAY_SCALE
        )
        diamond_gain = (
            render_stars._OUTLINE_DIAMOND_GAIN
            if outline_bright_bodies
            else render_stars._DIAMOND_OVERLAY_GAIN
        )
        for idx in vis_list:
            mag = float(vmag_list[idx])
            if mag > BRIGHT_STAR_DIAMOND_VMAG_LIMIT:
                continue
            sz = int(size_list[idx])
            if sz <= 0:
                continue
            color = _star_rgb_to_qcolor(
                r_list[idx] * diamond_gain,
                g_list[idx] * diamond_gain,
                b_list[idx] * diamond_gain,
            )
            if color is None:
                continue
            bright_scale = 10.0 ** (
                BRIGHT_STAR_DIAMOND_EXPONENT_PER_MAG
                * max(
                    0.0,
                    min(
                        BRIGHT_STAR_DIAMOND_VMAG_CLIP_MAX,
                        BRIGHT_STAR_DIAMOND_VMAG_LIMIT - mag,
                    ),
                )
            )
            half_diag = max(0.5, 0.5 * float(sz) * bright_scale * diamond_scale)
            cx = float(ix_list[idx])
            cy = float(iy_list[idx])
            diamond = QPolygonF(
                [
                    QPointF(cx, cy - half_diag),
                    QPointF(cx + half_diag, cy),
                    QPointF(cx, cy + half_diag),
                    QPointF(cx - half_diag, cy),
                ]
            )
            if outline_bright_bodies:
                painter.setPen(QPen(color, DIAMOND_OUTLINE_WIDTH_PX))
                painter.setBrush(Qt.BrushStyle.NoBrush)
                painter.drawPolygon(diamond)
            else:
                painter.setPen(Qt.PenStyle.NoPen)
                painter.setBrush(color)
                painter.drawPolygon(diamond)
    finally:
        painter.restore()


def draw_planet_trails(
    painter: QPainter,
    *,
    session: TimelapsePreviewSession,
    viewer: ViewerData,
    geometry: ScreenGeometry,
    line_width_scale: float,
    opacity_scale: float = 1.0,
) -> None:
    """Draw smooth orbital/diurnal gradient trails for Sun, Moon, and planets."""
    trails = session.build_planet_trail_series(
        view_center=viewer.view_center,
        content_fov_deg=float(viewer.content_fov_deg),
    )
    if not trails:
        return

    config = session.config
    max_jump_px = float(geometry.radius) * float(config.max_screen_jump_radius_ratio)
    base_alpha = float(config.planet_trail_base_alpha) * max(
        0.0, min(1.0, float(opacity_scale))
    )

    painter.save()
    painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
    try:
        for body_name, samples in trails.items():
            if len(samples) < 2:
                continue
            times = np.asarray([pt[0] for pt in samples], dtype=np.float64)
            alts = np.asarray([pt[1] for pt in samples], dtype=np.float64)
            azs = np.asarray([pt[2] for pt in samples], dtype=np.float64)
            t_start = float(times[0])
            t_span = max(ELAPSED_SPAN_EPSILON, float(times[-1]) - t_start)
            progress = np.clip((times - t_start) / t_span, 0.0, 1.0)
            px, py, in_fov = project_altaz_arrays_to_screen(
                alts,
                azs,
                view_center=viewer.view_center,
                edge_fov_deg=float(viewer.edge_fov_deg),
                content_fov_deg=float(viewer.content_fov_deg),
                geometry=geometry,
            )
            if not np.any(in_fov):
                continue
            polylines = segment_trail_points(
                px,
                py,
                in_fov,
                progress,
                max_jump_px=max_jump_px,
            )
            if not polylines:
                continue
            if body_name == "moon":
                rgb = MOON_TRAIL_RGB
            else:
                color = planet_marker_color(body_name)
                rgb = (color.red(), color.green(), color.blue())
            width_px = (
                float(config.sun_moon_trail_width_px)
                if body_name in SUN_MOON_BODY_NAMES
                else float(config.planet_trail_width_px)
            ) * max(0.5, float(line_width_scale))
            _draw_gradient_polylines(
                painter,
                polylines,
                rgb=rgb,
                base_alpha=base_alpha,
                line_width_px=width_px,
                config=config,
            )
    finally:
        painter.restore()


@dataclass
class _SkyDiscGridCache:
    key: tuple[object, ...]
    low_w: int
    low_h: int
    alt: np.ndarray
    az: np.ndarray
    inside: np.ndarray


class TimelapseSkyDiscCache:
    """Low-resolution adaptive sky-disc generator with automatic black fallback."""

    def __init__(self, config: TimelapsePreviewConfig = DEFAULT_TIMELAPSE_CONFIG) -> None:
        self.config = config
        self._grid: _SkyDiscGridCache | None = None
        self._last_sun_altaz: tuple[float, float] | None = None
        self._last_image: QImage | None = None
        self._last_style_key: tuple[object, ...] | None = None
        self._slow_strikes: int = 0
        self.fallback_black: bool = False

    def _ensure_grid(
        self,
        *,
        full_w: int,
        full_h: int,
        geometry: ScreenGeometry,
        projection: ViewProjection,
    ) -> _SkyDiscGridCache:
        key = (
            full_w,
            full_h,
            geometry.center,
            geometry.radius,
            projection,
        )
        if self._grid is not None and self._grid.key == key:
            return self._grid
        low_w, low_h = _compute_scaled_grid_size(
            full_w,
            full_h,
            max_dim_px=int(self.config.sky_disc_max_dim_px),
            min_dim_px=int(self.config.sky_disc_min_dim_px),
        )
        low_geo = _scaled_geometry(geometry, full_w, full_h, low_w, low_h)
        alt, az, inside = render_sky_disc._inverse_project_disc(
            low_w, low_h, low_geo, projection
        )
        self._grid = _SkyDiscGridCache(
            key=key,
            low_w=low_w,
            low_h=low_h,
            alt=alt,
            az=az,
            inside=inside,
        )
        self._last_sun_altaz = None
        self._last_image = None
        return self._grid

    def _sun_moved_enough(self, sun_altaz: tuple[float, float]) -> bool:
        if self._last_sun_altaz is None:
            return True
        deep_night = float(self.config.sky_disc_deep_night_sun_alt_deg)
        if (
            float(sun_altaz[0]) <= deep_night
            and float(self._last_sun_altaz[0]) <= deep_night
        ):
            return False
        d_alt = abs(float(sun_altaz[0]) - float(self._last_sun_altaz[0]))
        raw_daz = abs(float(sun_altaz[1]) - float(self._last_sun_altaz[1])) % 360.0
        d_az = min(raw_daz, 360.0 - raw_daz)
        return (
            d_alt >= float(self.config.sky_disc_sun_alt_step_deg)
            or d_az >= float(self.config.sky_disc_sun_az_step_deg)
        )

    def render(
        self,
        *,
        full_w: int,
        full_h: int,
        geometry: ScreenGeometry,
        viewer: ViewerData,
        sun_altaz: tuple[float, float] | None,
        sky_disc_alpha: float,
        aerosol_optical_depth: float,
    ) -> QImage | None:
        if float(sky_disc_alpha) <= 0.0 or sun_altaz is None or self.fallback_black:
            return None
        projection = ViewProjection(
            view_center=viewer.view_center,
            edge_fov_deg=float(viewer.edge_fov_deg),
            content_fov_deg=float(viewer.content_fov_deg),
        )
        grid = self._ensure_grid(
            full_w=full_w,
            full_h=full_h,
            geometry=geometry,
            projection=projection,
        )
        style_key = (
            round(float(sky_disc_alpha), 4),
            round(float(aerosol_optical_depth), 4),
            round(float(viewer.observer_height_m), 1),
        )
        if (
            self._last_image is not None
            and self._last_style_key == style_key
            and not self._sun_moved_enough(sun_altaz)
        ):
            return self._last_image

        t0 = time.perf_counter()
        rgba = np.zeros((grid.low_h, grid.low_w, 4), dtype=np.uint8)
        if grid.alt.size > 0:
            ambient_scale = 1.0 + (
                1.0 - sky_disc_ambient_sun_altitude_factor(float(sun_altaz[0]))
            )
            colors = render_sky_disc.sky_color_samples(
                grid.alt,
                grid.az,
                sun_altaz,
                alpha=float(sky_disc_alpha),
                observer_height_m=float(viewer.observer_height_m),
                ambient_scale=ambient_scale,
                aerosol_optical_depth=float(aerosol_optical_depth),
            )
            rgba[..., :3][grid.inside] = np.clip(
                np.round(colors * float(ALPHA_CHANNEL_MAX)), 0, ALPHA_CHANNEL_MAX
            ).astype(np.uint8)
            rgba[..., 3][grid.inside] = ALPHA_CHANNEL_MAX
        image = np_rgba_to_qimage(rgba).convertToFormat(
            QImage.Format.Format_ARGB32_Premultiplied
        )
        elapsed_ms = (time.perf_counter() - t0) * 1000.0
        if elapsed_ms > float(self.config.sky_disc_budget_ms):
            self._slow_strikes += 1
            if self._slow_strikes >= int(self.config.sky_disc_slow_strikes_limit):
                self.fallback_black = True
                self._last_image = None
                return None
        else:
            self._slow_strikes = 0

        self._last_sun_altaz = (float(sun_altaz[0]), float(sun_altaz[1]))
        self._last_style_key = style_key
        self._last_image = image
        return image


@dataclass
class _DiffuseSkyGridCache:
    key: tuple[object, ...]
    low_w: int
    low_h: int
    altaz_vectors: np.ndarray
    inside: np.ndarray


class TimelapseDiffuseSkyCache:
    """Fast rotating Gaia/AKARI diffuse-sky QImage sampler using cached inverse projection."""

    def __init__(self, config: TimelapsePreviewConfig = DEFAULT_TIMELAPSE_CONFIG) -> None:
        self.config = config
        self._grid: _DiffuseSkyGridCache | None = None

    def _ensure_grid(
        self,
        *,
        full_w: int,
        full_h: int,
        geometry: ScreenGeometry,
        projection: ViewProjection,
    ) -> _DiffuseSkyGridCache:
        key = (full_w, full_h, geometry.center, geometry.radius, projection)
        if self._grid is not None and self._grid.key == key:
            return self._grid
        low_w, low_h = _compute_scaled_grid_size(
            full_w,
            full_h,
            max_dim_px=int(self.config.diffuse_sky_max_dim_px),
            min_dim_px=int(self.config.diffuse_sky_min_dim_px),
        )
        low_geo = _scaled_geometry(geometry, full_w, full_h, low_w, low_h)
        alt, az, inside = render_sky_disc._inverse_project_disc(
            low_w, low_h, low_geo, projection
        )
        if alt.size > 0:
            alt_rad = np.radians(alt)
            az_rad = np.radians(az)
            altaz_vectors = np.column_stack(
                (
                    np.cos(alt_rad) * np.cos(az_rad),
                    np.cos(alt_rad) * np.sin(az_rad),
                    np.sin(alt_rad),
                )
            ).astype(np.float64, copy=False)
        else:
            altaz_vectors = np.zeros((0, 3), dtype=np.float64)
        self._grid = _DiffuseSkyGridCache(
            key=key,
            low_w=low_w,
            low_h=low_h,
            altaz_vectors=altaz_vectors,
            inside=inside,
        )
        return self._grid

    def render_qimage(
        self,
        *,
        full_w: int,
        full_h: int,
        geometry: ScreenGeometry,
        projection: ViewProjection,
        icrs_to_altaz: np.ndarray,
        sun_alt_deg: float | None,
        source: str,
        opacity: float,
        ignore_sun_fade: bool = False,
    ) -> QImage | None:
        """Return a low-res premultiplied QImage ready for GPU/Qt SmoothPixmapTransform Plus blit."""
        if float(opacity) <= 0.0:
            return None
        if not ignore_sun_fade and (
            sun_alt_deg is None
            or float(sun_alt_deg)
            > render_molecular_cloud_overlay.MOLECULAR_CLOUD_MAX_SUN_ALT_DEG
        ):
            return None
        cache_path = render_molecular_cloud_overlay.molecular_cloud_cache_path(source)
        if not cache_path.is_file():
            return None
        try:
            stat = cache_path.stat()
        except OSError:
            return None
        asset = render_molecular_cloud_overlay._load_display_asset(
            str(cache_path), int(stat.st_mtime_ns)
        )
        if asset is None:
            return None
        data, bands = asset
        grid = self._ensure_grid(
            full_w=full_w,
            full_h=full_h,
            geometry=geometry,
            projection=projection,
        )
        if grid.altaz_vectors.size == 0:
            return None

        icrs_vectors = grid.altaz_vectors @ icrs_to_altaz
        galactic_vectors = (
            icrs_vectors @ render_molecular_cloud_overlay._ICRS_TO_GALACTIC.T
        )
        gal_lon = (
            np.degrees(np.arctan2(galactic_vectors[:, 1], galactic_vectors[:, 0]))
            % 360.0
        )
        gal_lat = np.degrees(np.arcsin(np.clip(galactic_vectors[:, 2], -1.0, 1.0)))

        if not bands:
            height, width = data.shape[:2]
            x = np.floor(((180.0 - gal_lon) % 360.0) / 360.0 * width).astype(np.int64)
            y = np.clip(
                np.rint((90.0 - gal_lat) / 180.0 * (height - 1)), 0, height - 1
            ).astype(np.int64)
            rgb = data[y, x]
        else:
            width = data.shape[2]
            height = data.shape[1]
            x = np.floor(gal_lon / 360.0 * width).astype(np.int64) % width
            y = np.clip(
                np.rint((90.0 - gal_lat) / 180.0 * (height - 1)), 0, height - 1
            ).astype(np.int64)
            channels = {band: data[index, y, x] for index, band in enumerate(bands)}
            red = channels.get(160, np.zeros_like(gal_lon, dtype=np.float32))
            green = channels.get(140, red)
            blue = channels.get(90, green)
            rgb = render_molecular_cloud_overlay._apply_akari_two_band_mapping(
                channels, np.zeros_like(gal_lon, dtype=np.float32)
            )
            if render_molecular_cloud_overlay.MOLECULAR_CLOUD_PALETTE not in {
                "akari-two-band",
                "akari-two-band-color-adjusted",
            }:
                rgb = np.column_stack((red, green, blue))

        rgb = np.power(
            np.clip(rgb, 0.0, 1.0),
            1.0 if not bands else MOLECULAR_CLOUD_GAMMA,
        )
        rgb = render_molecular_cloud_overlay._apply_molecular_cloud_value_knee(rgb)
        if (
            bands
            and render_molecular_cloud_overlay.MOLECULAR_CLOUD_PALETTE
            == "akari-two-band-color-adjusted"
        ):
            rgb *= render_molecular_cloud_overlay._AKARI_TWO_BAND_COLOR_SCALE

        if ignore_sun_fade or sun_alt_deg is None:
            night_amount = 1.0
        else:
            night_amount = 1.0 - render_sky_disc._smoothstep(
                render_molecular_cloud_overlay.MOLECULAR_CLOUD_FULL_SUN_ALT_DEG,
                render_molecular_cloud_overlay.MOLECULAR_CLOUD_MAX_SUN_ALT_DEG,
                float(sun_alt_deg),
            )
        alpha = float(np.clip(opacity, 0.0, 1.0)) * night_amount
        overlay = np.zeros((grid.low_h, grid.low_w, 4), dtype=np.uint8)
        overlay[..., :3][grid.inside] = np.clip(
            np.round(rgb * alpha * float(ALPHA_CHANNEL_MAX)), 0, ALPHA_CHANNEL_MAX
        ).astype(np.uint8)
        overlay[..., 3][grid.inside] = ALPHA_CHANNEL_MAX
        return np_rgba_to_qimage(overlay).convertToFormat(
            QImage.Format.Format_ARGB32_Premultiplied
        )


class TimelapseGroundForegroundCache:
    """Adaptive terrain/building/road foreground cache with automatic fixed fallback."""

    def __init__(self, config: TimelapsePreviewConfig = DEFAULT_TIMELAPSE_CONFIG) -> None:
        self.config = config
        self._last_size_key: tuple[object, ...] | None = None
        self._last_sun_alt_deg: float | None = None
        self._last_activity: float | None = None
        self._cached_image: QImage | None = None
        self._slow_strikes: int = 0
        self.locked_fixed: bool = False

    def _needs_refresh(
        self,
        *,
        size_key: tuple[object, ...],
        sun_alt_deg: float | None,
        activity_factor: float,
    ) -> bool:
        if self._cached_image is None or self._last_size_key != size_key:
            return True
        if self.locked_fixed:
            return False
        if sun_alt_deg is not None and self._last_sun_alt_deg is not None:
            if abs(float(sun_alt_deg) - float(self._last_sun_alt_deg)) >= float(
                self.config.ground_sun_alt_step_deg
            ):
                return True
        elif sun_alt_deg != self._last_sun_alt_deg:
            return True
        if self._last_activity is not None:
            if abs(float(activity_factor) - float(self._last_activity)) >= float(
                self.config.ground_activity_step
            ):
                return True
        return False

    def render(
        self,
        *,
        frame: FrameContext,
        scene: RenderSceneData,
        style: RenderStyle,
        hud: RenderHudState,
    ) -> QImage:
        win_w = max(1, int(frame.viewport_rect.width()))
        win_h = max(1, int(frame.viewport_rect.height()))
        size_key = (
            win_w,
            win_h,
            frame.geometry.center,
            frame.geometry.radius,
            frame.viewer.view_center,
            bool(style.inverted_city_enabled),
            bool(shared_pipeline._simplified_view_active(hud)),
        )
        sun_alt_deg = shared_pipeline._sun_alt_deg(scene.celestial_data)
        activity_factor = shared_pipeline.scene_post_solar_midnight_activity_factor(
            scene, frame.viewer
        )
        if not self._needs_refresh(
            size_key=size_key,
            sun_alt_deg=sun_alt_deg,
            activity_factor=activity_factor,
        ):
            assert self._cached_image is not None
            return self._cached_image

        t0 = time.perf_counter()
        image = QImage(win_w, win_h, QImage.Format.Format_ARGB32_Premultiplied)
        image.fill(Qt.GlobalColor.transparent)
        painter = QPainter(image)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform, True)
        try:
            zstarview_pipeline.render_terrain_foreground_into_painter(
                painter,
                frame=frame,
                scene=scene,
                style=style,
                hud=hud,
                draw_urban_outlines=True,
            )
        finally:
            painter.end()
        elapsed_ms = (time.perf_counter() - t0) * 1000.0
        if elapsed_ms > float(self.config.ground_budget_ms):
            self._slow_strikes += 1
            if self._slow_strikes >= int(self.config.ground_slow_strikes_limit):
                self.locked_fixed = True
        else:
            self._slow_strikes = 0

        self._last_size_key = size_key
        self._last_sun_alt_deg = sun_alt_deg
        self._last_activity = activity_factor
        self._cached_image = image
        return image


class TimelapseRenderState:
    """Dedicated per-session render caches isolated from normal window caches."""

    def __init__(self, config: TimelapsePreviewConfig = DEFAULT_TIMELAPSE_CONFIG) -> None:
        self.config = config
        self.compositor = SkyCompositorCache()
        self.sky_disc_cache = TimelapseSkyDiscCache(config=config)
        self.diffuse_sky_cache = TimelapseDiffuseSkyCache(config=config)
        self.ground_cache = TimelapseGroundForegroundCache(config=config)
        self._frame_image: QImage | None = None
        self._static_bg_key: tuple[object, ...] | None = None
        self._static_bg_image: QImage | None = None
        self._sky_base_key: tuple[object, ...] | None = None
        self._sky_base_image: QImage | None = None
        self._guides_key: tuple[object, ...] | None = None
        self._guides_image: QImage | None = None
        self._terrain_clip_key: tuple[object, ...] | None = None
        self._terrain_clip_path: QPainterPath | None = None
        self._star_trail_cache_key: tuple[object, ...] | None = None
        self._star_trail_cache_elapsed: float = -1.0
        self._star_trail_cache_image: QImage | None = None
        self._star_trail_cache_alt: np.ndarray | None = None
        self._star_trail_cache_az: np.ndarray | None = None

    def ensure_frame_image(self, width: int, height: int) -> QImage:
        w = max(1, int(width))
        h = max(1, int(height))
        if (
            self._frame_image is None
            or self._frame_image.width() != w
            or self._frame_image.height() != h
        ):
            self._frame_image = QImage(
                w, h, QImage.Format.Format_ARGB32_Premultiplied
            )
        self._frame_image.fill(Qt.GlobalColor.transparent)
        return self._frame_image

    def get_or_build_static_background(
        self,
        *,
        frame: FrameContext,
        style: RenderStyle,
        landscape_mode: bool,
    ) -> QImage:
        win_w = max(1, int(frame.viewport_rect.width()))
        win_h = max(1, int(frame.viewport_rect.height()))
        key = (
            win_w,
            win_h,
            frame.geometry.center,
            frame.geometry.radius,
            frame.viewer.view_center,
            landscape_mode,
            str(style.visual_preset),
            bool(style.show_custom_window_frame),
            bool(style.show_background_gradient),
            str(style.sky_disc_altaz_rings),
        )
        if self._static_bg_image is not None and self._static_bg_key == key:
            return self._static_bg_image
        image = QImage(win_w, win_h, QImage.Format.Format_ARGB32_Premultiplied)
        image.fill(Qt.GlobalColor.transparent)
        painter = QPainter(image)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        try:
            zstarview_pipeline._draw_background_layer(
                painter,
                geometry=frame.geometry,
                viewport_rect=frame.viewport_rect,
                viewer=frame.viewer,
                style=style,
                landscape_mode=landscape_mode,
                draw_menu_button=True,
            )
        finally:
            painter.end()
        self._static_bg_key = key
        self._static_bg_image = image
        return image

    def get_or_build_guides_layer(
        self,
        *,
        frame: FrameContext,
        scene: RenderSceneData,
        style: RenderStyle,
        hud: RenderHudState,
    ) -> QImage:
        win_w = max(1, int(frame.viewport_rect.width()))
        win_h = max(1, int(frame.viewport_rect.height()))
        key = (
            win_w,
            win_h,
            frame.geometry.center,
            frame.geometry.radius,
            frame.viewer.view_center,
            bool(style.show_guidelines),
            bool(shared_pipeline._landscape_mode(hud)),
            str(style.sky_disc_altaz_rings),
            str(style.visual_preset),
        )
        if self._guides_image is not None and self._guides_key == key:
            return self._guides_image
        image = QImage(win_w, win_h, QImage.Format.Format_ARGB32_Premultiplied)
        image.fill(Qt.GlobalColor.transparent)
        painter = QPainter(image)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        try:
            zstarview_pipeline._draw_guide_layer(
                painter,
                frame=frame,
                style=style,
                hud=hud,
                draw_direction_labels=True,
            )
            if style.show_guidelines:
                shared_pipeline.render_guides.draw_sky_reference_lines(
                    painter,
                    frame.geometry,
                    frame.viewer,
                    scene.celestial_data,
                    theme=style.theme,
                )
        finally:
            painter.end()
        self._guides_key = key
        self._guides_image = image
        return image

    def get_or_build_sky_base(
        self,
        *,
        frame: FrameContext,
        scene: RenderSceneData,
        style: RenderStyle,
        simplified_view_active: bool,
        landscape_mode: bool,
        sun_altaz: tuple[float, float] | None,
        effective_night_light_opacity: float,
    ) -> QImage:
        win_w = max(1, int(frame.viewport_rect.width()))
        win_h = max(1, int(frame.viewport_rect.height()))
        sky_img_id = id(scene.sky_disc_image) if scene.sky_disc_image is not None else 0
        quantized_sun_alt = (
            None
            if sun_altaz is None
            else round(
                float(sun_altaz[0]) / max(0.25, float(self.config.sky_disc_sun_alt_step_deg))
            )
        )
        quantized_nl = round(float(effective_night_light_opacity), 3)
        key = (
            win_w,
            win_h,
            frame.geometry.center,
            frame.geometry.radius,
            sky_img_id,
            quantized_sun_alt,
            quantized_nl,
            simplified_view_active,
            landscape_mode,
        )
        if self._sky_base_image is not None and self._sky_base_key == key:
            return self._sky_base_image
        image = QImage(win_w, win_h, QImage.Format.Format_ARGB32_Premultiplied)
        image.fill(Qt.GlobalColor.transparent)
        painter = QPainter(image)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform, True)
        try:
            self.compositor.draw(
                painter,
                frame.geometry,
                scene.sky_disc_image,
                viewer_data=frame.viewer,
                show_guidelines=style.show_guidelines and not landscape_mode,
                terrain_profile_altaz=(
                    scene.terrain_horizon_profile
                    if style.terrain_horizon_opacity > 0.0
                    else None
                ),
                terrain_profile_distances_m=(
                    scene.terrain_horizon_profile_distances_m
                    if style.terrain_horizon_opacity > 0.0
                    else None
                ),
                terrain_secondary_ridges_altaz_layers=(
                    scene.terrain_secondary_ridges_altaz_layers
                    if style.terrain_horizon_opacity > 0.0
                    else None
                ),
                terrain_secondary_ridges_distances_m_layers=(
                    scene.terrain_secondary_ridges_distances_m_layers
                    if style.terrain_horizon_opacity > 0.0
                    else None
                ),
                night_light_glow_profile=(
                    None if simplified_view_active else scene.night_light_glow_profile
                ),
                earth_guide_opacity=(
                    0.0 if simplified_view_active else float(style.earth_guide_opacity)
                ),
                earth_guide_visibility_boost=style.earth_guide_visibility_boost,
                night_light_opacity=effective_night_light_opacity,
                ridge_glow_opacity=(
                    0.0 if simplified_view_active else float(style.ridge_glow_opacity)
                ),
                sun_altaz=sun_altaz,
                molecular_cloud_overlay=None,
                ground_reset_rgba=shared_pipeline._ground_reset_rgba_for_theme(
                    style.theme
                ),
                theme=style.theme,
                fast_mode=True,
                draw_sky_disc=scene.sky_disc_image is not None,
                sky_disc_altaz_rings=(
                    "off" if landscape_mode else str(style.sky_disc_altaz_rings)
                ),
            )
        finally:
            painter.end()
        self._sky_base_key = key
        self._sky_base_image = image
        return image

    def get_or_build_star_trails_layer(
        self,
        *,
        session: TimelapsePreviewSession,
        frame: FrameContext,
        line_width_scale: float,
        opacity_scale: float,
    ) -> tuple[QImage, np.ndarray | None, np.ndarray | None]:
        """Cache full star-trail history and refresh periodically; callers draw leading tip."""
        win_w = max(1, int(frame.viewport_rect.width()))
        win_h = max(1, int(frame.viewport_rect.height()))
        geom_key = (
            win_w,
            win_h,
            frame.geometry.center,
            frame.geometry.radius,
            frame.viewer.view_center,
            round(float(line_width_scale), 3),
            round(float(opacity_scale), 3),
        )
        now_t = float(session.elapsed_virtual_seconds)
        step_s = max(1.0, float(self.config.star_trail_cache_step_seconds))
        if (
            self._star_trail_cache_image is not None
            and self._star_trail_cache_key == geom_key
            and self._star_trail_cache_elapsed >= 0.0
            and (now_t - self._star_trail_cache_elapsed) < step_s
        ):
            return (
                self._star_trail_cache_image,
                self._star_trail_cache_alt,
                self._star_trail_cache_az,
            )

        image = QImage(win_w, win_h, QImage.Format.Format_ARGB32_Premultiplied)
        image.fill(Qt.GlobalColor.transparent)
        painter = QPainter(image)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        try:
            draw_star_trails(
                painter,
                session=session,
                viewer=frame.viewer,
                geometry=frame.geometry,
                line_width_scale=line_width_scale,
                opacity_scale=opacity_scale,
            )
        finally:
            painter.end()
        trail_alt, trail_az = session.current_trail_star_altaz
        self._star_trail_cache_key = geom_key
        self._star_trail_cache_elapsed = now_t
        self._star_trail_cache_image = image
        self._star_trail_cache_alt = trail_alt.copy()
        self._star_trail_cache_az = trail_az.copy()
        return image, self._star_trail_cache_alt, self._star_trail_cache_az


def build_timelapse_render_inputs(
    *,
    session: TimelapsePreviewSession,
    base_frame: FrameContext,
    base_scene: RenderSceneData,
    base_style: RenderStyle,
    base_hud: RenderHudState,
    render_state: TimelapseRenderState,
) -> tuple[FrameContext, RenderSceneData, RenderStyle, RenderHudState, list[PlanetBody]]:
    """Build timelapse-scoped FrameContext/Scene/Style/Hud without touching normal state."""
    current_time = session.current_time
    current_planets = session.current_planets(
        view_center=base_frame.viewer.view_center,
        content_fov_deg=float(base_frame.viewer.content_fov_deg),
    )
    tl_celestial = CelestialData(
        time=current_time,
        planets=current_planets,
        stars=session.current_stars,
        deep_sky_objects=base_scene.celestial_data.deep_sky_objects,
        celestial_equator_points=base_scene.celestial_data.celestial_equator_points,
        ecliptic_points=base_scene.celestial_data.ecliptic_points,
        horizon_points=base_scene.celestial_data.horizon_points,
        star_catalog_meta=base_scene.celestial_data.star_catalog_meta,
        star_time=current_time,
    )

    tl_frame = replace(base_frame, time_obj=current_time)

    sun_altaz = shared_pipeline._sun_altaz(tl_celestial)
    aod = bundled_aod550_or_default(
        float(tl_frame.viewer.location[0]),
        float(tl_frame.viewer.location[1]),
        int(current_time.datetime.month),
    )
    win_w = max(1, int(tl_frame.viewport_rect.width()))
    win_h = max(1, int(tl_frame.viewport_rect.height()))
    sky_disc_image = render_state.sky_disc_cache.render(
        full_w=win_w,
        full_h=win_h,
        geometry=tl_frame.geometry,
        viewer=tl_frame.viewer,
        sun_altaz=sun_altaz,
        sky_disc_alpha=float(base_style.sky_disc_alpha),
        aerosol_optical_depth=aod,
    )

    # Local moon rendering only; never trigger external image fetches in timelapse.
    effective_moon_style = (
        MOON_LOCAL_FALLBACK_STYLE
        if str(base_style.moon_style) == MOON_EXTERNAL_IMAGE_STYLE
        else str(base_style.moon_style)
    )
    tl_style = replace(
        base_style,
        show_dso=False,
        show_asterisms=False,
        asterism_opacity=0.0,
        cloud_disc_alpha=0.0,
        clouds_in_front_of_stars=False,
        satellite_opacity=0.0,
        aircraft_opacity=0.0,
        meteor_opacity=0.0,
        precipitation_opacity=0.0,
        tropical_cyclone_opacity=0.0,
        show_tropical_cyclone_overlay=False,
        moon_style=effective_moon_style,
        sky_disc_alpha=(
            0.0
            if render_state.sky_disc_cache.fallback_black
            else float(base_style.sky_disc_alpha)
        ),
    )

    tl_scene = replace(
        base_scene,
        celestial_data=tl_celestial,
        sky_disc_image=sky_disc_image,
        cloud_voxel_image=None,
        satellite_records_by_group=None,
        aircraft_snapshots=None,
        meteor_trails=None,
        precipitation_columns=None,
        tropical_cyclone_snapshots=None,
        dynamic_planets=current_planets,
    )

    tl_hud = replace(
        base_hud,
        mouse_pos=None,
        viewport_interaction_mode=False,
        viewport_interaction_stars=None,
        landscape_annotation_opacity=(
            LANDSCAPE_TIMELAPSE_ANNOTATION_OPACITY
            if shared_pipeline._landscape_mode(base_hud)
            else base_hud.landscape_annotation_opacity
        ),
        time_suffix=session.format_elapsed_badge(),
    )

    return tl_frame, tl_scene, tl_style, tl_hud, current_planets


def render_timelapse_scene_into_painter(
    painter: QPainter,
    *,
    session: TimelapsePreviewSession,
    frame: FrameContext,
    scene: RenderSceneData,
    style: RenderStyle,
    hud: RenderHudState,
    render_state: TimelapseRenderState,
    label_candidates: list[dict[str, Any]],
) -> None:
    """Render one complete timelapse preview base+bodies+trails frame."""
    simplified_view_active = shared_pipeline._simplified_view_active(hud)
    landscape_mode = shared_pipeline._landscape_mode(hud)
    win_w = max(1, int(frame.viewport_rect.width()))
    win_h = max(1, int(frame.viewport_rect.height()))
    line_width_scale = shared_pipeline.compute_star_render_upscale_factor(
        frame.geometry.radius * 2,
        style.star_render_expected_width,
    )

    # 1. Cached static background and custom frameless border
    zstarview_pipeline._clear_background_layer(painter, frame.viewport_rect)
    static_bg = render_state.get_or_build_static_background(
        frame=frame,
        style=style,
        landscape_mode=landscape_mode,
    )
    painter.drawImage(0, 0, static_bg)

    # 2. Cached sky disc + Earth guide + night lights (rebuilt only when sun moves enough)
    sun_altaz = shared_pipeline._sun_altaz(scene.celestial_data)
    sun_alt_deg = shared_pipeline._sun_alt_deg(scene.celestial_data)
    solar_night_light_factor = (
        1.0
        if sun_alt_deg is None
        else zstarview_pipeline.night_light_strength_factor(float(sun_alt_deg))
    )
    target_night_light_factor = shared_pipeline.scene_night_light_opacity_factor(
        scene, frame.viewer
    )
    pre_solar_night_light_factor = (
        target_night_light_factor / solar_night_light_factor
        if solar_night_light_factor > 0.0
        else 0.0
    )
    effective_night_light_opacity = (
        0.0
        if simplified_view_active
        else float(style.night_light_opacity) * pre_solar_night_light_factor
    )
    sky_base_img = render_state.get_or_build_sky_base(
        frame=frame,
        scene=scene,
        style=style,
        simplified_view_active=simplified_view_active,
        landscape_mode=landscape_mode,
        sun_altaz=sun_altaz,
        effective_night_light_opacity=effective_night_light_opacity,
    )
    painter.drawImage(0, 0, sky_base_img)

    # 3. Rotating Diffuse sky (Gaia / AKARI) via lightweight low-res Plus blit
    effective_diffuse_sky_opacity = shared_pipeline.scene_diffuse_sky_opacity_factor(
        scene,
        frame.viewer,
        base_opacity=float(style.akari_ir_bands_opacity),
        artificial_lights_enabled=zstarview_pipeline._artificial_light_attenuation_enabled(
            scene,
            style,
            simplified_view_active=simplified_view_active,
        ),
    )
    if render_state.sky_disc_cache.fallback_black:
        effective_diffuse_sky_opacity = float(style.akari_ir_bands_opacity)

    diffuse_qimage = (
        None
        if simplified_view_active
        else render_state.diffuse_sky_cache.render_qimage(
            full_w=win_w,
            full_h=win_h,
            geometry=frame.geometry,
            projection=ViewProjection(
                view_center=frame.viewer.view_center,
                edge_fov_deg=float(frame.viewer.edge_fov_deg),
                content_fov_deg=float(frame.viewer.content_fov_deg),
            ),
            icrs_to_altaz=session.current_icrs_to_altaz,
            sun_alt_deg=sun_alt_deg,
            source=str(style.diffuse_sky_source),
            opacity=effective_diffuse_sky_opacity,
            ignore_sun_fade=render_state.sky_disc_cache.fallback_black,
        )
    )
    if diffuse_qimage is not None:
        painter.save()
        painter.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform, True)
        painter.setCompositionMode(QPainter.CompositionMode.CompositionMode_Plus)
        painter.drawImage(frame.viewport_rect, diffuse_qimage)
        painter.restore()

    # 4. Time-of-day corner marker
    if sun_altaz is not None and frame.time_obj is not None:
        aod = bundled_aod550_or_default(
            float(frame.viewer.location[0]),
            float(frame.viewer.location[1]),
            int(frame.time_obj.datetime.month),
        )
        render_time_of_day_marker.draw_time_of_day_marker(
            painter,
            frame.viewport_rect,
            bottom_left=(
                hud.time_of_day_marker_bottom_left
                if hud.time_of_day_marker_bottom_left is not None
                else not hud.overlay_info_bottom_left
            ),
            tint_rgba=render_sky_disc.sky_color_near_solar_horizon(
                sun_altaz,
                alpha=1.0,
                exposure=1.0,
                observer_height_m=float(frame.viewer.observer_height_m),
                aerosol_optical_depth=aod,
                max_alt_deg=TIME_OF_DAY_MARKER_MAX_ALT_DEG,
                sample_count=TIME_OF_DAY_MARKER_SAMPLE_COUNT,
            ),
        )

    # 5. Cached guides (horizon, celestial equator, directions, poles; no asterisms/DSO)
    guides_img = render_state.get_or_build_guides_layer(
        frame=frame,
        scene=scene,
        style=style,
        hud=hud,
    )
    painter.drawImage(0, 0, guides_img)

    # 6. Adaptive ground foreground (terrain ridges, water, roads, urban outlines; no precipitation)
    ground_image = render_state.ground_cache.render(
        frame=frame,
        scene=scene,
        style=style,
        hud=hud,
    )
    painter.drawImage(0, 0, ground_image)

    # 7. Celestial trails (stars + solar system) clipped to content FOV disc
    painter.save()
    shared_pipeline._set_star_disc_clip(
        painter,
        frame.geometry,
        edge_fov_deg=float(frame.viewer.edge_fov_deg),
        content_fov_deg=float(frame.viewer.content_fov_deg),
    )
    try:
        trail_opacity_scale = (
            SIMPLIFIED_STAR_TRAIL_ALPHA_SCALE if simplified_view_active else 1.0
        )
        star_trails_img, cached_alt, cached_az = (
            render_state.get_or_build_star_trails_layer(
                session=session,
                frame=frame,
                line_width_scale=line_width_scale,
                opacity_scale=trail_opacity_scale,
            )
        )
        painter.drawImage(0, 0, star_trails_img)
        if cached_alt is not None and cached_az is not None:
            draw_star_trail_head_segments(
                painter,
                session=session,
                viewer=frame.viewer,
                geometry=frame.geometry,
                from_alt_deg=cached_alt,
                from_az_deg=cached_az,
                line_width_scale=line_width_scale,
                opacity_scale=trail_opacity_scale,
            )
        draw_planet_trails(
            painter,
            session=session,
            viewer=frame.viewer,
            geometry=frame.geometry,
            line_width_scale=line_width_scale,
            opacity_scale=1.0,
        )
    finally:
        painter.restore()

    # 8. Bright star bodies at t_now (fast direct vector pass, no PSF raster)
    painter.save()
    shared_pipeline._set_star_disc_clip(
        painter,
        frame.geometry,
        edge_fov_deg=float(frame.viewer.edge_fov_deg),
        content_fov_deg=float(frame.viewer.content_fov_deg),
    )
    try:
        draw_timelapse_star_bodies(
            painter,
            session=session,
            celestial_data=scene.celestial_data,
            viewer=frame.viewer,
            geometry=frame.geometry,
            style=style,
            line_width_scale=line_width_scale,
        )
    finally:
        painter.restore()

    # 9. Solar-system bodies and moving labels at t_now
    shared_pipeline._draw_planet_layer(
        painter,
        geometry=frame.geometry,
        scene=scene,
        viewer=frame.viewer,
        style=style,
        outline_bright_bodies=str(style.bright_bodies_mode) == "outline",
        dark_contrast_enabled=float(style.sky_disc_alpha) > 0.0,
        label_candidates=label_candidates,
        draw_labels=True,
        external_moon_image=None,
    )
