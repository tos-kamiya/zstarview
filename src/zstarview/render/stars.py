import hashlib
import logging
import math
import threading
from dataclasses import dataclass
from typing import Any, cast

import numpy as np
from PySide6.QtCore import QPoint, QPointF, Qt
from PySide6.QtGui import (
    QColor,
    QImage,
    QPainter,
    QPen,
)

from .._numba_kernels import (
    add_star_2x2_numba,
    add_star_points_numba,
    add_star_rects_numba,
    mark_star_rect_numba,
    star_canvas_to_rgba_numba,
)
from ..asterisms import ASTERISM_REQUIRED_SOURCE_IDS
from ..astro import (
    altaz_to_normalized_xy,
    is_in_fov,
    resolve_star_names,
    resolve_star_source_ids,
)
from ..types import (
    CelestialData,
    CelestialObject,
    ScreenGeometry,
    StarsTable,
    ViewerData,
)
from .geometry import (
    _altaz_to_normalized_xy_vectorized,
    _normalized_to_screen_xy_vectorized,
    normalized_to_screen_xy,
)
from .photometry import bv_to_rgb_vectorized

logger = logging.getLogger(__name__)


@dataclass
class StarRenderCache:
    """Renderer-owned cache for the most recently generated star image."""

    entry: tuple[tuple, QImage] | None = None

    def invalidate(self) -> None:
        self.entry = None


_MAG2_TO_MAG1_SIZE_SCALE = 10.0 ** 0.12
STAR_DIAMOND_OVERLAY_GAIN = 0.85
STAR_OUTLINE_DIAMOND_GAIN = 1.25
STAR_DIAMOND_OVERLAY_SCALE = 0.72
STAR_OUTLINE_DIAMOND_SCALE = 1.0
_DIAMOND_OVERLAY_GAIN = STAR_DIAMOND_OVERLAY_GAIN
_OUTLINE_DIAMOND_GAIN = STAR_OUTLINE_DIAMOND_GAIN
_DIAMOND_OVERLAY_SCALE = STAR_DIAMOND_OVERLAY_SCALE
_OUTLINE_DIAMOND_SCALE = STAR_OUTLINE_DIAMOND_SCALE
_SCENIC_DARK_UNDERLAY_ALPHA = 85
_SCENIC_DARK_UNDERLAY_WIDTH = 1.0


def draw_twinkle_overlay(
    painter: QPainter,
    geometry: ScreenGeometry,
    celestial_data: CelestialData,
    viewer_data: ViewerData,
    star_base_radius: float,
    *,
    twinkle_targets: tuple[tuple[int, float], ...],
    screen_positions: np.ndarray | None = None,
) -> None:
    """Draw transient dark masks for selected source rows."""
    if not twinkle_targets:
        return
    stars = celestial_data.stars
    rows = np.asarray([row for row, _alpha in twinkle_targets], dtype=np.intp)
    alphas = np.asarray([alpha for _row, alpha in twinkle_targets], dtype=float)
    positions = None
    if screen_positions is not None:
        positions = np.asarray(screen_positions, dtype=float)
        if len(positions) != len(rows):
            raise ValueError("screen_positions must match twinkle_targets")
    valid = (
        (rows >= 0)
        & (rows < stars["alt"].size)
        & np.isfinite(alphas)
        & (alphas > 0.0)
    )
    if not np.any(valid):
        return
    rows = rows[valid]
    alphas = np.clip(alphas[valid], 0.0, 1.0)
    if positions is None:
        nx, ny = _altaz_to_normalized_xy_vectorized(
            stars["alt"][rows], stars["az"][rows], viewer_data.view_center,
            edge_fov_deg=float(viewer_data.edge_fov_deg),
        )
        x, y = _normalized_to_screen_xy_vectorized(nx, ny, geometry)
    else:
        positions = positions[valid]
        x, y = positions[:, 0], positions[:, 1]
    size_float = (
        float(star_base_radius)
        * _MAG2_TO_MAG1_SIZE_SCALE
        * stars["size_factor"][rows]
    )
    painter.setPen(Qt.PenStyle.NoPen)
    for cx, cy, size, alpha in zip(x, y, size_float, alphas, strict=True):
        radius = max(0.5, 0.5 * float(round(max(1.0, size))))
        painter.setBrush(QColor(0, 0, 0, int(round(255.0 * float(alpha)))))
        painter.drawEllipse(QPointF(float(cx), float(cy)), radius, radius)


def _content_fov_deg_from_viewer(viewer_data: ViewerData) -> float:
    return float(viewer_data.content_fov_deg)


def _array_hash(arr: np.ndarray) -> str:
    if arr.size == 0:
        return "empty"
    return hashlib.md5(arr.tobytes()).hexdigest()


class _ArrayIdentity:
    """Cache-key element that matches only the very same array object.

    It keeps a strong reference, so the compared object cannot be freed and
    its id reused while the cache entry is alive.
    """

    __slots__ = ("array",)

    def __init__(self, array: np.ndarray) -> None:
        self.array = array

    def __eq__(self, other: object) -> bool:
        return isinstance(other, _ArrayIdentity) and other.array is self.array

    def __hash__(self) -> int:
        return id(self.array)


def _array_cache_token(arr: np.ndarray) -> object:
    """Return an identity token for frozen arrays, else a content hash.

    Star tables from `calculate_visible_stars` are frozen snapshots: read-only
    arrays that own their data.  Producers must not re-enable writing, so the
    object identity is enough to detect a change.  Any other array (writable,
    or a view whose base may change) keeps the content hash.
    """
    if not arr.flags.writeable and arr.base is None:
        return _ArrayIdentity(arr)
    return _array_hash(arr)


def _add_rgb_pixel(arr: np.ndarray, x: int, y: int, color: np.ndarray) -> None:
    if x < 0 or y < 0:
        return
    h, w, _ = arr.shape
    if x >= w or y >= h:
        return
    arr[y, x, :] += color


def _draw_rgb_line(
    arr: np.ndarray,
    x0: float,
    y0: float,
    x1: float,
    y1: float,
    color: np.ndarray,
) -> None:
    x0_i = int(round(x0))
    y0_i = int(round(y0))
    x1_i = int(round(x1))
    y1_i = int(round(y1))

    dx = abs(x1_i - x0_i)
    dy = abs(y1_i - y0_i)
    sx = 1 if x0_i < x1_i else -1
    sy = 1 if y0_i < y1_i else -1
    err = dx - dy

    x = x0_i
    y = y0_i
    while True:
        _add_rgb_pixel(arr, x, y, color)
        if x == x1_i and y == y1_i:
            break
        e2 = 2 * err
        if e2 > -dy:
            err -= dy
            x += sx
        if e2 < dx:
            err += dx
            y += sy


def _draw_diamond_outline_rgb(
    arr: np.ndarray,
    cx: float,
    cy: float,
    half_diag: float,
    color: np.ndarray,
) -> None:
    if half_diag <= 0.0:
        return
    top = (cx, cy - half_diag)
    right = (cx + half_diag, cy)
    bottom = (cx, cy + half_diag)
    left = (cx - half_diag, cy)
    _draw_rgb_line(arr, *top, *right, color)
    _draw_rgb_line(arr, *right, *bottom, color)
    _draw_rgb_line(arr, *bottom, *left, color)
    _draw_rgb_line(arr, *left, *top, color)


def _draw_rect_outline_rgb(
    arr: np.ndarray,
    x0: int,
    y0: int,
    x1: int,
    y1: int,
    color: np.ndarray,
    thickness: int = 1,
) -> None:
    if x1 <= x0 or y1 <= y0:
        return
    t = max(1, int(thickness))
    x1_i = min(x1, x0 + t)
    y1_i = min(y1, y0 + t)
    x0_i = max(x0, x1 - t)
    y0_i = max(y0, y1 - t)
    arr[y0:y1_i, x0:x1, :] += color
    if y0_i > y0:
        arr[y0_i:y1, x0:x1, :] += color
    if x1_i > x0:
        arr[y0:y1, x0:x1_i, :] += color
    if x0_i > x0:
        arr[y0:y1, x0_i:x1, :] += color


def _draw_rect_outline_batch_rgb(
    arr: np.ndarray,
    x0: np.ndarray,
    y0: np.ndarray,
    size_px: int,
    colors: np.ndarray,
    width_px: int,
    thickness: int = 1,
) -> None:
    """Draw same-sized rectangular outlines in batches for better performance."""
    if x0.size == 0:
        return
    if size_px <= 0:
        return

    flat = arr.reshape(-1, 3)
    t = max(1, int(thickness))
    band = min(size_px, t)
    x_offsets = np.arange(size_px, dtype=int)
    color_rows = np.repeat(colors, band * size_px, axis=0)

    x_band = np.repeat(x0, band)
    top_rows = np.repeat(y0, band) + np.tile(np.arange(band, dtype=int), x0.size)
    top_idx = (top_rows[:, None] * width_px + x_band[:, None] + x_offsets[None, :]).reshape(-1)
    np.add.at(flat, top_idx, color_rows)

    bottom_y0 = y0 + size_px - band
    bottom_rows = np.repeat(bottom_y0, band) + np.tile(np.arange(band, dtype=int), x0.size)
    bottom_idx = (bottom_rows[:, None] * width_px + x_band[:, None] + x_offsets[None, :]).reshape(-1)
    np.add.at(flat, bottom_idx, color_rows)

    if size_px <= band * 2:
        return

    inner_y_offsets = np.arange(band, size_px - band, dtype=int)
    side_colors = np.repeat(colors, inner_y_offsets.size, axis=0)

    y_band = np.repeat(y0, inner_y_offsets.size) + np.tile(inner_y_offsets, x0.size)
    left_idx = (y_band * width_px + np.repeat(x0, inner_y_offsets.size)).reshape(-1)
    right_x = x0 + size_px - 1
    right_idx = (y_band * width_px + np.repeat(right_x, inner_y_offsets.size)).reshape(-1)
    np.add.at(flat, left_idx, side_colors)
    np.add.at(flat, right_idx, side_colors)


def _star_cache_key(
    source_index: np.ndarray,
    alt: np.ndarray,
    az: np.ndarray,
    vmag: np.ndarray,
    bv: np.ndarray,
    size_factor: np.ndarray,
    color_factor_base: np.ndarray,
    celestial_time_value: float,
    view_center: tuple[float, float],
    edge_fov_deg: float,
    geometry: ScreenGeometry,
    viewport_size: tuple[int, int],
    star_base_radius: float,
    visibility_boost: float,
    outline_bright_bodies: bool,
    outline_render_scale: float,
    draw_vmag_limit: float | None,
    draw_vmag_min_exclusive: float | None,
    fast_mode: bool,
    twinkle_targets: tuple[tuple[int, float], ...] = (),
) -> tuple:
    return (
        _array_cache_token(source_index),
        _array_cache_token(alt),
        _array_cache_token(az),
        _array_cache_token(vmag),
        _array_cache_token(bv),
        _array_cache_token(size_factor),
        _array_cache_token(color_factor_base),
        float(celestial_time_value),
        view_center[0],
        view_center[1],
        float(edge_fov_deg),
        geometry.center,
        geometry.radius,
        int(viewport_size[0]),
        int(viewport_size[1]),
        float(star_base_radius),
        float(visibility_boost),
        bool(outline_bright_bodies),
        float(outline_render_scale),
        None if draw_vmag_limit is None else float(draw_vmag_limit),
        None if draw_vmag_min_exclusive is None else float(draw_vmag_min_exclusive),
        bool(fast_mode),
        tuple(
            (int(star_index), round(float(alpha), 6))
            for star_index, alpha in twinkle_targets
        ),
    )


def find_highlighted_object(
    celestial_data: CelestialData | None,
    viewer_data: ViewerData,
    mouse_pos: QPoint,
    geometry: ScreenGeometry,
) -> tuple[CelestialObject, QPointF] | None:
    """
    Find the nearest celestial object to the mouse cursor.

    This function searches for the closest star or planet to the given mouse
    position. It performs a vectorized search for stars and a scalar search for
    planets to optimize performance.

    Args:
        celestial_data: A CelestialData object containing information about celestial objects.
        viewer_data: A ViewerData object containing the viewer's location and time.
        mouse_pos: The QPoint representing the current mouse cursor position.
        geometry: A ScreenGeometry object for coordinate transformations.

    Returns:
        A tuple containing the highlighted celestial object (as a dictionary or
        a CelestialObject) and its screen position (QPointF), or None if no
        object is close enough to the cursor.
    """
    min_dist_sq: float = 30**2  # squared pixels
    highlighted_object: tuple[CelestialObject, QPointF] | None = None

    def _has_named_star(name: object) -> bool:
        if name is None:
            return False
        return bool(str(name).strip())

    def _is_asterism_member(source_id: object) -> bool:
        if source_id is None:
            return False
        return str(source_id).strip() in ASTERISM_REQUIRED_SOURCE_IDS

    if not celestial_data:
        return None

    # Handle stars first (vectorized)
    stars = celestial_data.stars
    if stars["alt"].size > 0:
        names = resolve_star_names(stars, celestial_data.star_catalog_meta)
        source_ids = resolve_star_source_ids(stars, celestial_data.star_catalog_meta)
        hover_mask = np.array(
            [_has_named_star(name) or _is_asterism_member(source_id) for name, source_id in zip(names, source_ids)],
            dtype=bool,
        )
        if np.any(hover_mask):
            valid_indices = np.nonzero(hover_mask)[0]
            alt_named = stars["alt"][hover_mask]
            az_named = stars["az"][hover_mask]
            nx, ny = _altaz_to_normalized_xy_vectorized(
                alt_named,
                az_named,
                viewer_data.view_center,
                edge_fov_deg=float(viewer_data.edge_fov_deg),
            )
            x, y = _normalized_to_screen_xy_vectorized(nx, ny, geometry)
            dist_sq = (mouse_pos.x() - x) ** 2 + (mouse_pos.y() - y) ** 2
            closest_idx = np.argmin(dist_sq)
            if dist_sq[closest_idx] < min_dist_sq:
                min_dist_sq = float(dist_sq[closest_idx])
                original_idx = valid_indices[closest_idx]
                # StarsTable values are aligned numpy columns.
                star_columns = cast(dict[str, np.ndarray], stars)
                highlighted_star: dict[str, Any] = {
                    key: val[original_idx] for key, val in star_columns.items()
                }
                highlighted_star["name"] = names[original_idx]
                highlighted_star["source_id"] = source_ids[original_idx]
                highlighted_object = (highlighted_star, QPointF(x[closest_idx], y[closest_idx]))

    content_fov_deg = _content_fov_deg_from_viewer(viewer_data)

    # Handle planets (scalar)
    for body in celestial_data.planets:
        # For planets, allow below-horizon display as long as they are in the current FOV.
        if not is_in_fov(body.alt, body.az, viewer_data.view_center, fov_deg=content_fov_deg):
            continue
        body_nx, body_ny = altaz_to_normalized_xy(
            body.alt,
            body.az,
            viewer_data.view_center,
            edge_fov_deg=float(viewer_data.edge_fov_deg),
        )
        px, py = normalized_to_screen_xy(float(body_nx), float(body_ny), geometry)
        body_dist_sq = (mouse_pos.x() - px) ** 2 + (mouse_pos.y() - py) ** 2
        if body_dist_sq < min_dist_sq:
            min_dist_sq = body_dist_sq
            highlighted_object = (body, QPointF(px, py))  # body is already an object/dataclass

    return highlighted_object


def draw_bright_star_underlay(
    painter: QPainter,
    geometry: ScreenGeometry,
    celestial_data: CelestialData,
    viewer_data: ViewerData,
    star_base_radius: float,
    *,
    outline_bright_bodies: bool = False,
    outline_render_scale: float = 1.0,
    draw_vmag_limit: float = 4.0,
    screen_positions: np.ndarray | None = None,
) -> None:
    """Draw the local dark backing for bright stars before their colored bodies."""
    stars = celestial_data.stars
    vmag_values = np.asarray(stars["vmag"], dtype=float)
    mask = vmag_values <= float(draw_vmag_limit)
    if not np.any(mask):
        return

    alt = stars["alt"][mask]
    az = stars["az"][mask]
    vmag = stars["vmag"][mask]
    size_factor = stars["size_factor"][mask]
    nx, ny = _altaz_to_normalized_xy_vectorized(
        alt,
        az,
        viewer_data.view_center,
        edge_fov_deg=float(viewer_data.edge_fov_deg),
    )
    if screen_positions is None:
        x, y = _normalized_to_screen_xy_vectorized(nx, ny, geometry)
    else:
        positions = np.asarray(screen_positions, dtype=float)
        if len(positions) != len(alt):
            raise ValueError("screen_positions must match bright-star rows")
        x, y = positions[:, 0], positions[:, 1]
    size_float = float(star_base_radius) * _MAG2_TO_MAG1_SIZE_SCALE * size_factor
    if outline_bright_bodies:
        size_float *= max(1.0, float(outline_render_scale))
    visible = size_float >= 1.0
    if not np.any(visible):
        return

    x = x[visible]
    y = y[visible]
    vmag = vmag[visible]
    size_float = size_float[visible]
    dark = QColor(0, 0, 0, _SCENIC_DARK_UNDERLAY_ALPHA)
    painter.save()
    painter.setRenderHint(QPainter.RenderHint.Antialiasing, False)
    pen = QPen(dark)
    pen.setWidthF(_SCENIC_DARK_UNDERLAY_WIDTH)
    painter.setPen(pen)
    painter.setBrush(dark)
    for cx, cy, size, magnitude in zip(x, y, size_float, vmag):
        ix = int(round(float(cx)))
        iy = int(round(float(cy)))
        body_size = max(1.0, float(round(size)))
        if magnitude <= 2.0:
            bright_scale = 10.0 ** (0.12 * np.clip(2.0 - float(magnitude), 0.0, 4.0))
            half_diag = max(1.0, 0.5 * body_size * bright_scale)
            points = [
                (ix, int(round(iy - half_diag))),
                (int(round(ix + half_diag)), iy),
                (ix, int(round(iy + half_diag))),
                (int(round(ix - half_diag)), iy),
            ]
            polygon = [QPoint(px, py) for px, py in points]
            painter.setBrush(Qt.BrushStyle.NoBrush)
            painter.drawPolygon(polygon)
        else:
            half = max(1, int(round(body_size / 2.0)))
            painter.setBrush(Qt.BrushStyle.NoBrush)
            painter.drawRect(
                ix - half - 1,
                iy - half - 1,
                int(body_size) + 1,
                int(body_size) + 1,
            )
    painter.restore()


def collect_visible_named_star_labels(
    celestial_data: CelestialData,
    viewer_data: ViewerData,
    geometry: ScreenGeometry,
    star_base_radius: float,
    *,
    outline_bright_bodies: bool = False,
    outline_render_scale: float = 1.0,
    draw_vmag_limit: float | None = None,
    viewport_size: tuple[int, int] | None = None,
) -> list[tuple[str, QPointF, tuple[int, int, int]]]:
    """Return screen positions for named stars that are currently drawn."""
    stars = celestial_data.stars
    if stars["alt"].size == 0:
        return []

    if draw_vmag_limit is not None:
        draw_mask = stars["vmag"] <= float(draw_vmag_limit)
        if not np.any(draw_mask):
            return []
        alt = stars["alt"][draw_mask]
        az = stars["az"][draw_mask]
        size_factor = stars["size_factor"][draw_mask]
        bv = stars["bv"][draw_mask]
    else:
        alt = stars["alt"]
        az = stars["az"]
        size_factor = stars["size_factor"]
        bv = stars["bv"]

    names = np.asarray(resolve_star_names(stars, celestial_data.star_catalog_meta), dtype=object)
    if draw_vmag_limit is not None:
        names = names[draw_mask]

    if names.size == 0:
        return []

    nx, ny = _altaz_to_normalized_xy_vectorized(
        alt,
        az,
        viewer_data.view_center,
        edge_fov_deg=float(viewer_data.edge_fov_deg),
    )
    x, y = _normalized_to_screen_xy_vectorized(nx, ny, geometry)
    bv_clamped = np.nan_to_num(bv, nan=0.45)
    rgb_colors = bv_to_rgb_vectorized(bv_clamped).astype(np.float32)

    max_size = max(12.0, float(max(1.0, star_base_radius)))
    size_float = float(star_base_radius) * _MAG2_TO_MAG1_SIZE_SCALE * size_factor
    if outline_bright_bodies:
        size_float *= float(outline_render_scale)
    size_px = np.clip(np.round(size_float), 1, int(max_size)).astype(int)
    star_colors = rgb_colors

    if viewport_size is None:
        width_px = max(1, int(geometry.center[0] * 2))
        height_px = max(1, int(geometry.center[1] * 2))
    else:
        width_px = max(1, int(viewport_size[0]))
        height_px = max(1, int(viewport_size[1]))
    x0 = np.round(x).astype(int) - (size_px // 2).astype(int)
    y0 = np.round(y).astype(int) - (size_px // 2).astype(int)
    x1 = x0 + size_px
    y1 = y0 + size_px
    x0_clamped = np.clip(x0, 0, width_px)
    y0_clamped = np.clip(y0, 0, height_px)
    x1_clamped = np.clip(x1, 0, width_px)
    y1_clamped = np.clip(y1, 0, height_px)
    valid_base = (
        (x1_clamped > x0_clamped)
        & (y1_clamped > y0_clamped)
        & (size_px > 0)
    )
    label_mask = valid_base & np.array(
        [bool(str(name).strip()) for name in names],
        dtype=bool,
    )
    if not np.any(label_mask):
        return []

    positions: list[tuple[str, QPointF, tuple[int, int, int]]] = []
    label_indices = np.nonzero(label_mask)[0]
    for idx in label_indices:
        clipped_color = np.clip(np.round(star_colors[idx]), 0, 255)
        color = (
            int(clipped_color[0]),
            int(clipped_color[1]),
            int(clipped_color[2]),
        )
        positions.append(
            (str(names[idx]).strip(), QPointF(float(x[idx]), float(y[idx])), color)
        )
    return positions

@dataclass(frozen=True)
class _StarStyleArrays:
    """Position-independent per-star draw inputs for one star table and style."""

    draw_mask: np.ndarray | None
    source_index: np.ndarray
    vmag: np.ndarray
    size_px: np.ndarray
    star_colors: np.ndarray


@dataclass(frozen=True)
class _StarStyleCacheEntry:
    params: tuple
    inputs: tuple[np.ndarray, ...]
    arrays: _StarStyleArrays


# Faint surface, bright pass, and fast mode each use their own parameters.
_STAR_STYLE_CACHE_SIZE = 3
_star_style_cache: list[_StarStyleCacheEntry] = []
_star_style_cache_lock = threading.Lock()


def _same_star_array(cached: np.ndarray, current: np.ndarray) -> bool:
    if cached is current:
        return True
    if cached.shape != current.shape or cached.dtype != current.dtype:
        return False
    return bool(np.array_equal(cached, current, equal_nan=cached.dtype.kind == "f"))


def _star_style_arrays(
    stars: StarsTable,
    *,
    star_base_radius: float,
    visibility_boost: float,
    outline_bright_bodies: bool,
    outline_render_scale: float,
    draw_vmag_limit: float | None,
    draw_vmag_min_exclusive: float | None,
) -> _StarStyleArrays | None:
    """Return the selection, size, and colour arrays for ``stars``.

    These depend only on catalogue values (index, magnitude, B-V, size and
    colour factors) and display settings, not on star positions, so position
    refreshes that keep the same rows reuse them. Star tables are rebuilt on
    every refresh, so the inputs are compared by content.
    Returns ``None`` when no star passes the magnitude selection.
    """
    params = (
        float(star_base_radius),
        float(visibility_boost),
        bool(outline_bright_bodies),
        float(outline_render_scale),
        None if draw_vmag_limit is None else float(draw_vmag_limit),
        None if draw_vmag_min_exclusive is None else float(draw_vmag_min_exclusive),
    )
    inputs = (
        stars["star_index"],
        stars["vmag"],
        stars["bv"],
        stars["size_factor"],
        stars["color_factor_base"],
    )
    with _star_style_cache_lock:
        for position, entry in enumerate(_star_style_cache):
            if entry.params == params and all(
                _same_star_array(cached, current)
                for cached, current in zip(entry.inputs, inputs)
            ):
                _star_style_cache.insert(0, _star_style_cache.pop(position))
                return entry.arrays

    draw_mask: np.ndarray | None = None
    if draw_vmag_limit is not None:
        draw_mask = stars["vmag"] <= float(draw_vmag_limit)
        if draw_vmag_min_exclusive is not None:
            draw_mask &= stars["vmag"] > float(draw_vmag_min_exclusive)
        if not np.any(draw_mask):
            return None
        source_index = stars["star_index"][draw_mask]
        vmag = stars["vmag"][draw_mask]
        bv = stars["bv"][draw_mask]
        size_factor = stars["size_factor"][draw_mask]
        color_factor_base = stars["color_factor_base"][draw_mask]
    else:
        source_index = stars["star_index"]
        vmag = stars["vmag"]
        bv = stars["bv"]
        size_factor = stars["size_factor"]
        color_factor_base = stars["color_factor_base"]

    bv_clamped = np.nan_to_num(bv, nan=0.45)
    rgb_colors = bv_to_rgb_vectorized(bv_clamped).astype(np.float32)

    # `star_base_radius` is defined as the apparent square size of a 2nd-magnitude star.
    max_size = max(12.0, float(max(1.0, star_base_radius)))
    size_float = float(star_base_radius) * _MAG2_TO_MAG1_SIZE_SCALE * size_factor
    if outline_bright_bodies:
        size_float *= outline_render_scale
    size_px = np.clip(np.round(size_float), 1, int(max_size)).astype(int)

    color_factor = np.clip(0.15 + 0.85 * color_factor_base, 0.0, 1.0) * visibility_boost
    color_factor = np.clip(color_factor, 0.0, 1.0)
    drawn_area = np.maximum(1.0, size_px.astype(float) ** 2)
    expected_area = size_float**2
    area_ratio = np.clip(expected_area / drawn_area, 0.0, 1.0)
    star_colors = rgb_colors * color_factor[:, None] * area_ratio[:, None]

    arrays = _StarStyleArrays(
        draw_mask=draw_mask,
        source_index=source_index,
        vmag=vmag,
        size_px=size_px,
        star_colors=np.ascontiguousarray(star_colors, dtype=np.float64),
    )
    with _star_style_cache_lock:
        _star_style_cache.insert(0, _StarStyleCacheEntry(params, inputs, arrays))
        del _star_style_cache[_STAR_STYLE_CACHE_SIZE:]
    return arrays


def compute_star_style_arrays(
    stars: StarsTable,
    *,
    star_base_radius: float,
    visibility_boost: float,
    outline_bright_bodies: bool,
    outline_render_scale: float,
    draw_vmag_limit: float | None,
    draw_vmag_min_exclusive: float | None = None,
) -> _StarStyleArrays | None:
    """Public wrapper around cached per-star size and color computation."""
    return _star_style_arrays(
        stars,
        star_base_radius=star_base_radius,
        visibility_boost=visibility_boost,
        outline_bright_bodies=outline_bright_bodies,
        outline_render_scale=outline_render_scale,
        draw_vmag_limit=draw_vmag_limit,
        draw_vmag_min_exclusive=draw_vmag_min_exclusive,
    )


def warm_up_star_kernels() -> None:
    """Compile (or load from the Numba cache) the star canvas kernels.

    The first call of each kernel compiles it (about 1 s without a cache);
    running this off the GUI thread at startup keeps that out of the first
    paint.
    """
    canvas = np.zeros((4, 4, 3), dtype=np.float32)
    mark = np.zeros((4, 4), dtype=np.uint8)
    touched = np.empty(16, dtype=np.int64)
    touched_count = np.zeros(1, dtype=np.int64)
    xs = np.zeros(1, dtype=np.int64)
    colors = np.zeros((1, 3), dtype=np.float64)
    add_star_points_numba(canvas, mark, touched, touched_count, xs, xs, colors)
    add_star_2x2_numba(
        canvas,
        np.zeros(canvas.shape, dtype=np.float32),
        mark,
        touched,
        touched_count,
        xs,
        xs,
        colors,
    )
    add_star_rects_numba(
        canvas, mark, touched, touched_count, xs, xs, xs + 1, xs + 1, colors
    )
    mark_star_rect_numba(mark, touched, touched_count, 0, 0, 1, 1)
    star_canvas_to_rgba_numba(
        canvas,
        touched[: int(touched_count[0])],
        np.zeros((4, 4, 4), dtype=np.uint8),
    )


def _draw_stars_render(
    painter: QPainter,
    geometry: ScreenGeometry,
    celestial_data: CelestialData,
    viewer_data: ViewerData,
    star_base_radius: float,
    *,
    visibility_boost: float = 1.0,
    outline_bright_bodies: bool = False,
    outline_render_scale: float = 1.0,
    draw_vmag_limit: float | None = None,
    draw_vmag_min_exclusive: float | None = None,
    fast_mode: bool = False,
    viewport_size: tuple[int, int] | None = None,
    twinkle_targets: tuple[tuple[int, float], ...] = (),
    screen_positions: np.ndarray | None = None,
    render_cache: StarRenderCache | None = None,
) -> None:
    """
    Draw stars using a numpy canvas that paints uniformly sized rectangles.

    The visual area of each star is derived from its magnitude (a 1st-magnitude
    star maps to a 6x6 rectangle), and the color intensity is reduced for stars
    whose calculated area falls below 1 pixel^2. The resulting RGB canvas is
    converted into a `QImage` and blended additively to the painter before
    drawing other objects.

    Args:
        painter: The QPainter object for drawing.
        geometry: The screen geometry for coordinate conversions.
        celestial_data: The data containing star information (positions, magnitudes, etc.).
        viewer_data: The viewer's data, including the view center.
        star_base_radius: A base radius for scaling star sizes.
        visibility_boost: Multiplier for the overall star colors.
        outline_bright_bodies: When true, bright stars are rendered as outline-only diamonds.
        outline_render_scale: Scale factor to keep outline-only stars visually comparable to
            the usual downscaled star buffer.
        draw_vmag_limit: Optional override to skip fainter stars entirely.
        viewport_size: Optional `(width, height)` of the drawing area, used to create the numpy canvas; if omitted, defaults to the painter's clip rect.
    """
    stars = celestial_data.stars
    star_time = celestial_data.star_time or celestial_data.time
    visibility_boost = float(np.clip(visibility_boost, 0.7, 2.0))
    outline_render_scale = max(1.0, float(outline_render_scale))
    fast_mode = bool(fast_mode)

    width_px = None
    height_px = None
    if viewport_size:
        width_px = max(1, int(viewport_size[0]))
        height_px = max(1, int(viewport_size[1]))
    else:
        width_px = painter.viewport().width()
        height_px = painter.viewport().height()

    if width_px <= 0 or height_px <= 0:
        return

    # The key is built from the unselected source arrays plus the magnitude
    # bounds, so a hit is decided before selection, projection, and color work.
    # Explicit screen positions bypass it.
    cache_key: tuple | None = None
    if render_cache is not None and screen_positions is None:
        cache_key = _star_cache_key(
            stars["star_index"],
            stars["alt"],
            stars["az"],
            stars["vmag"],
            stars["bv"],
            stars["size_factor"],
            stars["color_factor_base"],
            star_time.jd,
            viewer_data.view_center,
            float(viewer_data.edge_fov_deg),
            geometry,
            (width_px, height_px),
            star_base_radius,
            visibility_boost,
            outline_bright_bodies,
            outline_render_scale,
            draw_vmag_limit,
            draw_vmag_min_exclusive,
            fast_mode,
            twinkle_targets=twinkle_targets,
        )
        cache_entry = render_cache.entry
        if cache_entry and cache_entry[0] == cache_key:
            painter.save()
            painter.setCompositionMode(QPainter.CompositionMode.CompositionMode_Plus)
            painter.drawImage(0, 0, cache_entry[1])
            painter.restore()
            return

    style_arrays = _star_style_arrays(
        stars,
        star_base_radius=star_base_radius,
        visibility_boost=visibility_boost,
        outline_bright_bodies=outline_bright_bodies,
        outline_render_scale=outline_render_scale,
        draw_vmag_limit=draw_vmag_limit,
        draw_vmag_min_exclusive=draw_vmag_min_exclusive,
    )
    if style_arrays is None:
        return
    source_index = style_arrays.source_index
    vmag = style_arrays.vmag
    size_px = style_arrays.size_px
    star_colors = style_arrays.star_colors
    if style_arrays.draw_mask is not None:
        alt = stars["alt"][style_arrays.draw_mask]
        az = stars["az"][style_arrays.draw_mask]
    else:
        alt = stars["alt"]
        az = stars["az"]

    # Convert directions to pixel centers.
    nx, ny = _altaz_to_normalized_xy_vectorized(
        alt,
        az,
        viewer_data.view_center,
        edge_fov_deg=float(viewer_data.edge_fov_deg),
    )
    if screen_positions is None:
        x, y = _normalized_to_screen_xy_vectorized(nx, ny, geometry)
    else:
        positions = np.asarray(screen_positions, dtype=float)
        if len(positions) != len(alt):
            raise ValueError("screen_positions must match rendered star rows")
        x, y = positions[:, 0], positions[:, 1]

    # np.zeros/np.empty map lazily allocated pages, so only the pages stars
    # touch cost anything. ``mark``/``touched``/``touched_count`` record the
    # written pixels so the RGBA conversion below visits only lit pixels.
    canvas = np.zeros((height_px, width_px, 3), dtype=np.float32)
    mark = np.zeros((height_px, width_px), dtype=np.uint8)
    touched = np.empty(height_px * width_px, dtype=np.int64)
    touched_count = np.zeros(1, dtype=np.int64)

    def _mark_rect(rect_x0: int, rect_y0: int, rect_x1: int, rect_y1: int) -> None:
        mark_star_rect_numba(
            mark, touched, touched_count, rect_x0, rect_y0, rect_x1, rect_y1
        )

    ix = np.round(x).astype(int)
    iy = np.round(y).astype(int)

    half = (size_px // 2).astype(int)
    x0 = ix - half
    y0 = iy - half
    x1 = x0 + size_px
    y1 = y0 + size_px

    x0_clamped = np.clip(x0, 0, width_px)
    y0_clamped = np.clip(y0, 0, height_px)
    x1_clamped = np.clip(x1, 0, width_px)
    y1_clamped = np.clip(y1, 0, height_px)

    bright_outline_mask = outline_bright_bodies & (vmag <= 2.0)
    valid_base = (
        (x1_clamped > x0_clamped)
        & (y1_clamped > y0_clamped)
        & (size_px > 0)
    )
    size_one = size_px == 1
    size_two = size_px == 2
    single_mask = valid_base & size_one & (~bright_outline_mask)
    size2_full_fit = (x0 >= 0) & (y0 >= 0) & (x1 <= width_px) & (y1 <= height_px)
    size2_mask = valid_base & size_two & size2_full_fit & (~bright_outline_mask)
    if fast_mode:
        size3_to_6_mask = valid_base & (size_px >= 3) & (~bright_outline_mask)
        outline_mask = np.zeros_like(valid_base, dtype=bool)
    else:
        size3_to_6_mask = valid_base & (size_px >= 3) & (size_px <= 6) & (~bright_outline_mask)
        outline_mask = valid_base & (size_px >= 7) & (~bright_outline_mask)
    def _int64(values: np.ndarray) -> np.ndarray:
        return np.ascontiguousarray(values, dtype=np.int64)

    single_indices = np.nonzero(single_mask)[0]
    if single_indices.size > 0:
        add_star_points_numba(
            canvas,
            mark,
            touched,
            touched_count,
            _int64(x0_clamped[single_indices]),
            _int64(y0_clamped[single_indices]),
            star_colors[single_indices],
        )

    size2_indices = np.nonzero(size2_mask)[0]
    if size2_indices.size > 0:
        add_star_2x2_numba(
            canvas,
            # np.zeros (not zeros_like) so untouched pages are never written.
            np.zeros(canvas.shape, dtype=np.float32),
            mark,
            touched,
            touched_count,
            _int64(x0[size2_indices]),
            _int64(y0[size2_indices]),
            star_colors[size2_indices],
        )

    size3_to_6_indices = np.nonzero(size3_to_6_mask)[0]
    if size3_to_6_indices.size > 0:
        add_star_rects_numba(
            canvas,
            mark,
            touched,
            touched_count,
            _int64(x0_clamped[size3_to_6_indices]),
            _int64(y0_clamped[size3_to_6_indices]),
            _int64(x1_clamped[size3_to_6_indices]),
            _int64(y1_clamped[size3_to_6_indices]),
            star_colors[size3_to_6_indices],
        )

    outline_indices = np.nonzero(outline_mask)[0]
    if outline_indices.size > 0:
        outline_sizes = size_px[outline_indices]
        outline_x0 = x0[outline_indices]
        outline_y0 = y0[outline_indices]
        outline_x1 = x1[outline_indices]
        outline_y1 = y1[outline_indices]
        outline_colors = star_colors[outline_indices]

        outline_full_fit = (
            (outline_x0 >= 0)
            & (outline_y0 >= 0)
            & (outline_x1 <= width_px)
            & (outline_y1 <= height_px)
        )
        if np.any(outline_full_fit):
            full_fit_indices = np.nonzero(outline_full_fit)[0]
            for size_value in np.unique(outline_sizes[full_fit_indices]):
                size_mask = outline_full_fit & (outline_sizes == size_value)
                size_indices = np.nonzero(size_mask)[0]
                _draw_rect_outline_batch_rgb(
                    canvas,
                    outline_x0[size_indices],
                    outline_y0[size_indices],
                    int(size_value),
                    outline_colors[size_indices],
                    width_px,
                    thickness=2,
                )
                for rect_x0, rect_y0 in zip(
                    outline_x0[size_indices].tolist(), outline_y0[size_indices].tolist()
                ):
                    _mark_rect(
                        rect_x0,
                        rect_y0,
                        rect_x0 + int(size_value),
                        rect_y0 + int(size_value),
                    )

        clipped_indices = np.nonzero(~outline_full_fit)[0]
        for idx in clipped_indices:
            rect = (
                int(x0_clamped[outline_indices[idx]]),
                int(y0_clamped[outline_indices[idx]]),
                int(x1_clamped[outline_indices[idx]]),
                int(y1_clamped[outline_indices[idx]]),
            )
            _draw_rect_outline_rgb(
                canvas,
                *rect,
                outline_colors[idx],
                thickness=2,
            )
            _mark_rect(*rect)

    # Overlay a rotated square (diamond) for bright stars to emphasize stars above 2nd magnitude.
    bright_indices = np.nonzero(valid_base & (vmag <= 2.0))[0]
    if bright_indices.size > 0:
        bright_scale = np.power(10.0, 0.12 * np.clip(2.0 - vmag[bright_indices], 0.0, 4.0))
        for local_i, idx in enumerate(bright_indices):
            cx = float(ix[idx])
            cy = float(iy[idx])
            diamond_scale = (
                _OUTLINE_DIAMOND_SCALE if outline_bright_bodies else _DIAMOND_OVERLAY_SCALE
            )
            half_diag = max(
                0.5,
                0.5 * float(size_px[idx]) * float(bright_scale[local_i]) * diamond_scale,
            )
            if outline_bright_bodies:
                _draw_diamond_outline_rgb(
                    canvas,
                    cx,
                    cy,
                    half_diag,
                    star_colors[idx] * _OUTLINE_DIAMOND_GAIN,
                )
                # The outline's vertices round to these bounds; pixels
                # outside the canvas are skipped by ``_add_rgb_pixel``.
                _mark_rect(
                    int(round(cx - half_diag)),
                    int(round(cy - half_diag)),
                    int(round(cx + half_diag)) + 1,
                    int(round(cy + half_diag)) + 1,
                )
                continue
            xmin = max(0, int(math.floor(cx - half_diag)))
            xmax = min(width_px, int(math.ceil(cx + half_diag + 1.0)))
            ymin = max(0, int(math.floor(cy - half_diag)))
            ymax = min(height_px, int(math.ceil(cy + half_diag + 1.0)))
            if xmin >= xmax or ymin >= ymax:
                continue
            xs = np.arange(xmin, xmax, dtype=np.float32)[None, :]
            ys = np.arange(ymin, ymax, dtype=np.float32)[:, None]
            mask = (np.abs(xs - cx) + np.abs(ys - cy)) <= half_diag
            if not np.any(mask):
                continue
            canvas[ymin:ymax, xmin:xmax, :][mask] += star_colors[idx] * _DIAMOND_OVERLAY_GAIN
            _mark_rect(xmin, ymin, xmax, ymax)

    for target_star_index, target_alpha in twinkle_targets:
        if float(target_alpha) <= 0.0:
            continue
        selected_indices = np.flatnonzero(source_index == int(target_star_index))
        if selected_indices.size > 0:
            selected = int(selected_indices[0])
            radius = max(
                0.5,
                0.5 * float(size_px[selected]),
            )
            cx = float(x[selected])
            cy = float(y[selected])
            xmin = max(0, int(math.floor(cx - radius)))
            xmax = min(width_px, int(math.ceil(cx + radius + 1.0)))
            ymin = max(0, int(math.floor(cy - radius)))
            ymax = min(height_px, int(math.ceil(cy + radius + 1.0)))
            if xmin < xmax and ymin < ymax:
                xs = np.arange(xmin, xmax, dtype=np.float32)[None, :]
                ys = np.arange(ymin, ymax, dtype=np.float32)[:, None]
                mask = (xs - cx) ** 2 + (ys - cy) ** 2 <= radius**2
                canvas[ymin:ymax, xmin:xmax, :][mask] *= max(
                    0.0, 1.0 - float(np.clip(target_alpha, 0.0, 1.0))
                )

    image = QImage(width_px, height_px, QImage.Format.Format_RGBA8888)
    image.fill(0)
    if image.bytesPerLine() != width_px * 4:
        raise RuntimeError("Unexpected RGBA8888 row padding")
    rgba = np.frombuffer(image.bits(), dtype=np.uint8).reshape(height_px, width_px, 4)
    star_canvas_to_rgba_numba(canvas, touched[: int(touched_count[0])], rgba)
    painter.save()
    painter.setCompositionMode(QPainter.CompositionMode.CompositionMode_Plus)
    painter.drawImage(0, 0, image)
    logger.debug("Generated star buffer (%d stars) and cached image", len(size_px))
    if render_cache is not None and cache_key is not None:
        render_cache.entry = (cache_key, image)

    painter.restore()
    # Reset composition mode.
    painter.setCompositionMode(QPainter.CompositionMode.CompositionMode_SourceOver)


def _draw_stars_fast_impl(
    painter: QPainter,
    geometry: ScreenGeometry,
    celestial_data: CelestialData,
    viewer_data: ViewerData,
    star_base_radius: float,
    *,
    visibility_boost: float = 1.0,
    outline_bright_bodies: bool = False,
    outline_render_scale: float = 1.0,
    draw_vmag_limit: float | None = None,
    draw_vmag_min_exclusive: float | None = None,
    viewport_size: tuple[int, int] | None = None,
    twinkle_targets: tuple[tuple[int, float], ...] = (),
    screen_positions: np.ndarray | None = None,
    render_cache: StarRenderCache | None = None,
) -> None:
    _draw_stars_render(
        painter,
        geometry,
        celestial_data,
        viewer_data,
        star_base_radius,
        visibility_boost=visibility_boost,
        outline_bright_bodies=outline_bright_bodies,
        outline_render_scale=outline_render_scale,
        draw_vmag_limit=draw_vmag_limit,
        draw_vmag_min_exclusive=draw_vmag_min_exclusive,
        fast_mode=True,
        viewport_size=viewport_size,
        twinkle_targets=twinkle_targets,
        screen_positions=screen_positions,
        render_cache=render_cache,
    )


def _draw_stars_normal_impl(
    painter: QPainter,
    geometry: ScreenGeometry,
    celestial_data: CelestialData,
    viewer_data: ViewerData,
    star_base_radius: float,
    *,
    visibility_boost: float = 1.0,
    outline_bright_bodies: bool = False,
    outline_render_scale: float = 1.0,
    draw_vmag_limit: float | None = None,
    draw_vmag_min_exclusive: float | None = None,
    viewport_size: tuple[int, int] | None = None,
    twinkle_targets: tuple[tuple[int, float], ...] = (),
    screen_positions: np.ndarray | None = None,
    render_cache: StarRenderCache | None = None,
) -> None:
    _draw_stars_render(
        painter,
        geometry,
        celestial_data,
        viewer_data,
        star_base_radius,
        visibility_boost=visibility_boost,
        outline_bright_bodies=outline_bright_bodies,
        outline_render_scale=outline_render_scale,
        draw_vmag_limit=draw_vmag_limit,
        draw_vmag_min_exclusive=draw_vmag_min_exclusive,
        fast_mode=False,
        viewport_size=viewport_size,
        twinkle_targets=twinkle_targets,
        screen_positions=screen_positions,
        render_cache=render_cache,
    )


def draw_stars_fast(
    painter: QPainter,
    geometry: ScreenGeometry,
    celestial_data: CelestialData,
    viewer_data: ViewerData,
    star_base_radius: float,
    *,
    visibility_boost: float = 1.0,
    outline_bright_bodies: bool = False,
    outline_render_scale: float = 1.0,
    draw_vmag_limit: float | None = None,
    draw_vmag_min_exclusive: float | None = None,
    viewport_size: tuple[int, int] | None = None,
    twinkle_targets: tuple[tuple[int, float], ...] = (),
    screen_positions: np.ndarray | None = None,
    render_cache: StarRenderCache | None = None,
) -> None:
    """Draw stars using the fast-mode star simplifications."""
    _draw_stars_fast_impl(
        painter,
        geometry,
        celestial_data,
        viewer_data,
        star_base_radius,
        visibility_boost=visibility_boost,
        outline_bright_bodies=outline_bright_bodies,
        outline_render_scale=outline_render_scale,
        draw_vmag_limit=draw_vmag_limit,
        draw_vmag_min_exclusive=draw_vmag_min_exclusive,
        viewport_size=viewport_size,
        twinkle_targets=twinkle_targets,
        screen_positions=screen_positions,
        render_cache=render_cache,
    )


def draw_stars_normal(
    painter: QPainter,
    geometry: ScreenGeometry,
    celestial_data: CelestialData,
    viewer_data: ViewerData,
    star_base_radius: float,
    *,
    visibility_boost: float = 1.0,
    outline_bright_bodies: bool = False,
    outline_render_scale: float = 1.0,
    draw_vmag_limit: float | None = None,
    draw_vmag_min_exclusive: float | None = None,
    viewport_size: tuple[int, int] | None = None,
    twinkle_targets: tuple[tuple[int, float], ...] = (),
    screen_positions: np.ndarray | None = None,
    render_cache: StarRenderCache | None = None,
) -> None:
    """Draw stars using the full normal-mode star renderer."""
    _draw_stars_normal_impl(
        painter,
        geometry,
        celestial_data,
        viewer_data,
        star_base_radius,
        visibility_boost=visibility_boost,
        outline_bright_bodies=outline_bright_bodies,
        outline_render_scale=outline_render_scale,
        draw_vmag_limit=draw_vmag_limit,
        draw_vmag_min_exclusive=draw_vmag_min_exclusive,
        viewport_size=viewport_size,
        twinkle_targets=twinkle_targets,
        screen_positions=screen_positions,
        render_cache=render_cache,
    )


def draw_stars(
    painter: QPainter,
    geometry: ScreenGeometry,
    celestial_data: CelestialData,
    viewer_data: ViewerData,
    star_base_radius: float,
    *,
    visibility_boost: float = 1.0,
    outline_bright_bodies: bool = False,
    outline_render_scale: float = 1.0,
    draw_vmag_limit: float | None = None,
    draw_vmag_min_exclusive: float | None = None,
    fast_mode: bool = False,
    viewport_size: tuple[int, int] | None = None,
    twinkle_targets: tuple[tuple[int, float], ...] = (),
    render_cache: StarRenderCache | None = None,
) -> None:
    """Compatibility wrapper kept for existing callers and tests."""
    if fast_mode:
        _draw_stars_fast_impl(
            painter,
            geometry,
            celestial_data,
            viewer_data,
            star_base_radius,
            visibility_boost=visibility_boost,
            outline_bright_bodies=outline_bright_bodies,
            outline_render_scale=outline_render_scale,
            draw_vmag_limit=draw_vmag_limit,
            draw_vmag_min_exclusive=draw_vmag_min_exclusive,
            viewport_size=viewport_size,
            twinkle_targets=twinkle_targets,
            render_cache=render_cache,
        )
        return
    _draw_stars_normal_impl(
        painter,
        geometry,
        celestial_data,
        viewer_data,
        star_base_radius,
        visibility_boost=visibility_boost,
        outline_bright_bodies=outline_bright_bodies,
        outline_render_scale=outline_render_scale,
        draw_vmag_limit=draw_vmag_limit,
        draw_vmag_min_exclusive=draw_vmag_min_exclusive,
        viewport_size=viewport_size,
        twinkle_targets=twinkle_targets,
        render_cache=render_cache,
    )
