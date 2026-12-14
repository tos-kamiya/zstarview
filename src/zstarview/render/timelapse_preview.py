"""Dedicated afterimage-buffer renderer and adaptive caches for F-key hold timelapse preview."""

from __future__ import annotations

import math
import time
from dataclasses import dataclass, replace
from typing import Any

import numpy as np
from PySide6.QtCore import QLineF, QPoint, QPointF, Qt
from PySide6.QtGui import QColor, QImage, QPainter, QPen, QPolygonF

from ..gui.composite import SkyCompositorCache
from ..gui.timelapse_preview import (
    DEFAULT_TIMELAPSE_CONFIG,
    TimelapsePreviewConfig,
    TimelapsePreviewSession,
)
from ..night_lights import sky_disc_ambient_sun_altitude_factor
from ..types import CelestialData, PlanetBody, ScreenGeometry, ViewerData, ViewProjection
from . import molecular_cloud_overlay as render_molecular_cloud_overlay
from . import pipeline as shared_pipeline
from . import sky_disc as render_sky_disc
from . import stars as render_stars
from . import time_of_day_marker as render_time_of_day_marker
from . import zstarview_pipeline
from .aerosol_profile import bundled_aod550_or_default
from .geometry import project_altaz_arrays_to_screen
from .photometry import planet_marker_color
from .qt_image import np_rgba_to_qimage
from .render_types import FrameContext, RenderHudState, RenderSceneData, RenderStyle

# Named rendering constants (no scattered magic numbers)
MOON_TRAIL_RGB: tuple[int, int, int] = (225, 232, 245)
SUN_MOON_BODY_NAMES: frozenset[str] = frozenset({"sun", "moon"})
ALPHA_CHANNEL_MAX = 255
U8_LUT_SIZE = 256
MIN_RENDER_DIM_PX = 2
MIN_VISIBLE_SEGMENT_ALPHA = 2
TIME_OF_DAY_MARKER_MAX_ALT_DEG = 3.0
TIME_OF_DAY_MARKER_SAMPLE_COUNT = 4
SIMPLIFIED_STAR_TRAIL_ALPHA_SCALE = 0.85
LANDSCAPE_TIMELAPSE_ANNOTATION_OPACITY = 1.0
MOON_LOCAL_FALLBACK_STYLE = "sphere"
MOON_EXTERNAL_IMAGE_STYLE = "image"
BRIGHT_STAR_DIAMOND_VMAG_LIMIT = 2.0
BRIGHT_STAR_DIAMOND_VMAG_CLIP_MAX = 4.0
BRIGHT_STAR_DIAMOND_EXPONENT_PER_MAG = 0.12
LARGE_STAR_OUTLINE_MIN_SIZE_PX = 7
LARGE_STAR_OUTLINE_WIDTH_PX = 2.0
DIAMOND_OUTLINE_WIDTH_PX = 1.0
FAINT_STAR_POINT_QUANTIZE_MASK = 0xF8
TRAIL_COLOR_QUANTIZE_MASK = 0xF0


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


def build_decay_lut(decay_factor: float, *, min_step: int = 1) -> np.ndarray:
    """Build a monotonic 256-entry uint8 LUT that decays premultiplied pixels cleanly to 0.

    Preserves the premultiplied-alpha invariant (c <= a => lut[c] <= lut[a])
    and prevents 8-bit quantization stalling by subtracting at least ``min_step``
    from every non-zero value.
    """
    factor = max(0.0, min(1.0, float(decay_factor)))
    step = max(1, int(min_step))
    lut = np.zeros(U8_LUT_SIZE, dtype=np.uint8)
    for v in range(1, U8_LUT_SIZE):
        decayed = min(int(round(v * factor)), v - step)
        lut[v] = max(0, min(ALPHA_CHANNEL_MAX, decayed))
    return lut


def _star_rgb_to_qcolor(
    red_f: float,
    green_f: float,
    blue_f: float,
    *,
    alpha_scale: float = 1.0,
) -> QColor | None:
    """Convert premultiplied star RGB float channels to straight-alpha QColor matching stars.py."""
    r = int(min(float(ALPHA_CHANNEL_MAX), max(0.0, float(red_f))))
    g = int(min(float(ALPHA_CHANNEL_MAX), max(0.0, float(green_f))))
    b = int(min(float(ALPHA_CHANNEL_MAX), max(0.0, float(blue_f))))
    raw_alpha = max(r, g, b)
    if raw_alpha <= 0:
        return None
    scale = float(ALPHA_CHANNEL_MAX) / float(raw_alpha)
    out_alpha = int(
        round(
            max(0.0, min(1.0, float(alpha_scale))) * float(raw_alpha)
        )
    )
    if out_alpha <= 0:
        return None
    return QColor(
        min(ALPHA_CHANNEL_MAX, int(round(r * scale))),
        min(ALPHA_CHANNEL_MAX, int(round(g * scale))),
        min(ALPHA_CHANNEL_MAX, int(round(b * scale))),
        out_alpha,
    )


@dataclass(frozen=True)
class TimelapseStarStylePlan:
    """Session-cached per-star style plan shared by trail stamping and star-body drawing."""

    outline_bright_bodies: bool
    effective_body_vmag_limit: float
    body_draw_mask: np.ndarray | None
    body_star_count: int
    body_point_keys: tuple[tuple[int, int, int, int] | None, ...]
    body_point_qcolors: dict[tuple[int, int, int, int], QColor]
    body_rect_specs: tuple[tuple[int, int, QColor, bool] | None, ...]
    body_diamond_specs: tuple[tuple[int, float, QColor], ...]
    trail_batch_keys: tuple[tuple[int, int, int, int, int] | None, ...]
    trail_qcolors: dict[tuple[int, int, int, int, int], QColor]


class TimelapseStarStyleCache:
    """Precompute and cache invariant star body/trail styles across timelapse frames."""

    def __init__(self) -> None:
        self._cached_key: tuple[object, ...] | None = None
        self._cached_arrays: tuple[np.ndarray, ...] | None = None
        self._cached_plan: TimelapseStarStylePlan | None = None
        self._build_count: int = 0

    @property
    def build_count(self) -> int:
        return self._build_count

    def get_or_build(
        self,
        *,
        session: TimelapsePreviewSession,
        celestial_data: CelestialData,
        style: RenderStyle,
        line_width_scale: float,
        opacity_scale: float = 1.0,
    ) -> TimelapseStarStylePlan:
        stars = celestial_data.stars
        config = session.config
        outline_bright_bodies = str(style.bright_bodies_mode) == "outline"
        clamped_opacity = max(0.0, min(1.0, float(opacity_scale)))
        key: tuple[object, ...] = (
            round(float(style.star_base_radius), 4),
            round(float(style.star_visibility_boost), 4),
            outline_bright_bodies,
            round(float(line_width_scale), 4),
            round(float(style.vmag_limit), 4),
            round(clamped_opacity, 4),
            round(float(config.star_body_vmag_limit), 4),
            round(float(config.star_trail_vmag_limit), 4),
            round(float(config.star_trail_base_alpha), 4),
            round(float(config.star_trail_bright_vmag_split), 4),
            round(float(config.star_trail_mid_vmag_split), 4),
        )
        arrays = (
            stars["star_index"],
            stars["vmag"],
            stars["bv"],
            stars["size_factor"],
            stars["color_factor_base"],
            session.trail_star_local_indices,
            session.trail_star_vmag,
        )
        if (
            self._cached_plan is not None
            and self._cached_key == key
            and self._cached_arrays is not None
            and all(a is b for a, b in zip(self._cached_arrays, arrays))
        ):
            return self._cached_plan

        plan = self._build_plan(
            session=session,
            celestial_data=celestial_data,
            style=style,
            line_width_scale=line_width_scale,
            outline_bright_bodies=outline_bright_bodies,
            clamped_opacity=clamped_opacity,
        )
        self._cached_key = key
        self._cached_arrays = arrays
        self._cached_plan = plan
        self._build_count += 1
        return plan

    @staticmethod
    def _build_plan(
        *,
        session: TimelapsePreviewSession,
        celestial_data: CelestialData,
        style: RenderStyle,
        line_width_scale: float,
        outline_bright_bodies: bool,
        clamped_opacity: float,
    ) -> TimelapseStarStylePlan:
        stars = celestial_data.stars
        config = session.config
        effective_body_vmag_limit = min(
            float(config.star_body_vmag_limit),
            float(style.vmag_limit),
        )
        if stars["alt"].size == 0:
            return TimelapseStarStylePlan(
                outline_bright_bodies=outline_bright_bodies,
                effective_body_vmag_limit=effective_body_vmag_limit,
                body_draw_mask=None,
                body_star_count=0,
                body_point_keys=(),
                body_point_qcolors={},
                body_rect_specs=(),
                body_diamond_specs=(),
                trail_batch_keys=(),
                trail_qcolors={},
            )

        style_arrays = render_stars.compute_star_style_arrays(
            stars,
            star_base_radius=float(style.star_base_radius),
            visibility_boost=float(style.star_visibility_boost),
            outline_bright_bodies=outline_bright_bodies,
            outline_render_scale=float(line_width_scale),
            draw_vmag_limit=None,
            draw_vmag_min_exclusive=None,
        )
        if style_arrays is None:
            return TimelapseStarStylePlan(
                outline_bright_bodies=outline_bright_bodies,
                effective_body_vmag_limit=effective_body_vmag_limit,
                body_draw_mask=None,
                body_star_count=0,
                body_point_keys=(),
                body_point_qcolors={},
                body_rect_specs=(),
                body_diamond_specs=(),
                trail_batch_keys=(),
                trail_qcolors={},
            )

        all_vmag = style_arrays.vmag
        all_size_px = style_arrays.size_px
        all_star_colors = style_arrays.star_colors

        # 1. Precompute star-body specs (optionally filtered by effective_body_vmag_limit)
        body_mask = all_vmag <= effective_body_vmag_limit
        if bool(np.all(body_mask)):
            body_draw_mask: np.ndarray | None = None
            body_vmag = all_vmag
            body_size_px = all_size_px
            body_star_colors = all_star_colors
        elif bool(np.any(body_mask)):
            body_draw_mask = body_mask
            body_vmag = all_vmag[body_mask]
            body_size_px = all_size_px[body_mask]
            body_star_colors = all_star_colors[body_mask]
        else:
            body_draw_mask = body_mask
            body_vmag = all_vmag[:0]
            body_size_px = all_size_px[:0]
            body_star_colors = all_star_colors[:0]

        body_count = int(body_vmag.size)
        body_point_keys: list[tuple[int, int, int, int] | None] = [None] * body_count
        body_point_qcolors: dict[tuple[int, int, int, int], QColor] = {}
        body_rect_specs: list[tuple[int, int, QColor, bool] | None] = [None] * body_count
        body_diamond_specs: list[tuple[int, float, QColor]] = []

        diamond_scale = (
            render_stars.STAR_OUTLINE_DIAMOND_SCALE
            if outline_bright_bodies
            else render_stars.STAR_DIAMOND_OVERLAY_SCALE
        )
        diamond_gain = (
            render_stars.STAR_OUTLINE_DIAMOND_GAIN
            if outline_bright_bodies
            else render_stars.STAR_DIAMOND_OVERLAY_GAIN
        )

        vmag_list = body_vmag.tolist()
        size_list = body_size_px.tolist()
        r_list = body_star_colors[:, 0].tolist()
        g_list = body_star_colors[:, 1].tolist()
        b_list = body_star_colors[:, 2].tolist()
        for idx in range(body_count):
            mag = float(vmag_list[idx])
            sz = int(size_list[idx])
            if sz <= 0:
                continue
            rf = float(r_list[idx])
            gf = float(g_list[idx])
            bf = float(b_list[idx])
            if not (outline_bright_bodies and mag <= BRIGHT_STAR_DIAMOND_VMAG_LIMIT):
                color = _star_rgb_to_qcolor(rf, gf, bf)
                if color is not None:
                    if sz == 1:
                        rgba_key = (
                            color.red() & FAINT_STAR_POINT_QUANTIZE_MASK,
                            color.green() & FAINT_STAR_POINT_QUANTIZE_MASK,
                            color.blue() & FAINT_STAR_POINT_QUANTIZE_MASK,
                            color.alpha() & FAINT_STAR_POINT_QUANTIZE_MASK,
                        )
                        if rgba_key[3] >= MIN_VISIBLE_SEGMENT_ALPHA:
                            body_point_keys[idx] = rgba_key
                            if rgba_key not in body_point_qcolors:
                                body_point_qcolors[rgba_key] = QColor(*rgba_key)
                    else:
                        body_rect_specs[idx] = (
                            sz,
                            sz // 2,
                            color,
                            sz >= LARGE_STAR_OUTLINE_MIN_SIZE_PX,
                        )

            if mag <= BRIGHT_STAR_DIAMOND_VMAG_LIMIT:
                diamond_color = _star_rgb_to_qcolor(
                    rf * diamond_gain,
                    gf * diamond_gain,
                    bf * diamond_gain,
                )
                if diamond_color is not None:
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
                    half_diag = max(
                        0.5, 0.5 * float(sz) * bright_scale * diamond_scale
                    )
                    body_diamond_specs.append((idx, half_diag, diamond_color))

        # 2. Precompute trail-segment batch keys and QColors for trail stars
        effective_trail_limit = min(
            float(config.star_trail_vmag_limit),
            float(style.vmag_limit),
        )
        star_alpha_scale = float(config.star_trail_base_alpha) * clamped_opacity
        bright_split = float(config.star_trail_bright_vmag_split)
        mid_split = float(config.star_trail_mid_vmag_split)

        trail_vmag_list = session.trail_star_vmag.tolist()
        trail_body_indices = session.trail_star_local_indices.tolist()
        all_r = all_star_colors[:, 0].tolist()
        all_g = all_star_colors[:, 1].tolist()
        all_b = all_star_colors[:, 2].tolist()
        trail_count = len(trail_body_indices)
        trail_batch_keys: list[tuple[int, int, int, int, int] | None] = [
            None
        ] * trail_count
        trail_qcolors: dict[tuple[int, int, int, int, int], QColor] = {}
        all_color_count = len(all_r)
        for col in range(trail_count):
            mag = float(trail_vmag_list[col])
            if mag > effective_trail_limit:
                continue
            body_idx = int(trail_body_indices[col])
            if body_idx < 0 or body_idx >= all_color_count:
                continue
            color = _star_rgb_to_qcolor(
                float(all_r[body_idx]),
                float(all_g[body_idx]),
                float(all_b[body_idx]),
                alpha_scale=star_alpha_scale,
            )
            if color is None or color.alpha() < MIN_VISIBLE_SEGMENT_ALPHA:
                continue
            quantized_alpha = color.alpha() & TRAIL_COLOR_QUANTIZE_MASK
            if quantized_alpha < MIN_VISIBLE_SEGMENT_ALPHA:
                continue
            tier = 2 if mag <= bright_split else (1 if mag <= mid_split else 0)
            batch_key = (
                tier,
                color.red() & TRAIL_COLOR_QUANTIZE_MASK,
                color.green() & TRAIL_COLOR_QUANTIZE_MASK,
                color.blue() & TRAIL_COLOR_QUANTIZE_MASK,
                quantized_alpha,
            )
            trail_batch_keys[col] = batch_key
            if batch_key not in trail_qcolors:
                trail_qcolors[batch_key] = QColor(
                    batch_key[1], batch_key[2], batch_key[3], batch_key[4]
                )

        return TimelapseStarStylePlan(
            outline_bright_bodies=outline_bright_bodies,
            effective_body_vmag_limit=effective_body_vmag_limit,
            body_draw_mask=body_draw_mask,
            body_star_count=body_count,
            body_point_keys=tuple(body_point_keys),
            body_point_qcolors=body_point_qcolors,
            body_rect_specs=tuple(body_rect_specs),
            body_diamond_specs=tuple(body_diamond_specs),
            trail_batch_keys=tuple(trail_batch_keys),
            trail_qcolors=trail_qcolors,
        )


class TimelapseTrailBuffer:
    """Transparent afterimage accumulation buffer decayed by wall-clock half-life."""

    def __init__(self, config: TimelapsePreviewConfig = DEFAULT_TIMELAPSE_CONFIG) -> None:
        self.config = config
        self._geom_key: tuple[object, ...] | None = None
        self._image: QImage | None = None
        self._last_decay_real_s: float = 0.0
        self._last_star_alt: np.ndarray | None = None
        self._last_star_az: np.ndarray | None = None
        self._last_planet_altaz: dict[str, tuple[float, float]] = {}
        self._fallback_style_cache = TimelapseStarStyleCache()

    @property
    def image(self) -> QImage | None:
        return self._image

    def _reset(
        self,
        *,
        geom_key: tuple[object, ...],
        win_w: int,
        win_h: int,
        now_real_s: float,
        star_alt: np.ndarray,
        star_az: np.ndarray,
        planets: list[PlanetBody],
    ) -> QImage:
        image = QImage(win_w, win_h, QImage.Format.Format_ARGB32_Premultiplied)
        image.fill(Qt.GlobalColor.transparent)
        self._geom_key = geom_key
        self._image = image
        self._last_decay_real_s = float(now_real_s)
        self._last_star_alt = star_alt.copy()
        self._last_star_az = star_az.copy()
        self._last_planet_altaz = {
            body.name: (float(body.alt), float(body.az)) for body in planets
        }
        return image

    def _apply_decay_if_due(self, now_real_s: float) -> bool:
        if self._image is None:
            return False
        dt_real = float(now_real_s) - self._last_decay_real_s
        interval = max(1.0e-3, float(self.config.trail_decay_interval_real_seconds))
        if dt_real < interval:
            return False
        half_life = max(1.0e-3, float(self.config.trail_half_life_real_seconds))
        factor = 0.5 ** (dt_real / half_life)
        lut = build_decay_lut(
            factor,
            min_step=int(self.config.trail_min_decay_step_u8),
        )
        raw_bits = self._image.bits()
        arr = np.frombuffer(raw_bits, dtype=np.uint8).reshape(
            self._image.height(), self._image.bytesPerLine()
        )
        arr[:] = lut[arr]
        self._last_decay_real_s = float(now_real_s)
        return True

    def update_and_get_image(
        self,
        *,
        session: TimelapsePreviewSession,
        celestial_data: CelestialData,
        frame: FrameContext,
        style: RenderStyle,
        current_planets: list[PlanetBody],
        line_width_scale: float,
        opacity_scale: float = 1.0,
        star_style_plan: TimelapseStarStylePlan | None = None,
    ) -> QImage:
        """Decay accumulated trails and stamp the latest frame-to-frame motion."""
        win_w = max(1, int(frame.viewport_rect.width()))
        win_h = max(1, int(frame.viewport_rect.height()))
        geom_key = (
            win_w,
            win_h,
            frame.geometry.center,
            frame.geometry.radius,
            frame.viewer.view_center,
            float(frame.viewer.edge_fov_deg),
            float(frame.viewer.content_fov_deg),
        )
        now_real_s = session.elapsed_real_seconds
        cur_star_alt, cur_star_az = session.current_trail_star_altaz
        if (
            self._image is None
            or self._geom_key != geom_key
            or self._last_star_alt is None
            or self._last_star_az is None
            or self._last_star_alt.size != cur_star_alt.size
        ):
            return self._reset(
                geom_key=geom_key,
                win_w=win_w,
                win_h=win_h,
                now_real_s=now_real_s,
                star_alt=cur_star_alt,
                star_az=cur_star_az,
                planets=current_planets,
            )

        self._apply_decay_if_due(now_real_s)
        plan = (
            star_style_plan
            if star_style_plan is not None
            else self._fallback_style_cache.get_or_build(
                session=session,
                celestial_data=celestial_data,
                style=style,
                line_width_scale=line_width_scale,
                opacity_scale=opacity_scale,
            )
        )
        self._stamp_motion_segments(
            frame=frame,
            prev_star_alt=self._last_star_alt,
            prev_star_az=self._last_star_az,
            cur_star_alt=cur_star_alt,
            cur_star_az=cur_star_az,
            current_planets=current_planets,
            line_width_scale=line_width_scale,
            star_style_plan=plan,
        )
        self._last_star_alt = cur_star_alt.copy()
        self._last_star_az = cur_star_az.copy()
        self._last_planet_altaz = {
            body.name: (float(body.alt), float(body.az)) for body in current_planets
        }
        return self._image

    def _stamp_motion_segments(
        self,
        *,
        frame: FrameContext,
        prev_star_alt: np.ndarray,
        prev_star_az: np.ndarray,
        cur_star_alt: np.ndarray,
        cur_star_az: np.ndarray,
        current_planets: list[PlanetBody],
        line_width_scale: float,
        star_style_plan: TimelapseStarStylePlan,
    ) -> None:
        assert self._image is not None
        config = self.config
        viewer = frame.viewer
        geometry = frame.geometry
        max_jump_px = float(geometry.radius) * float(config.max_screen_jump_radius_ratio)
        max_jump_sq = max_jump_px * max_jump_px
        scale = max(0.5, float(line_width_scale))

        painter = QPainter(self._image)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        painter.setCompositionMode(QPainter.CompositionMode.CompositionMode_Lighten)
        shared_pipeline._set_star_disc_clip(
            painter,
            geometry,
            edge_fov_deg=float(viewer.edge_fov_deg),
            content_fov_deg=float(viewer.content_fov_deg),
        )
        try:
            # 1. Stamp star segments (all trail stars up to star_trail_vmag_limit)
            if cur_star_alt.size > 0 and star_style_plan.trail_batch_keys:
                alts = np.stack((prev_star_alt, cur_star_alt), axis=0)
                azs = np.stack((prev_star_az, cur_star_az), axis=0)
                px, py, in_fov = project_altaz_arrays_to_screen(
                    alts,
                    azs,
                    view_center=viewer.view_center,
                    edge_fov_deg=float(viewer.edge_fov_deg),
                    content_fov_deg=float(viewer.content_fov_deg),
                    geometry=geometry,
                )
                dx = px[1] - px[0]
                dy = py[1] - py[0]
                valid = (
                    in_fov[0]
                    & in_fov[1]
                    & np.isfinite(dx)
                    & np.isfinite(dy)
                    & ((dx * dx + dy * dy) <= max_jump_sq)
                )
                valid_indices = np.nonzero(valid)[0]
                if valid_indices.size > 0:
                    tier_widths = (
                        float(config.star_trail_faint_width_px) * scale,
                        float(config.star_trail_mid_width_px) * scale,
                        float(config.star_trail_bright_width_px) * scale,
                    )
                    px0_list = px[0].tolist()
                    py0_list = py[0].tolist()
                    px1_list = px[1].tolist()
                    py1_list = py[1].tolist()
                    trail_keys = star_style_plan.trail_batch_keys
                    trail_qcolors = star_style_plan.trail_qcolors
                    batches: dict[tuple[int, int, int, int, int], list[QLineF]] = {}
                    for col in valid_indices.tolist():
                        key = trail_keys[col]
                        if key is None:
                            continue
                        line = QLineF(
                            px0_list[col],
                            py0_list[col],
                            px1_list[col],
                            py1_list[col],
                        )
                        batch = batches.get(key)
                        if batch is None:
                            batches[key] = [line]
                        else:
                            batch.append(line)

                    pen = QPen()
                    pen.setCapStyle(Qt.PenCapStyle.RoundCap)
                    for key, lines in batches.items():
                        tier = key[0]
                        painter.setRenderHint(
                            QPainter.RenderHint.Antialiasing,
                            tier > 0,
                        )
                        pen.setWidthF(max(0.5, tier_widths[tier]))
                        pen.setColor(trail_qcolors[key])
                        painter.setPen(pen)
                        painter.drawLines(lines)
                    painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)

            # 2. Stamp Sun / Moon / planet centerlines
            planet_alpha_u8 = int(
                round(
                    max(0.0, min(1.0, float(config.planet_trail_base_alpha)))
                    * ALPHA_CHANNEL_MAX
                )
            )
            if planet_alpha_u8 >= MIN_VISIBLE_SEGMENT_ALPHA and current_planets:
                pen = QPen()
                pen.setCapStyle(Qt.PenCapStyle.RoundCap)
                for body in current_planets:
                    prev_pos = self._last_planet_altaz.get(body.name)
                    if prev_pos is None:
                        continue
                    alts = np.array([prev_pos[0], float(body.alt)], dtype=np.float64)
                    azs = np.array([prev_pos[1], float(body.az)], dtype=np.float64)
                    px, py, in_fov = project_altaz_arrays_to_screen(
                        alts,
                        azs,
                        view_center=viewer.view_center,
                        edge_fov_deg=float(viewer.edge_fov_deg),
                        content_fov_deg=float(viewer.content_fov_deg),
                        geometry=geometry,
                    )
                    if not (bool(in_fov[0]) and bool(in_fov[1])):
                        continue
                    dx = float(px[1] - px[0])
                    dy = float(py[1] - py[0])
                    if not (math.isfinite(dx) and math.isfinite(dy)):
                        continue
                    if (dx * dx + dy * dy) > max_jump_sq:
                        continue
                    if body.name == "moon":
                        red, green, blue = MOON_TRAIL_RGB
                    else:
                        col_q = planet_marker_color(body.name)
                        red, green, blue = col_q.red(), col_q.green(), col_q.blue()
                    width_px = (
                        float(config.sun_moon_trail_width_px)
                        if body.name in SUN_MOON_BODY_NAMES
                        else float(config.planet_trail_width_px)
                    ) * scale
                    pen.setWidthF(max(0.5, width_px))
                    pen.setColor(QColor(red, green, blue, planet_alpha_u8))
                    painter.setPen(pen)
                    painter.drawLine(
                        QLineF(
                            float(px[0]),
                            float(py[0]),
                            float(px[1]),
                            float(py[1]),
                        )
                    )
        finally:
            painter.end()


def draw_timelapse_star_bodies(
    painter: QPainter,
    *,
    session: TimelapsePreviewSession,
    celestial_data: CelestialData,
    viewer: ViewerData,
    geometry: ScreenGeometry,
    style: RenderStyle,
    line_width_scale: float,
    star_style_plan: TimelapseStarStylePlan | None = None,
) -> None:
    """Direct QPainter rendering for stars at t_now matching normal star sizing and shapes."""
    stars = celestial_data.stars
    if stars["alt"].size == 0:
        return

    plan = (
        star_style_plan
        if star_style_plan is not None
        else TimelapseStarStyleCache().get_or_build(
            session=session,
            celestial_data=celestial_data,
            style=style,
            line_width_scale=line_width_scale,
        )
    )
    if plan.body_star_count == 0:
        return

    if plan.body_draw_mask is not None:
        alts = stars["alt"][plan.body_draw_mask]
        azs = stars["az"][plan.body_draw_mask]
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

    outline_bright_bodies = plan.outline_bright_bodies
    if float(style.sky_disc_alpha) > 0.0:
        render_stars.draw_bright_star_underlay(
            painter,
            geometry,
            celestial_data,
            viewer,
            float(style.star_base_radius),
            outline_bright_bodies=outline_bright_bodies,
            outline_render_scale=float(line_width_scale),
            draw_vmag_limit=min(
                float(session.config.star_underlay_vmag_limit),
                plan.effective_body_vmag_limit,
            ),
        )

    ix_list = np.round(px).astype(int).tolist()
    iy_list = np.round(py).astype(int).tolist()
    vis_list = visible.tolist()
    point_keys = plan.body_point_keys
    point_qcolors = plan.body_point_qcolors
    rect_specs = plan.body_rect_specs

    painter.save()
    painter.setRenderHint(QPainter.RenderHint.Antialiasing, False)
    try:
        point_batches: dict[tuple[int, int, int, int], list[QPoint]] = {}
        outline_pen = QPen()
        outline_pen.setWidthF(LARGE_STAR_OUTLINE_WIDTH_PX)
        for idx in vis_list:
            rgba_key = point_keys[idx]
            if rgba_key is not None:
                pt = QPoint(ix_list[idx], iy_list[idx])
                batch = point_batches.get(rgba_key)
                if batch is None:
                    point_batches[rgba_key] = [pt]
                else:
                    batch.append(pt)
                continue
            rect_spec = rect_specs[idx]
            if rect_spec is None:
                continue
            sz, half, color, is_outline = rect_spec
            x0 = ix_list[idx] - half
            y0 = iy_list[idx] - half
            if is_outline:
                outline_pen.setColor(color)
                painter.setPen(outline_pen)
                painter.setBrush(Qt.BrushStyle.NoBrush)
                painter.drawRect(x0, y0, sz - 1, sz - 1)
            else:
                painter.fillRect(x0, y0, sz, sz, color)

        if point_batches:
            point_pen = QPen()
            point_pen.setWidth(1)
            for rgba_key, points in point_batches.items():
                point_pen.setColor(point_qcolors[rgba_key])
                painter.setPen(point_pen)
                painter.drawPoints(points)

        if plan.body_diamond_specs:
            in_fov_list = in_fov.tolist()
            diamond_pen = QPen()
            diamond_pen.setWidthF(DIAMOND_OUTLINE_WIDTH_PX)
            if outline_bright_bodies:
                painter.setBrush(Qt.BrushStyle.NoBrush)
            else:
                painter.setPen(Qt.PenStyle.NoPen)
            for idx, half_diag, color in plan.body_diamond_specs:
                if not in_fov_list[idx]:
                    continue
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
                    diamond_pen.setColor(color)
                    painter.setPen(diamond_pen)
                else:
                    painter.setBrush(color)
                painter.drawPolygon(diamond)
    finally:
        painter.restore()


class _AdaptiveBudgetGuard:
    """Track consecutive over-budget frame timings and trip fallback once limit is reached."""

    def __init__(self, *, budget_ms: float, slow_strikes_limit: int) -> None:
        self._budget_ms = float(budget_ms)
        self._slow_strikes_limit = max(1, int(slow_strikes_limit))
        self._slow_strikes = 0
        self.tripped = False

    def record(self, elapsed_ms: float) -> bool:
        if float(elapsed_ms) > self._budget_ms:
            self._slow_strikes += 1
            if self._slow_strikes >= self._slow_strikes_limit:
                self.tripped = True
        else:
            self._slow_strikes = 0
        return self.tripped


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
        self._budget = _AdaptiveBudgetGuard(
            budget_ms=float(config.sky_disc_budget_ms),
            slow_strikes_limit=int(config.sky_disc_slow_strikes_limit),
        )

    @property
    def fallback_black(self) -> bool:
        return self._budget.tripped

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
        if self._budget.record(elapsed_ms):
            self._last_image = None
            return None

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
        """Return a low-res premultiplied QImage ready for SmoothPixmapTransform Plus blit."""
        if float(opacity) <= 0.0:
            return None
        if not ignore_sun_fade and (
            sun_alt_deg is None
            or float(sun_alt_deg)
            > render_molecular_cloud_overlay.MOLECULAR_CLOUD_MAX_SUN_ALT_DEG
        ):
            return None
        asset = render_molecular_cloud_overlay.load_diffuse_sky_asset(source)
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

        rgb = render_molecular_cloud_overlay.sample_diffuse_sky_rgb_from_matrix(
            data,
            bands,
            altaz_vectors=grid.altaz_vectors,
            icrs_to_altaz=icrs_to_altaz,
        )
        rgb = render_molecular_cloud_overlay.apply_diffuse_sky_tone_mapping(rgb, bands)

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
        self._budget = _AdaptiveBudgetGuard(
            budget_ms=float(config.ground_budget_ms),
            slow_strikes_limit=int(config.ground_slow_strikes_limit),
        )

    @property
    def locked_fixed(self) -> bool:
        return self._budget.tripped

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
        self._budget.record(elapsed_ms)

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
        self.trail_buffer = TimelapseTrailBuffer(config=config)
        self.star_style_cache = TimelapseStarStyleCache()
        self._frame_image: QImage | None = None
        self._static_bg_key: tuple[object, ...] | None = None
        self._static_bg_image: QImage | None = None
        self._sky_base_key: tuple[object, ...] | None = None
        self._sky_base_image: QImage | None = None
        self._guides_key: tuple[object, ...] | None = None
        self._guides_image: QImage | None = None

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
                float(sun_altaz[0])
                / max(0.25, float(self.config.sky_disc_sun_alt_step_deg))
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
    """Render one complete timelapse preview frame using the afterimage trail buffer."""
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

    # 2. Cached sky disc + Earth guide + night lights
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

    # 5. Cached guides
    guides_img = render_state.get_or_build_guides_layer(
        frame=frame,
        scene=scene,
        style=style,
        hud=hud,
    )
    painter.drawImage(0, 0, guides_img)

    # 6. Adaptive ground foreground (terrain ridges, water, roads, urban outlines)
    ground_image = render_state.ground_cache.render(
        frame=frame,
        scene=scene,
        style=style,
        hud=hud,
    )
    painter.drawImage(0, 0, ground_image)

    # 7. Afterimage trail buffer (stars + Sun/Moon/planet centerlines)
    trail_opacity_scale = (
        SIMPLIFIED_STAR_TRAIL_ALPHA_SCALE if simplified_view_active else 1.0
    )
    star_style_plan = render_state.star_style_cache.get_or_build(
        session=session,
        celestial_data=scene.celestial_data,
        style=style,
        line_width_scale=line_width_scale,
        opacity_scale=trail_opacity_scale,
    )
    trail_image = render_state.trail_buffer.update_and_get_image(
        session=session,
        celestial_data=scene.celestial_data,
        frame=frame,
        style=style,
        current_planets=scene.dynamic_planets or scene.celestial_data.planets,
        line_width_scale=line_width_scale,
        opacity_scale=trail_opacity_scale,
        star_style_plan=star_style_plan,
    )
    painter.drawImage(0, 0, trail_image)

    # 8. Star bodies at t_now matching normal star sizing & shapes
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
            star_style_plan=star_style_plan,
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
