"""Qt rendering helpers for the wireframe dinosaur Easter egg."""

from __future__ import annotations

import math
from collections.abc import Sequence

from PySide6.QtCore import QPointF, Qt
from PySide6.QtGui import QColor, QPainter, QPen, QPolygonF

from ..astro import altaz_to_normalized_xy, is_in_fov
from ..gui.dinosaur_mode import CollapsingBuildingState, DinosaurEasterEggSession
from ..types import ScreenGeometry, ViewerData
from .geometry import normalized_to_screen_xy
from .terrain import (
    NEARBY_WALL_FILL_FACTOR_FLOOR,
    NEARBY_WALL_OPACITY_SCALE,
    URBAN_OUTLINE_LAYER_LINE_COLOR,
    URBAN_OUTLINE_NIGHT_ROOF_COLOR,
    WALL_OPACITY_LEVELS,
    OverlayLayerStyle,
    _dampen_alpha_for_narrow_width,
    _urban_outline_display_altitude,
    _urban_outline_fill_alpha,
    _urban_outline_foreground_alpha,
    _urban_outline_foreground_width,
    _viewer_projection_params,
    _wall_opacity_level,
    split_by_gaps,
    urban_roof_rgb,
)

DINOSAUR_WIREFRAME_RGB = URBAN_OUTLINE_LAYER_LINE_COLOR
DINOSAUR_WIREFRAME_ALPHA = 217  # ~85% opacity for crisp white wireframe


def draw_collapsing_buildings(
    painter: QPainter,
    geometry: ScreenGeometry,
    viewer: ViewerData,
    collapsing_buildings: Sequence[CollapsingBuildingState],
    *,
    opacity: float = 0.3,
    fill_opacity_factor: float = 1.0,
    wall_fill_opacity_factor: float = 1.0,
    line_width_scale: float = 1.0,
    layer_style: OverlayLayerStyle | None = None,
    inverted_city: bool = False,
    night_factor: float = 0.0,
) -> None:
    """Draw urban building polylines and walls currently sinking during collapse."""
    if not collapsing_buildings:
        return
    alpha_scale_style = 1.0 if layer_style is None else float(layer_style.alpha_scale)
    layer_opacity = float(opacity) * alpha_scale_style
    if layer_opacity <= 0.0:
        return

    fill_factor = max(0.0, min(1.0, float(fill_opacity_factor)))
    foreground_alpha = _urban_outline_foreground_alpha(layer_opacity)
    wall_opacity_base = (
        foreground_alpha
        * NEARBY_WALL_OPACITY_SCALE
        * max(NEARBY_WALL_FILL_FACTOR_FLOOR, min(1.0, float(wall_fill_opacity_factor)))
    )
    width_scale = float(line_width_scale) * (
        1.0 if layer_style is None else float(layer_style.width_scale)
    )
    layer_rgb = (
        URBAN_OUTLINE_LAYER_LINE_COLOR if layer_style is None else layer_style.rgb
    )
    night_rgb = (
        URBAN_OUTLINE_NIGHT_ROOF_COLOR
        if layer_style is None
        else layer_style.night_rgb
    )
    roof_rgb = urban_roof_rgb(layer_rgb, night_rgb, night_factor)
    view_center, edge_fov_deg, content_fov_deg = _viewer_projection_params(viewer)
    fov_limit = min(175.0, content_fov_deg + 10.0)

    painter.save()
    try:
        for state in collapsing_buildings:
            p = state.progress
            if p >= 1.0:
                continue
            collapse_alpha = max(0.0, 1.0 - (p**1.4))
            if collapse_alpha <= 1.0e-3:
                continue
            sink = p**1.8
            group = state.group
            shake_az = (
                0.18
                * (1.0 - p)
                * math.sin(2.0 * math.pi * 5.0 * state.elapsed_s + group.shake_phase_rad)
            )
            base_alt = group.base_alt_deg

            # 1. Draw collapsing nearby walls (if any) first.
            if not inverted_city and wall_opacity_base > 0.0:
                painter.setPen(Qt.PenStyle.NoPen)
                for entry in group.polylines:
                    if entry.source != "nearby_wall" or len(entry.points) < 3:
                        continue
                    level = _wall_opacity_level(entry)
                    if level <= 0:
                        continue
                    wall_alpha = int(
                        round(
                            255.0
                            * wall_opacity_base
                            * (level / float(WALL_OPACITY_LEVELS))
                            * collapse_alpha
                        )
                    )
                    if wall_alpha <= 0:
                        continue
                    screen_pts: list[QPointF] = []
                    valid = True
                    for alt, az in entry.points:
                        alt_now = float(alt) - (float(alt) - base_alt) * sink
                        az_now = (float(az) + shake_az) % 360.0
                        display_alt = _urban_outline_display_altitude(
                            alt_now, inverted_city=inverted_city
                        )
                        if not is_in_fov(
                            display_alt, az_now, view_center, fov_deg=fov_limit
                        ):
                            valid = False
                            break
                        nx, ny = altaz_to_normalized_xy(
                            display_alt,
                            az_now,
                            view_center,
                            edge_fov_deg=edge_fov_deg,
                        )
                        sx, sy = normalized_to_screen_xy(nx, ny, geometry)
                        screen_pts.append(QPointF(sx, sy))
                    if not valid or len(screen_pts) < 3:
                        continue
                    wall_color = QColor(*layer_rgb, wall_alpha)
                    painter.setBrush(wall_color)
                    painter.drawPolygon(QPolygonF(screen_pts))

            # 2. Draw collapsing roof/outline polylines.
            roof_fill_alpha = int(
                round(_urban_outline_fill_alpha(layer_opacity) * fill_factor * collapse_alpha)
            )
            for entry in group.polylines:
                if entry.source == "nearby_wall" or len(entry.points) < 2:
                    continue
                fg_width = _urban_outline_foreground_width(
                    float(entry.distance_km), width_scale=width_scale
                )
                fg_alpha = int(
                    round(
                        255.0
                        * _dampen_alpha_for_narrow_width(foreground_alpha, fg_width)
                        * collapse_alpha
                    )
                )
                if fg_alpha <= 0:
                    continue
                pen = QPen(QColor(*roof_rgb, fg_alpha), fg_width, Qt.PenStyle.SolidLine)
                pen.setCosmetic(True)
                pen.setCapStyle(Qt.PenCapStyle.RoundCap)
                pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)

                norm_pts: list[tuple[float, float]] = []
                for alt, az in entry.points:
                    alt_now = float(alt) - (float(alt) - base_alt) * sink
                    az_now = (float(az) + shake_az) % 360.0
                    display_alt = _urban_outline_display_altitude(
                        alt_now, inverted_city=inverted_city
                    )
                    if display_alt < -60.0 or not is_in_fov(
                        display_alt, az_now, view_center, fov_deg=content_fov_deg
                    ):
                        if len(norm_pts) >= 2:
                            _draw_collapsing_fragments(
                                painter,
                                norm_pts,
                                geometry=geometry,
                                pen=pen,
                                fill_color=QColor(*roof_rgb, roof_fill_alpha),
                            )
                        norm_pts = []
                        continue
                    nx, ny = altaz_to_normalized_xy(
                        display_alt,
                        az_now,
                        view_center,
                        edge_fov_deg=edge_fov_deg,
                    )
                    norm_pts.append((nx, ny))
                if len(norm_pts) >= 2:
                    _draw_collapsing_fragments(
                        painter,
                        norm_pts,
                        geometry=geometry,
                        pen=pen,
                        fill_color=QColor(*roof_rgb, roof_fill_alpha),
                    )
    finally:
        painter.restore()


def _draw_collapsing_fragments(
    painter: QPainter,
    norm_pts: list[tuple[float, float]],
    *,
    geometry: ScreenGeometry,
    pen: QPen,
    fill_color: QColor,
) -> None:
    fragments = split_by_gaps(norm_pts) if len(norm_pts) > 2 else [norm_pts]
    for frag in fragments:
        if len(frag) < 2:
            continue
        screen_pts = [
            QPointF(*normalized_to_screen_xy(nx, ny, geometry)) for nx, ny in frag
        ]
        if len(screen_pts) >= 3 and fill_color.alpha() > 0:
            first = screen_pts[0]
            last = screen_pts[-1]
            if math.hypot(first.x() - last.x(), first.y() - last.y()) <= 2.5:
                painter.setPen(Qt.PenStyle.NoPen)
                painter.setBrush(fill_color)
                painter.drawPolygon(QPolygonF(screen_pts))
        painter.setPen(pen)
        painter.setBrush(Qt.BrushStyle.NoBrush)
        painter.drawPolyline(QPolygonF(screen_pts))


def draw_wireframe_dinosaur(
    painter: QPainter,
    geometry: ScreenGeometry,
    viewer: ViewerData,
    session: DinosaurEasterEggSession,
    *,
    inverted_city: bool = False,
) -> None:
    """Draw the white 3D wireframe dinosaur projected onto the sky dome."""
    if not session.dinosaur_visible:
        return
    altaz_segments = session.current_dinosaur_altaz_segments()
    if not altaz_segments:
        return

    view_center, edge_fov_deg, content_fov_deg = _viewer_projection_params(viewer)
    fov_limit = min(175.0, content_fov_deg + 10.0)
    dist_m = max(100.0, session.current_dinosaur_distance_m())
    line_width = max(1.0, min(2.4, 1.1 + 180.0 / dist_m))

    painter.save()
    try:
        pen = QPen(
            QColor(*DINOSAUR_WIREFRAME_RGB, DINOSAUR_WIREFRAME_ALPHA),
            line_width,
            Qt.PenStyle.SolidLine,
        )
        pen.setCosmetic(True)
        pen.setCapStyle(Qt.PenCapStyle.RoundCap)
        pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
        painter.setPen(pen)
        painter.setBrush(Qt.BrushStyle.NoBrush)

        for (alt0, az0), (alt1, az1) in altaz_segments:
            d_alt0 = _urban_outline_display_altitude(alt0, inverted_city=inverted_city)
            d_alt1 = _urban_outline_display_altitude(alt1, inverted_city=inverted_city)
            if not (
                is_in_fov(d_alt0, az0, view_center, fov_deg=fov_limit)
                and is_in_fov(d_alt1, az1, view_center, fov_deg=fov_limit)
            ):
                continue
            nx0, ny0 = altaz_to_normalized_xy(
                d_alt0, az0, view_center, edge_fov_deg=edge_fov_deg
            )
            nx1, ny1 = altaz_to_normalized_xy(
                d_alt1, az1, view_center, edge_fov_deg=edge_fov_deg
            )
            sx0, sy0 = normalized_to_screen_xy(nx0, ny0, geometry)
            sx1, sy1 = normalized_to_screen_xy(nx1, ny1, geometry)
            painter.drawLine(QPointF(sx0, sy0), QPointF(sx1, sy1))
    finally:
        painter.restore()
