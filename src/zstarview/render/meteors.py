from __future__ import annotations

import math
from datetime import datetime, timedelta, timezone
from typing import Any

import astropy.time
from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QFont, QPainter, QPolygonF

from ..astro import altaz_to_normalized_xy
from ..meteors.types import MeteorTrail
from ..types import ScreenGeometry, ViewerData
from .geometry import normalized_to_screen_xy
from .text import (
    ResolvedTextStyle,
    _rect_overlap_count,
    _text_bounds_at_baseline,
    draw_outlined_text,
)

METEOR_CORE_COLOR = (255, 255, 255)
METEOR_FULL_OPACITY_AGE = timedelta(hours=24)
METEOR_FADE_SPAN = timedelta(hours=72)
METEOR_MIN_OPACITY = 0.3
METEOR_FULL_OPACITY_DISTANCE_KM = 100.0
METEOR_HALF_OPACITY_DISTANCE_KM = 300.0
METEOR_FAR_DISTANCE_OPACITY = 0.5
METEOR_AGE_LABEL_PIXEL_SIZE = 9


def meteor_age_opacity(beginning_utc: datetime, display_time_utc: datetime) -> float:
    beginning = _utc(beginning_utc)
    display = _utc(display_time_utc)
    age = display - beginning
    if age < timedelta(0):
        return 0.0
    fade_age = age - METEOR_FULL_OPACITY_AGE
    if fade_age <= timedelta(0):
        return 1.0
    fade_span_seconds = METEOR_FADE_SPAN.total_seconds()
    faded = 1.0 - (1.0 - METEOR_MIN_OPACITY) * (fade_age.total_seconds() / fade_span_seconds)
    return max(METEOR_MIN_OPACITY, faded)


def meteor_age_label(beginning_utc: datetime, display_time_utc: datetime) -> str:
    """Return the compact signed hour age label for a meteor trail."""
    age_hours = int((_utc(display_time_utc) - _utc(beginning_utc)).total_seconds() // 3600)
    return f"{-age_hours:+d}h"


def meteor_distance_opacity(closest_surface_distance_km: float | None) -> float:
    """Fade trails from full opacity at 100 km to half at 300 km."""
    if closest_surface_distance_km is None:
        return 1.0
    distance_km = max(0.0, float(closest_surface_distance_km))
    fade_span_km = METEOR_HALF_OPACITY_DISTANCE_KM - METEOR_FULL_OPACITY_DISTANCE_KM
    fade_fraction = min(
        1.0,
        max(0.0, (distance_km - METEOR_FULL_OPACITY_DISTANCE_KM) / fade_span_km),
    )
    return 1.0 - (1.0 - METEOR_FAR_DISTANCE_OPACITY) * fade_fraction


def meteor_rank_opacity(index: int, count: int, max_display_trails: int) -> float:
    """Return an opacity multiplier for a trail ordered newest to oldest."""
    trail_count = max(0, int(count))
    if trail_count <= 1:
        return 1.0
    limit = max(0, int(max_display_trails))
    reference_count = trail_count if limit == 0 else min(trail_count, limit)
    denominator = float(limit or reference_count)
    oldest_opacity = 0.5 + 0.5 * max(0.0, (denominator - reference_count) / denominator)
    position = min(max(0, int(index)), trail_count - 1) / float(trail_count - 1)
    return 1.0 + (oldest_opacity - 1.0) * position


def _resolve_meteor_label_font(
    painter: QPainter,
    text_font: QFont | None,
) -> QFont:
    if text_font is not None:
        font = QFont(text_font)
    else:
        painter_font = getattr(painter, "font", None)
        font = QFont(painter_font()) if callable(painter_font) else QFont("Sans Serif")
    font.setPixelSize(METEOR_AGE_LABEL_PIXEL_SIZE)
    font.setWeight(QFont.Weight.Normal)
    return font


def draw_meteor_trails(
    painter: QPainter,
    geometry: ScreenGeometry,
    *,
    viewer_data: ViewerData,
    trails: tuple[MeteorTrail, ...] | None,
    time_obj: astropy.time.Time | None,
    opacity: float = 1.0,
    max_display_trails: int = 100,
    core_color: tuple[int, int, int] = METEOR_CORE_COLOR,
    label_color: tuple[int, int, int] | None = None,
    text_font: QFont | None = None,
    label_candidates: list[dict[str, Any]] | None = None,
) -> None:
    if not trails or time_obj is None or opacity <= 0.0:
        return
    display_time_utc = time_obj.to_datetime(timezone=timezone.utc)
    label_font = _resolve_meteor_label_font(painter, text_font)
    local_reservations: list[QRectF] = []
    painter.save()
    try:
        for index, trail in enumerate(trails):
            alpha = (
                meteor_age_opacity(trail.beginning_utc, display_time_utc)
                * meteor_distance_opacity(trail.closest_surface_distance_km)
                * meteor_rank_opacity(index, len(trails), max_display_trails)
                * opacity
            )
            if alpha <= 0.0:
                continue
            points = []
            for alt, az in (
                (trail.begin_alt_deg, trail.begin_az_deg),
                (trail.end_alt_deg, trail.end_az_deg),
            ):
                nx, ny = altaz_to_normalized_xy(
                    float(alt),
                    float(az),
                    viewer_data.view_center,
                    edge_fov_deg=viewer_data.edge_fov_deg,
                )
                x, y = normalized_to_screen_xy(nx, ny, geometry)
                points.append(QPointF(float(x), float(y)))
            _draw_meteor_trail_shape(
                painter,
                points[0],
                points[1],
                color=QColor(*core_color, int(round(255 * alpha))),
                start_half_width=0.8,
                peak_half_width=1.75,
                end_half_width=0.8,
            )
            label_qcolor = QColor(*(label_color or core_color), int(round(255 * alpha)))
            outline_qcolor = QColor(4, 6, 10, int(round(125 * alpha)))
            label_style = ResolvedTextStyle(
                font=label_font,
                text_color=label_qcolor,
                outline_color=outline_qcolor,
                outline_width=1.6,
            )
            label_position = QPointF(points[0].x() + 4.0, points[0].y() - 3.0)
            label_text = meteor_age_label(trail.beginning_utc, display_time_utc)
            if label_candidates is not None:
                label_candidates.append(
                    {
                        "text": label_text,
                        "pos": label_position,
                        "style": label_style,
                        "priority": 80 + index,
                        "hide_on_overlap": True,
                        "allow_shift": False,
                    }
                )
            else:
                rect = _text_bounds_at_baseline(label_text, label_font, label_position)
                if _rect_overlap_count(rect, local_reservations, pad_px=3.0) > 0:
                    continue
                draw_outlined_text(
                    painter,
                    label_text,
                    label_position,
                    label_font,
                    style=label_style,
                )
                local_reservations.append(rect)
    finally:
        painter.restore()


def _utc(value: datetime) -> datetime:
    return value.replace(tzinfo=timezone.utc) if value.tzinfo is None else value.astimezone(timezone.utc)


def _draw_meteor_trail_shape(
    painter: QPainter,
    beginning: QPointF,
    ending: QPointF,
    *,
    color: QColor,
    start_half_width: float,
    peak_half_width: float,
    end_half_width: float,
) -> None:
    dx = float(ending.x()) - float(beginning.x())
    dy = float(ending.y()) - float(beginning.y())
    length = math.hypot(dx, dy)
    if length <= 0.0:
        return

    normal_x = -dy / length
    normal_y = dx / length
    peak_fraction = 0.8
    peak_x = float(beginning.x()) + dx * peak_fraction
    peak_y = float(beginning.y()) + dy * peak_fraction

    polygon = QPolygonF(
        [
            QPointF(
                float(beginning.x()) + normal_x * start_half_width,
                float(beginning.y()) + normal_y * start_half_width,
            ),
            QPointF(peak_x + normal_x * peak_half_width, peak_y + normal_y * peak_half_width),
            QPointF(
                float(ending.x()) + normal_x * end_half_width,
                float(ending.y()) + normal_y * end_half_width,
            ),
            QPointF(peak_x - normal_x * peak_half_width, peak_y - normal_y * peak_half_width),
        ]
    )
    painter.setPen(Qt.PenStyle.NoPen)
    painter.setBrush(color)
    painter.drawPolygon(polygon)
