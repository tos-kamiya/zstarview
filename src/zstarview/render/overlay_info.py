import math
from collections.abc import Callable
from typing import Any

from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QFont, QFontMetrics, QPainter, QPen, QRadialGradient

from ..paths import ThemeStyle
from ..satellites.types import SatelliteOverlayPoint
from ..types import (
    CelestialData,
    CelestialObject,
    DeepSkyObject,
    PlanetBody,
    ScreenGeometry,
    ViewerData,
)
from .background import format_overlay_info_lines
from .deep_sky_objects import (
    _DSO_HOVER_SIZE_GAIN,
    DSO_LABEL_TEXT_RGB,
    _dso_ellipse_polygon,
)
from .text import (
    LABEL_COLOR_WHITE_BLEND_AMOUNT,
    ResolvedTextStyle,
    blend_color_toward_white,
    get_text_outline_width,
    get_text_style,
    recolor_text_style,
    resolve_overlay_label_text_style,
    wrap_text_lines,
)

_HUD_VIGNETTE_CENTER_ALPHA = 128
_HUD_VIGNETTE_MID_ALPHA = 84
_HUD_VIGNETTE_OUTER_ALPHA = 24
_HUD_SECONDARY_FONT_SCALE = 0.90
_HUD_TIME_FONT_SCALE = 0.96
_HUD_VIEW_FONT_SCALE = 0.93


def _scaled_hud_font(base_font: QFont, *, scale: float = 1.0, weight: QFont.Weight | None = None) -> QFont:
    font = QFont(base_font)
    if scale != 1.0:
        point_size = font.pointSizeF()
        if point_size > 0.0:
            font.setPointSizeF(max(7.5, point_size * scale))
        else:
            pixel_size = font.pixelSize()
            if pixel_size > 0:
                font.setPixelSize(max(9, int(round(pixel_size * scale))))
    if weight is not None:
        font.setWeight(weight)
    return font


def _resolve_static_hud_line_style(
    base_style: ResolvedTextStyle,
    *,
    group_index: int,
    wrapped_index: int,
    line_text: str,
    group_count: int,
) -> ResolvedTextStyle:
    """Apply subtle typographic hierarchy across observation-info HUD lines."""
    base_color = QColor(base_style.text_color)
    outline_color = QColor(base_style.outline_color)
    # Keep outline subtle and soft; the edge-less vignette carries most contrast.
    if outline_color.alpha() < 118:
        outline_color.setAlpha(118)
    outline_width = min(float(base_style.outline_width), 2.5)

    is_metadata = line_text.startswith("Lat:") or line_text.startswith("Height:")
    is_view_line = line_text.startswith("Alt ")
    is_title_group = group_index == 0 and not is_metadata and not is_view_line

    if is_title_group and wrapped_index == 0:
        title_color = blend_color_toward_white(base_color, amount=0.48)
        title_color.setAlpha(min(255, int(round(base_color.alpha() * 0.98))))
        return ResolvedTextStyle(
            font=_scaled_hud_font(base_style.font, scale=1.0, weight=QFont.Weight.Medium),
            text_color=title_color,
            outline_color=outline_color,
            outline_width=outline_width,
        )

    if is_title_group and wrapped_index > 0:
        cont_color = blend_color_toward_white(base_color, amount=0.28)
        cont_color.setAlpha(int(round(base_color.alpha() * 0.88)))
        return ResolvedTextStyle(
            font=_scaled_hud_font(base_style.font, scale=_HUD_SECONDARY_FONT_SCALE),
            text_color=cont_color,
            outline_color=outline_color,
            outline_width=max(2.0, outline_width * 0.9),
        )

    if is_metadata:
        meta_color = blend_color_toward_white(base_color, amount=0.14)
        meta_color.setAlpha(int(round(base_color.alpha() * 0.84)))
        meta_outline = QColor(outline_color)
        meta_outline.setAlpha(int(round(outline_color.alpha() * 0.85)))
        return ResolvedTextStyle(
            font=_scaled_hud_font(base_style.font, scale=_HUD_SECONDARY_FONT_SCALE),
            text_color=meta_color,
            outline_color=meta_outline,
            outline_width=max(1.8, outline_width * 0.84),
        )

    if is_view_line:
        view_color = blend_color_toward_white(base_color, amount=0.26)
        view_color.setAlpha(int(round(base_color.alpha() * 0.92)))
        return ResolvedTextStyle(
            font=_scaled_hud_font(base_style.font, scale=_HUD_VIEW_FONT_SCALE),
            text_color=view_color,
            outline_color=outline_color,
            outline_width=outline_width,
        )

    # Time line or remaining primary telemetry line.
    is_time_line = group_index >= max(0, group_count - 2)
    time_color = blend_color_toward_white(base_color, amount=0.34 if is_time_line else 0.18)
    time_color.setAlpha(int(round(base_color.alpha() * 0.95)))
    return ResolvedTextStyle(
        font=_scaled_hud_font(
            base_style.font,
            scale=_HUD_TIME_FONT_SCALE if is_time_line else 1.0,
            weight=QFont.Weight.Medium if is_time_line else None,
        ),
        text_color=time_color,
        outline_color=outline_color,
        outline_width=outline_width,
    )


def _draw_hud_vignette_backing(
    painter: QPainter,
    text_rect: QRectF,
    *,
    theme: ThemeStyle,
) -> None:
    """Draw a soft, edge-less dark gradient behind static HUD text."""
    if not isinstance(painter, QPainter) or text_rect.isEmpty():
        return
    pad_left = 26.0
    pad_right = 56.0
    pad_top = 22.0
    pad_bottom = 26.0
    wash_rect = text_rect.adjusted(-pad_left, -pad_top, pad_right, pad_bottom)
    rx = max(1.0, wash_rect.width() * 0.5)
    ry = max(1.0, wash_rect.height() * 0.5)
    cx = wash_rect.left() + wash_rect.width() * 0.44
    cy = wash_rect.center().y()

    alpha_scale = 0.85 if theme.window_background.flat_background else 1.0
    c_center = QColor(4, 6, 10, int(round(_HUD_VIGNETTE_CENTER_ALPHA * alpha_scale)))
    c_mid = QColor(4, 6, 10, int(round(_HUD_VIGNETTE_MID_ALPHA * alpha_scale)))
    c_outer = QColor(4, 6, 10, int(round(_HUD_VIGNETTE_OUTER_ALPHA * alpha_scale)))
    c_clear = QColor(4, 6, 10, 0)

    painter.save()
    painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
    painter.setPen(Qt.PenStyle.NoPen)
    painter.translate(cx, cy)
    painter.scale(rx, ry)
    grad = QRadialGradient(QPointF(0.0, 0.0), 1.0)
    grad.setColorAt(0.0, c_center)
    grad.setColorAt(0.42, c_mid)
    grad.setColorAt(0.76, c_outer)
    grad.setColorAt(1.0, c_clear)
    painter.setBrush(grad)
    painter.drawEllipse(QPointF(0.0, 0.0), 1.0, 1.0)
    painter.restore()


def _draw_hover_reticle(
    painter: QPainter,
    pos: QPointF,
    color: QColor,
) -> None:
    """Draw a delicate broken-arc telescope reticle around a hovered object."""
    if not isinstance(painter, QPainter):
        painter.setPen(QPen(color, 2))
        painter.setBrush(Qt.BrushStyle.NoBrush)
        painter.drawEllipse(pos, 10, 10)
        return

    radius = 11.5
    tick_outer = 14.0
    arc_rect = QRectF(pos.x() - radius, pos.y() - radius, radius * 2.0, radius * 2.0)
    reticle_color = blend_color_toward_white(color, amount=0.35)
    reticle_color.setAlpha(235)
    tick_color = QColor(reticle_color)
    tick_color.setAlpha(175)

    painter.save()
    painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
    painter.setBrush(Qt.BrushStyle.NoBrush)

    arc_pen = QPen(reticle_color, 1.25)
    arc_pen.setCosmetic(True)
    arc_pen.setCapStyle(Qt.PenCapStyle.RoundCap)
    painter.setPen(arc_pen)
    span_deg = 52.0
    for center_deg in (45.0, 135.0, 225.0, 315.0):
        start_deg = center_deg - span_deg * 0.5
        painter.drawArc(arc_rect, int(round(start_deg * 16.0)), int(round(span_deg * 16.0)))

    tick_pen = QPen(tick_color, 1.0)
    tick_pen.setCosmetic(True)
    tick_pen.setCapStyle(Qt.PenCapStyle.RoundCap)
    painter.setPen(tick_pen)
    painter.drawLine(QPointF(pos.x() - tick_outer, pos.y()), QPointF(pos.x() - radius, pos.y()))
    painter.drawLine(QPointF(pos.x() + radius, pos.y()), QPointF(pos.x() + tick_outer, pos.y()))
    painter.drawLine(QPointF(pos.x(), pos.y() - tick_outer), QPointF(pos.x(), pos.y() - radius))
    painter.drawLine(QPointF(pos.x(), pos.y() + radius), QPointF(pos.x(), pos.y() + tick_outer))
    painter.restore()


def draw_overlay_info(
    painter: QPainter,
    geometry: ScreenGeometry,
    celestial_data: CelestialData,
    viewer_data: ViewerData,
    vmag_limit: float,
    highlighted_dso: tuple[DeepSkyObject, QPointF] | None,
    highlighted_object: tuple[CelestialObject, QPointF] | None,
    text_font: QFont,
    highlighted_satellite: tuple[SatelliteOverlayPoint, QPointF] | None = None,
    label_candidates: list[dict[str, Any]] | None = None,
    label_reservations: list[QRectF] | None = None,
    *,
    viewport_rect: Any | None = None,
    bottom_left: bool = False,
    bottom_reserved_height: float = 0.0,
    theme: ThemeStyle,
    draw_static_info: bool = True,
    draw_hover_info: bool = True,
    draw_simplified_satellite_labels: bool = False,
    time_suffix: str | None = None,
    draw_outlined_text_func: Callable[..., None],
    text_bounds_at_baseline_func: Callable[[str, QFont, QPointF], QRectF],
) -> None:
    """
    Draw overlay text information on the screen.

    This includes the current time, location, view direction, magnitude limit,
    and information about any highlighted celestial object.
    """
    text_color, outline_color = get_text_style(theme)
    text_style = ResolvedTextStyle(
        font=text_font,
        text_color=text_color,
        outline_color=outline_color,
        outline_width=get_text_outline_width(theme),
    )

    font_metrics = QFontMetrics(text_font)
    line_spacing = font_metrics.lineSpacing()
    line_height = int(line_spacing * 1.2)
    wrapped_line_height = int(line_spacing)
    line_x = line_spacing
    sample_bounds = font_metrics.tightBoundingRect("Ag")
    viewport_width = 100000
    viewport_height = max(int(geometry.radius * 2), int(geometry.center[1] * 2))
    if viewport_rect is not None:
        try:
            viewport_width = max(1, int(viewport_rect.width()))
            viewport_height = max(1, int(viewport_rect.height()))
        except Exception:
            viewport_width = max(1, viewport_width)
            viewport_height = max(1, viewport_height)
    title_wrap_font = _scaled_hud_font(text_font, scale=1.0, weight=QFont.Weight.Medium)
    raw_info_lines = format_overlay_info_lines(
        celestial_data,
        viewer_data,
        vmag_limit,
        time_suffix=time_suffix,
    )
    static_line_groups = [
        [
            wrapped_line
            for wrapped_line in wrap_text_lines(
                line,
                title_wrap_font if idx == 0 else text_font,
                float(viewport_width) - 2.0 * line_spacing,
            )
        ]
        for idx, line in enumerate(raw_info_lines)
    ]
    static_height = (
        float(max(0, len(static_line_groups) - 1) * line_height)
        + float(
            sum(max(0, len(group) - 1) for group in static_line_groups)
            * wrapped_line_height
        )
    )
    top_margin = float(line_spacing)
    bottom_margin = float(line_spacing) + max(0.0, float(bottom_reserved_height))
    if bottom_left:
        first_line_baseline_y = (
            float(viewport_height)
            - bottom_margin
            - static_height
            - float(sample_bounds.bottom())
        )
    else:
        first_line_baseline_y = top_margin - float(sample_bounds.top())
    line_y = first_line_baseline_y

    if draw_static_info:
        planned_lines: list[tuple[str, QPointF, ResolvedTextStyle]] = []
        first_line = True
        group_count = len(static_line_groups)
        for group_index, group in enumerate(static_line_groups):
            for wrapped_index, line in enumerate(group):
                if first_line:
                    first_line = False
                else:
                    line_y += float(wrapped_line_height if wrapped_index else line_height)
                resolved_line_style = _resolve_static_hud_line_style(
                    text_style,
                    group_index=group_index,
                    wrapped_index=wrapped_index,
                    line_text=line,
                    group_count=group_count,
                )
                planned_lines.append((line, QPointF(line_x, line_y), resolved_line_style))

        if planned_lines:
            bounds_rect: QRectF | None = None
            for line, pos, line_style in planned_lines:
                line_rect = text_bounds_at_baseline_func(line, line_style.font, pos)
                bounds_rect = line_rect if bounds_rect is None else bounds_rect.united(line_rect)
            if bounds_rect is not None:
                _draw_hud_vignette_backing(painter, bounds_rect, theme=theme)
            for line, pos, line_style in planned_lines:
                draw_outlined_text_func(
                    painter,
                    line,
                    pos,
                    line_style.font,
                    style=line_style,
                )

    if draw_hover_info and highlighted_dso:
        dso_obj, _ = highlighted_dso
        major_arcmin = float(dso_obj.get("major_arcmin", 0.0))
        minor_arcmin = float(dso_obj.get("minor_arcmin", 0.0))
        pa_deg = float(dso_obj.get("pa_deg", 0.0))
        alt = float(dso_obj.get("alt", 0.0))
        az = float(dso_obj.get("az", 0.0))
        dso_label_style = recolor_text_style(text_style, DSO_LABEL_TEXT_RGB)
        hover_poly = _dso_ellipse_polygon(
            alt_deg=alt,
            az_deg=az,
            major_arcmin=major_arcmin,
            minor_arcmin=minor_arcmin,
            pa_deg=pa_deg if math.isfinite(pa_deg) else 0.0,
            viewer_data=viewer_data,
            geometry=geometry,
            gain=_DSO_HOVER_SIZE_GAIN,
            samples=60,
        )
        dso_name = str(dso_obj.get("name", "")).strip()
        if dso_name:
            bounds = hover_poly.boundingRect()
            label_pos = QPointF(bounds.right() + 10.0, bounds.top() - 6.0)
            if label_candidates is not None:
                label_candidates.append(
                    {
                        "text": dso_name,
                        "pos": label_pos,
                        "style": dso_label_style,
                        "priority": 20,
                    }
                )
            else:
                draw_outlined_text_func(
                    painter,
                    dso_name,
                    label_pos,
                    text_font,
                    style=dso_label_style,
                )
                if label_reservations is not None:
                    label_reservations.append(
                        text_bounds_at_baseline_func(dso_name, text_font, label_pos)
                    )

    if draw_hover_info and highlighted_object:
        obj, pos = highlighted_object
        _draw_hover_reticle(painter, pos, text_color)

        if not isinstance(obj, PlanetBody):
            name = (
                getattr(obj, "name", "")
                if hasattr(obj, "name")
                else obj.get("name", "")
            )
            label_pos = QPointF(pos.x() + 15, pos.y() - 15)
            if label_candidates is not None:
                label_candidates.append(
                    {
                        "text": str(name),
                        "pos": label_pos,
                        "style": text_style,
                        "priority": 10,
                    }
                )
            else:
                draw_outlined_text_func(
                    painter,
                    name,
                    label_pos,
                    text_font,
                    style=text_style,
                )
                if label_reservations is not None:
                    label_reservations.append(
                        text_bounds_at_baseline_func(str(name), text_font, label_pos)
                    )

    if draw_hover_info and highlighted_satellite and not draw_simplified_satellite_labels:
        satellite, pos = highlighted_satellite
        satellite_name = str(satellite.satellite_name).strip()
        if satellite_name:
            satellite_overlay_style = theme.overlays.satellite
            satellite_style = resolve_overlay_label_text_style(
                theme,
                satellite_overlay_style,
                text_font,
            )
            satellite_label_color = blend_color_toward_white(
                QColor(
                    *(satellite_overlay_style.label_rgb or satellite_overlay_style.rgb)
                ),
                amount=LABEL_COLOR_WHITE_BLEND_AMOUNT,
            )
            satellite_style = recolor_text_style(
                satellite_style,
                (
                    satellite_label_color.red(),
                    satellite_label_color.green(),
                    satellite_label_color.blue(),
                ),
            )
            label_pos = QPointF(pos.x() + 15, pos.y() - 15)
            if label_candidates is not None:
                label_candidates.append(
                    {
                        "text": satellite_name,
                        "pos": label_pos,
                        "style": satellite_style,
                        "priority": 11,
                    }
                )
            else:
                draw_outlined_text_func(
                    painter,
                    satellite_name,
                    label_pos,
                    text_font,
                    style=satellite_style,
                )
                if label_reservations is not None:
                    label_reservations.append(
                        text_bounds_at_baseline_func(
                            satellite_name, text_font, label_pos
                        )
                    )
