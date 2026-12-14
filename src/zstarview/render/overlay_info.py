import math
from collections.abc import Callable
from typing import Any

from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QFont, QFontMetrics, QPainter, QPen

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
    static_line_groups = [
        [
            wrapped_line
            for wrapped_line in wrap_text_lines(
                line,
                text_font,
                float(viewport_width) - 2.0 * line_spacing,
            )
        ]
        for line in format_overlay_info_lines(
            celestial_data,
            viewer_data,
            vmag_limit,
            time_suffix=time_suffix,
        )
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

    def print_line(message: str, spacing: float) -> None:
        nonlocal line_y
        line_y += spacing
        draw_outlined_text_func(
            painter,
            message,
            QPointF(line_x, line_y),
            text_font,
            style=text_style,
        )

    if draw_static_info:
        first_line = True
        for group in static_line_groups:
            for wrapped_index, line in enumerate(group):
                if first_line:
                    first_line = False
                else:
                    print_line(
                        line,
                        float(wrapped_line_height if wrapped_index else line_height),
                    )
                    continue
                draw_outlined_text_func(
                    painter,
                    line,
                    QPointF(line_x, line_y),
                    text_font,
                    style=text_style,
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
        painter.setPen(QPen(text_color, 2))
        painter.setBrush(Qt.BrushStyle.NoBrush)
        painter.drawEllipse(pos, 10, 10)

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
