"""Time-of-day marker drawn in the HUD-free corner of the viewport."""

from __future__ import annotations

from PySide6.QtCore import QPointF, QRect, QRectF, Qt
from PySide6.QtGui import QColor, QPainter, QPainterPath, QPen

TIME_OF_DAY_MARKER_SIZE_PX = 28.0
TIME_OF_DAY_MARKER_MARGIN_PX = 4.0
TIME_OF_DAY_MARKER_OPACITY = 0.7
TIME_OF_DAY_MARKER_CORNER_RADIUS_PX = 4.0
TIME_OF_DAY_MARKER_RIM_RGBA = (204, 218, 236, 58)


def _corner_sector_path(
    left: float,
    anchor_y: float,
    *,
    radius: float,
    corner_radius: float,
    bottom_left: bool,
) -> QPainterPath:
    """Build a rounded-corner quarter-circle sector tucked into the left corner."""
    cr = max(0.0, min(corner_radius, radius * 0.35))
    path = QPainterPath()
    arc_box = QRectF(left - radius, anchor_y - radius, radius * 2.0, radius * 2.0)
    if bottom_left:
        # Bottom-left corner: curves up-right from (left, anchor_y - r) to (left + r, anchor_y)
        path.moveTo(QPointF(left + cr, anchor_y))
        path.lineTo(QPointF(left + radius, anchor_y))
        path.arcTo(arc_box, 0.0, 90.0)
        path.lineTo(QPointF(left, anchor_y - cr))
        if cr > 0.0:
            path.quadTo(QPointF(left, anchor_y), QPointF(left + cr, anchor_y))
        path.closeSubpath()
    else:
        # Top-left corner: curves down-right from (left + r, anchor_y) to (left, anchor_y + r)
        path.moveTo(QPointF(left + cr, anchor_y))
        path.lineTo(QPointF(left + radius, anchor_y))
        path.arcTo(arc_box, 0.0, -90.0)
        path.lineTo(QPointF(left, anchor_y + cr))
        if cr > 0.0:
            path.quadTo(QPointF(left, anchor_y), QPointF(left + cr, anchor_y))
        path.closeSubpath()
    return path


def draw_time_of_day_marker(
    painter: QPainter,
    viewport_rect: QRect,
    *,
    bottom_left: bool,
    tint_rgba: tuple[int, int, int, int],
) -> None:
    """Draw a curved corner-arc time-of-day indicator in the HUD-free left corner."""
    left = float(viewport_rect.left()) + TIME_OF_DAY_MARKER_MARGIN_PX
    top = float(viewport_rect.top()) + TIME_OF_DAY_MARKER_MARGIN_PX
    bottom = float(viewport_rect.bottom()) - TIME_OF_DAY_MARKER_MARGIN_PX
    anchor_y = bottom if bottom_left else top
    radius = TIME_OF_DAY_MARKER_SIZE_PX
    sector_path = _corner_sector_path(
        left,
        anchor_y,
        radius=radius,
        corner_radius=TIME_OF_DAY_MARKER_CORNER_RADIUS_PX,
        bottom_left=bottom_left,
    )

    painter.save()
    painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
    color = QColor(*tint_rgba)
    color.setAlpha(round(color.alpha() * TIME_OF_DAY_MARKER_OPACITY))
    painter.setPen(Qt.PenStyle.NoPen)
    painter.setBrush(color)
    painter.drawPath(sector_path)

    # Subtle optical bezel rim along the sector perimeter so even midnight
    # reads as an intentional instrument gauge rather than a dark cutout.
    rim_pen = QPen(QColor(*TIME_OF_DAY_MARKER_RIM_RGBA), 1.0)
    rim_pen.setCosmetic(True)
    painter.setPen(rim_pen)
    painter.setBrush(Qt.BrushStyle.NoBrush)
    painter.drawPath(sector_path)
    painter.restore()
