from collections.abc import Callable
from zoneinfo import ZoneInfo

from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import (
    QColor,
    QPainter,
    QPainterPath,
    QPen,
    QPolygonF,
)

from ..astro import altaz_to_normalized_xy
from ..paths import (
    BACKGROUND_FIELD_OF_VIEW_DEG1,
    BACKGROUND_FIELD_OF_VIEW_DEG2,
    DIRECTIONS,
    GUI_BUTTON_SIZE,
    ThemeStyle,
)
from ..types import CelestialData, ScreenGeometry, ViewerData
from ..utils.location_display import build_location_info_lines

FRAMELESS_WINDOW_BORDER_WIDTH = 24.0
ALT_RING_HIGHLIGHT_ALPHA = 12
ALT_RING_PEN_WIDTH = 1.0
ALT_RING_DIMALT_BRIGHTNESS_THRESHOLD = 64.0
ALT_RING_DIMALT_DARKEN_FACTOR = 0.87
ALT_RING_DIMALT_LIGHTEN_MIX = 0.05
BACKGROUND_OUTSIDE_DISC_OPACITY = 0.8
SKY_DISC_BEZEL_RGBA = (192, 208, 230, 58)
SKY_DISC_BEZEL_WIDTH = 1.0


def dimalt_ring_brightness_score_from_rgba(
    red: int,
    green: int,
    blue: int,
    alpha: int,
) -> float:
    """Return an 8-bit brightness score weighted by alpha."""
    luma = ((77 * int(red)) + (150 * int(green)) + (29 * int(blue))) >> 8
    return float(luma) * float(int(alpha)) / 255.0


def dimalt_ring_pen_color_from_color(color: QColor) -> QColor:
    """Return a dimalt stroke color derived from a sampled QColor."""
    score = dimalt_ring_brightness_score_from_rgba(
        color.red(),
        color.green(),
        color.blue(),
        color.alpha(),
    )
    if score > ALT_RING_DIMALT_BRIGHTNESS_THRESHOLD:
        factor = max(0.0, min(1.0, ALT_RING_DIMALT_DARKEN_FACTOR))
        red = int(round(float(color.red()) * factor))
        green = int(round(float(color.green()) * factor))
        blue = int(round(float(color.blue()) * factor))
    else:
        mix = max(0.0, min(1.0, ALT_RING_DIMALT_LIGHTEN_MIX))
        red = int(round(float(color.red()) + (255.0 - float(color.red())) * mix))
        green = int(round(float(color.green()) + (255.0 - float(color.green())) * mix))
        blue = int(round(float(color.blue()) + (255.0 - float(color.blue())) * mix))
    return QColor(red, green, blue, color.alpha())


def format_overlay_info_lines(
    celestial_data: CelestialData,
    viewer_data: ViewerData,
    vmag_limit: float,
    *,
    include_vmag_limit: bool = False,
    time_suffix: str | None = None,
) -> list[str]:
    """Return the static observation overlay text lines."""

    alt_deg, az_deg = viewer_data.view_center

    def az_to_compass(az: float) -> str:
        names = tuple(DIRECTIONS.keys())
        sector = 360.0 / len(names)
        idx = int(((az % 360.0) + sector / 2.0) // sector) % len(names)
        return names[idx]

    compass = az_to_compass(az_deg)
    deg = "\N{DEGREE SIGN}"

    utc_time = celestial_data.time
    tz_name = viewer_data.timezone_name
    lines: list[str] = []
    try:
        local_tz = ZoneInfo(tz_name)
        local_dt = utc_time.to_datetime(timezone=local_tz)
        time_line = local_dt.strftime("%Y-%m-%d %H:%M:%S %Z")
    except Exception:
        time_line = utc_time.to_datetime().strftime("%Y-%m-%d %H:%M:%S UTC")
    if time_suffix:
        time_line = f"{time_line}  {time_suffix}"
    lines.append(time_line)

    lines = build_location_info_lines(
        viewer_data.city_name,
        viewer_data.lat_deg,
        viewer_data.lon_deg,
        ground_elevation_m=viewer_data.ground_elevation_m,
        location_height_m=viewer_data.location_height_m,
        height_add_m=viewer_data.height_add_m,
    ) + lines
    lines.append(f"Alt {alt_deg:.0f}{deg}  Az {az_deg:.0f}{deg} ({compass})")
    if include_vmag_limit:
        lines.append(f"Vmag limit {vmag_limit:.1f}")
    return lines


def draw_radial_background(
    painter: QPainter,
    rect: QRectF,
    geometry: ScreenGeometry,
    *,
    theme: ThemeStyle,
    edge_fov_deg: float = 90.0,
    content_fov_deg: float = BACKGROUND_FIELD_OF_VIEW_DEG2,
    opaque: bool = False,
    altaz_rings_mode: str = "dimalt",
    view_center: tuple[float, float] = (0.0, 0.0),
) -> None:
    """Draw an opaque black underlay inside the disc and translucent outside it."""
    assert geometry.radius >= 10
    fov_outer = max(float(BACKGROUND_FIELD_OF_VIEW_DEG1), float(content_fov_deg))
    disc_radius = float(
        geometry.radius * (fov_outer / max(1.0e-6, float(edge_fov_deg)))
    )
    outside_alpha = (
        255 if opaque else round(255 * BACKGROUND_OUTSIDE_DISC_OPACITY)
    )
    outside_color = QColor(0, 0, 0, outside_alpha)
    disc_color = QColor(0, 0, 0, 255)
    painter.save()
    painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
    painter.setPen(Qt.PenStyle.NoPen)
    painter.setBrush(outside_color)
    painter.drawRect(rect)
    painter.setBrush(disc_color)
    disc_center = QPointF(float(geometry.center[0]), float(geometry.center[1]))
    painter.drawEllipse(disc_center, disc_radius, disc_radius)
    if altaz_rings_mode == "dimalt":
        draw_altitude_ring_overlay(
            painter,
            geometry,
            view_center=view_center,
            edge_fov_deg=edge_fov_deg,
            content_fov_deg=content_fov_deg,
            ring_color=dimalt_ring_pen_color_from_color(disc_color),
        )
    bezel_pen = QPen(QColor(*SKY_DISC_BEZEL_RGBA), SKY_DISC_BEZEL_WIDTH)
    bezel_pen.setCosmetic(True)
    painter.setPen(bezel_pen)
    painter.setBrush(Qt.BrushStyle.NoBrush)
    painter.drawEllipse(disc_center, disc_radius + 0.4, disc_radius + 0.4)
    painter.restore()


def draw_altitude_ring_overlay(
    painter: QPainter,
    geometry: ScreenGeometry,
    *,
    view_center: tuple[float, float],
    edge_fov_deg: float = 90.0,
    content_fov_deg: float = BACKGROUND_FIELD_OF_VIEW_DEG2,
    ring_color: QColor | None = None,
    ring_color_for_alt_deg: Callable[[float], QColor | None] | None = None,
) -> None:
    """Overlay subtle altitude rings clipped to the sky disc."""
    _apply_background_altitude_ring_highlights(
        painter,
        geometry,
        view_center=view_center,
        edge_fov_deg=edge_fov_deg,
        content_fov_deg=content_fov_deg,
        ring_color=ring_color,
        ring_color_for_alt_deg=ring_color_for_alt_deg,
    )


def sample_background_disc_edge_color(
    rect: QRectF,
    geometry: ScreenGeometry,
    *,
    theme: ThemeStyle,
    edge_fov_deg: float = 90.0,
    content_fov_deg: float = BACKGROUND_FIELD_OF_VIEW_DEG2,
    opaque: bool = False,
) -> QColor:
    """Return the black fill color and alpha used outside the sky disc."""
    alpha = 255 if opaque else round(255 * BACKGROUND_OUTSIDE_DISC_OPACITY)
    return QColor(0, 0, 0, alpha)


def _apply_background_altitude_ring_highlights(
    painter: QPainter,
    geometry: ScreenGeometry,
    *,
    view_center: tuple[float, float],
    edge_fov_deg: float,
    content_fov_deg: float,
    ring_color: QColor | None,
    ring_color_for_alt_deg: Callable[[float], QColor | None] | None,
) -> None:
    """Overlay subtle Alt-ring highlights clipped to the sky disc."""
    if geometry.radius < 1:
        return

    cx = float(geometry.center[0])
    cy = float(geometry.center[1])
    radius = float(geometry.radius)
    disc_fov = max(float(BACKGROUND_FIELD_OF_VIEW_DEG1), float(content_fov_deg))
    disc_radius = radius * (disc_fov / max(1.0e-6, float(edge_fov_deg)))
    clip_path = QPainterPath()
    clip_path.addEllipse(QPointF(cx, cy), float(disc_radius), float(disc_radius))

    painter.save()
    try:
        painter.setClipPath(clip_path)
        painter.setCompositionMode(QPainter.CompositionMode.CompositionMode_SourceOver)
        for alt_deg in range(30, 90, 30):
            base_color = (
                ring_color_for_alt_deg(float(alt_deg))
                if ring_color_for_alt_deg is not None
                else ring_color
            )
            ring_pen_color = QColor(255, 255, 255) if base_color is None else QColor(base_color)
            ring_pen = QPen(ring_pen_color, ALT_RING_PEN_WIDTH)
            ring_pen.setCosmetic(True)
            ring_pen.setCapStyle(Qt.PenCapStyle.RoundCap)
            ring_pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
            painter.setPen(ring_pen)
            points = QPolygonF()
            az_deg = 0.0
            while az_deg <= 360.0 + 1.0e-6:
                nx, ny = altaz_to_normalized_xy(
                    float(alt_deg),
                    float(az_deg),
                    view_center,
                    edge_fov_deg=edge_fov_deg,
                )
                points.append(QPointF(cx + (nx * radius), cy + (ny * radius)))
                az_deg += 1.0
            painter.drawPolyline(points)
    finally:
        painter.restore()


def draw_window_border(
    painter: QPainter,
    rect: QRectF,
    *,
    theme: ThemeStyle,
    draw_menu_button: bool = True,
) -> None:
    """Draw the menu affordance for the custom window chrome."""
    border_width = FRAMELESS_WINDOW_BORDER_WIDTH
    max_border_width = 0.25 * min(float(rect.width()), float(rect.height()))
    border_width = min(border_width, max_border_width)
    if border_width <= 0.0:
        return

    chrome = theme.window_chrome
    chrome_fill_color = QColor(*chrome.menu_fill_rgba)
    chrome_line_color = QColor(*chrome.menu_icon_rgba)

    top = float(rect.top())
    right = float(rect.right())
    menu_size = float(GUI_BUTTON_SIZE)
    menu_left_edge = right - menu_size + 1.0
    menu_top_edge = top

    painter.save()
    painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
    if draw_menu_button:
        button_rect = QRectF(menu_left_edge, menu_top_edge, menu_size, menu_size)
        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(chrome_fill_color)
        painter.drawRoundedRect(button_rect, 6.0, 6.0)
        rim_pen = QPen(QColor(200, 214, 234, 40), 1.0)
        rim_pen.setCosmetic(True)
        painter.setPen(rim_pen)
        painter.setBrush(Qt.BrushStyle.NoBrush)
        painter.drawRoundedRect(button_rect.adjusted(0.5, 0.5, -0.5, -0.5), 5.5, 5.5)

        quiet_icon_color = QColor(chrome_line_color)
        quiet_icon_color.setAlpha(int(round(quiet_icon_color.alpha() * 0.80)))
        menu_icon_pen = QPen(quiet_icon_color, 1.5)
        menu_icon_pen.setCapStyle(Qt.PenCapStyle.RoundCap)
        painter.setPen(menu_icon_pen)
        menu_left = menu_left_edge + 8.5
        menu_right = menu_left_edge + menu_size - 8.5
        for y in (menu_top_edge + 9.0, menu_top_edge + 14.0, menu_top_edge + 19.0):
            painter.drawLine(QPointF(menu_left, y), QPointF(menu_right, y))
    painter.restore()
