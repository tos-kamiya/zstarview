from __future__ import annotations

from datetime import datetime, timedelta, timezone

import astropy.time
from PySide6.QtCore import QPointF, QRect, QRectF
from PySide6.QtGui import QColor, QFont, QIcon, QImage, QPainter
from PySide6.QtWidgets import QApplication

from zstarview.gui import window_actions as window_actions_module
from zstarview.gui import window_widgets as window_widgets_module
from zstarview.meteors.types import MeteorTrail
from zstarview.paths import THEME_STYLES_BY_PRESET
from zstarview.render import background as render_background
from zstarview.render import guides as render_guides
from zstarview.render import meteors as render_meteors
from zstarview.render import overlay_info as render_overlay_info
from zstarview.render import text as render_text
from zstarview.render import time_of_day_marker as render_time_of_day_marker
from zstarview.types import ScreenGeometry, ViewerData

_app = QApplication.instance() or QApplication([])


def test_parse_status_line_segments_maps_icons_and_states() -> None:
    bar = "\u23ae"
    line = (
        f"{bar} \u25b3 cache {bar} W 12+3 {bar} \U0001f093 PLATEAU 42 {bar} "
        f"\u2601 HIMAWARI downloading {bar} TC failed {bar} \u2708 --- {bar}"
    )

    segments = render_text._parse_status_line_segments(line)
    assert segments is not None
    assert [(seg.icon_key, seg.text, seg.state) for seg in segments] == [
        ("terrain", "cache", "normal"),
        ("water", "12+3", "normal"),
        ("urban", "PLATEAU 42", "normal"),
        ("cloud", "HIMAWARI downloading", "active"),
        ("cyclone", "failed", "warn"),
        ("aircraft", "---", "hidden"),
    ]


def test_parse_status_line_segments_returns_none_without_separator() -> None:
    assert render_text._parse_status_line_segments("plain status text") is None


def test_draw_status_line_text_renders_vector_icons_without_error() -> None:
    bar = "\u23ae"
    message = (
        f"{bar} \u25b3 cache {bar} W 1+2 {bar} R 10 {bar} \U0001f093 PLATEAU 5 {bar}\n"
        f"{bar} \u2601 G19 downloading {bar} \u2602 Open Meteo 12:00Z {bar} "
        f"TC none {bar} \U0001f6f0 01:00Z {bar} \u2708 --- {bar} M 3, 2h ago {bar}"
    )
    img = QImage(500, 120, QImage.Format.Format_ARGB32_Premultiplied)
    img.fill(QColor(0, 0, 0, 255))
    painter = QPainter(img)
    try:
        render_text._draw_status_line_text(
            painter,
            message,
            QFont("Sans Serif", 8),
            QRect(0, 0, 500, 120),
            theme=THEME_STYLES_BY_PRESET["night"],
        )
    finally:
        painter.end()

    # Confirm pixels were drawn in the bottom-left area.
    non_black = sum(
        1
        for x in range(10, 220, 4)
        for y in range(80, 118, 2)
        if img.pixelColor(x, y).red() > 20 or img.pixelColor(x, y).blue() > 20
    )
    assert non_black > 0


def test_static_hud_line_style_creates_title_and_metadata_hierarchy() -> None:
    theme = THEME_STYLES_BY_PRESET["night"]
    base_font = QFont("Sans Serif", 11)
    base_style = render_text.resolve_text_style(theme, base_font)

    title_style = render_overlay_info._resolve_static_hud_line_style(
        base_style,
        group_index=0,
        wrapped_index=0,
        line_text="t/Tokyo Skytree",
        group_count=5,
    )
    meta_style = render_overlay_info._resolve_static_hud_line_style(
        base_style,
        group_index=1,
        wrapped_index=0,
        line_text="Lat: 35.71, Lon: 139.81",
        group_count=5,
    )

    assert title_style.font.weight() > meta_style.font.weight()
    assert title_style.font.pointSizeF() > meta_style.font.pointSizeF()
    assert title_style.text_color.alpha() > meta_style.text_color.alpha()


def test_time_of_day_marker_draws_curved_corner_sector_in_both_corners() -> None:
    for bottom_left in (False, True):
        img = QImage(120, 120, QImage.Format.Format_ARGB32_Premultiplied)
        img.fill(QColor(0, 0, 0, 255))
        painter = QPainter(img)
        try:
            render_time_of_day_marker.draw_time_of_day_marker(
                painter,
                QRect(0, 0, 120, 120),
                bottom_left=bottom_left,
                tint_rgba=(180, 120, 80, 255),
            )
        finally:
            painter.end()

        sample_y = 108 if bottom_left else 12
        opp_y = 12 if bottom_left else 108
        assert img.pixelColor(12, sample_y).red() > 80
        assert img.pixelColor(12, opp_y).red() == 0
        # Outside the quarter-circle arc (distance ~32px > radius 28px) stays dark.
        far_y = 115 - 23 if bottom_left else 4 + 23
        assert img.pixelColor(4 + 23, far_y).red() == 0


def test_radial_background_draws_subtle_disc_bezel() -> None:
    geom = ScreenGeometry(center=(80, 80), radius=60)
    img = QImage(160, 160, QImage.Format.Format_ARGB32_Premultiplied)
    img.fill(0)
    painter = QPainter(img)
    try:
        render_background.draw_radial_background(
            painter,
            QRectF(0.0, 0.0, 160.0, 160.0),
            geom,
            theme=THEME_STYLES_BY_PRESET["night"],
            edge_fov_deg=90.0,
            content_fov_deg=105.0,
            altaz_rings_mode="off",
        )
    finally:
        painter.end()

    # disc_radius = 60 * (105 / 90) = 70.0 -> rim sits at x = 80 + 70 = 150.
    rim_blue = max(img.pixelColor(x, 80).blue() for x in (149, 150, 151))
    assert rim_blue > 15
    assert img.pixelColor(80, 80).blue() == 0


def test_resize_grip_draws_dual_parallel_diagonals() -> None:
    img = QImage(30, 30, QImage.Format.Format_ARGB32_Premultiplied)
    img.fill(0)
    painter = QPainter(img)
    try:
        window_widgets_module._draw_resize_grip_marker(painter, QRect(0, 0, 30, 30))
    finally:
        painter.end()

    # Outer diagonal (x + y = 30) and inner parallel diagonal (x + y = 36).
    assert img.pixelColor(16, 14).alpha() > 0
    assert img.pixelColor(18, 18).alpha() > 0


def test_mode_status_indicator_renders_dark_pill_with_light_text() -> None:
    img = QImage(320, 120, QImage.Format.Format_ARGB32_Premultiplied)
    img.fill(QColor(0, 0, 0, 255))
    painter = QPainter(img)
    try:
        render_text._draw_mode_status_line_text(
            painter,
            "Inverted City",
            QFont("Sans Serif", 8),
            QRect(0, 0, 320, 120),
            theme=THEME_STYLES_BY_PRESET["night"],
            below_message="line1\nline2",
        )
    finally:
        painter.end()

    # Confirm bright pill text/dot pixels were painted above the status lines.
    bright_pixels = sum(
        1
        for x in range(10, 140, 2)
        for y in range(40, 95, 2)
        if img.pixelColor(x, y).red() > 180 and img.pixelColor(x, y).blue() > 180
    )
    assert bright_pixels > 0


def test_checkable_layer_icon_encodes_layer_color_and_checked_state() -> None:
    icon = window_actions_module._build_checkable_layer_icon((122, 226, 240))
    assert icon is not None
    on_img = icon.pixmap(16, 16, QIcon.Mode.Normal, QIcon.State.On).toImage()
    off_img = icon.pixmap(16, 16, QIcon.Mode.Normal, QIcon.State.Off).toImage()

    # Checked badge is filled with the cyan layer color; unchecked center is dark.
    on_fill_pixels = sum(
        1
        for x in range(on_img.width())
        for y in range(on_img.height())
        if on_img.pixelColor(x, y).blue() > 180 and on_img.pixelColor(x, y).alpha() > 180
    )
    off_fill_pixels = sum(
        1
        for x in range(off_img.width())
        for y in range(off_img.height())
        if off_img.pixelColor(x, y).blue() > 180 and off_img.pixelColor(x, y).alpha() > 180
    )
    assert on_fill_pixels > off_fill_pixels
    assert "QMenu" in window_actions_module._dark_menu_stylesheet()
    assert "QMenuBar" in window_actions_module._dark_menu_bar_stylesheet()


def test_direction_labels_distinguish_cardinal_and_intercardinal_styles(monkeypatch) -> None:
    captured: dict[str, tuple[float, int, float]] = {}

    def _capture(_painter, label, pos, _font, style=None, **_kwargs) -> None:
        assert style is not None
        captured[label] = (
            style.font.pointSizeF(),
            style.text_color.alpha(),
            float(pos.y()),
        )

    monkeypatch.setattr(render_guides, "draw_outlined_text", _capture)

    img = QImage(400, 400, QImage.Format.Format_ARGB32_Premultiplied)
    img.fill(0)
    painter = QPainter(img)
    try:
        render_guides.draw_direction_labels(
            painter,
            ScreenGeometry(center=(200, 200), radius=160),
            ViewerData(
                location=(35.0, 139.0),
                timezone_name="Asia/Tokyo",
                city_name="Tokyo",
                view_center=(5.0, 180.0),
                edge_fov_deg=90.0,
                content_fov_deg=115.0,
            ),
            QFont("Sans Serif", 11),
            theme=THEME_STYLES_BY_PRESET["night"],
        )
    finally:
        painter.end()

    assert "S" in captured and "SW" in captured
    cardinal_pt, cardinal_alpha, _ = captured["S"]
    inter_pt, inter_alpha, _ = captured["SW"]
    assert cardinal_pt > inter_pt
    assert cardinal_alpha > inter_alpha


def test_meteor_trails_route_labels_through_candidates_and_avoid_overlap(
    monkeypatch,
) -> None:
    now = datetime(2026, 12, 27, 12, 0, tzinfo=timezone.utc)
    trails = (
        MeteorTrail(
            trajectory_id="m1",
            beginning_utc=now - timedelta(hours=2),
            begin_alt_deg=30.0,
            begin_az_deg=180.0,
            end_alt_deg=24.0,
            end_az_deg=176.0,
            peak_abs_magnitude=-1.0,
            shower_code="GEM",
            closest_surface_distance_km=80.0,
        ),
        MeteorTrail(
            trajectory_id="m2",
            beginning_utc=now - timedelta(hours=5),
            begin_alt_deg=30.1,
            begin_az_deg=180.1,
            end_alt_deg=24.1,
            end_az_deg=176.1,
            peak_abs_magnitude=-1.0,
            shower_code="GEM",
            closest_surface_distance_km=90.0,
        ),
    )
    app_font = QFont("Noto Sans", 11)
    candidates: list[dict[str, object]] = []
    img = QImage(400, 400, QImage.Format.Format_ARGB32_Premultiplied)
    img.fill(0)
    painter = QPainter(img)
    try:
        render_meteors.draw_meteor_trails(
            painter,
            ScreenGeometry(center=(200, 200), radius=160),
            viewer_data=ViewerData(
                location=(35.0, 139.0),
                timezone_name="Asia/Tokyo",
                city_name="Tokyo",
                view_center=(20.0, 180.0),
                edge_fov_deg=90.0,
                content_fov_deg=115.0,
            ),
            trails=trails,
            time_obj=astropy.time.Time(now),
            opacity=0.8,
            text_font=app_font,
            label_candidates=candidates,
        )
    finally:
        painter.end()

    assert len(candidates) == 2
    assert candidates[0]["text"] == "-2h"
    assert candidates[0]["hide_on_overlap"] is True
    assert candidates[0]["allow_shift"] is False
    assert candidates[0]["style"].font.family() == app_font.family()

    drawn: list[str] = []
    monkeypatch.setattr(
        render_text,
        "draw_outlined_text",
        lambda _p, text, *_a, **_kw: drawn.append(text),
    )
    painter2 = QPainter(img)
    try:
        render_text._draw_label_candidates(painter2, candidates, app_font)
    finally:
        painter2.end()

    # The overlapping older label (-5h) is cleanly suppressed.
    assert drawn == ["-2h"]


def test_zenith_and_celestial_pole_reticles_have_distinct_geometry() -> None:
    geom = ScreenGeometry(center=(50, 50), radius=40)
    zenith_viewer = ViewerData(
        location=(35.0, 139.0),
        timezone_name="Asia/Tokyo",
        city_name="Tokyo",
        view_center=(90.0, 0.0),
        edge_fov_deg=90.0,
        content_fov_deg=115.0,
    )
    pole_viewer = ViewerData(
        location=(35.0, 139.0),
        timezone_name="Asia/Tokyo",
        city_name="Tokyo",
        view_center=(35.0, 0.0),
        edge_fov_deg=90.0,
        content_fov_deg=115.0,
    )

    zenith_img = QImage(100, 100, QImage.Format.Format_ARGB32_Premultiplied)
    zenith_img.fill(0)
    zp = QPainter(zenith_img)
    try:
        render_guides.draw_zenith_marker(
            zp, geom, zenith_viewer, theme=THEME_STYLES_BY_PRESET["night"]
        )
    finally:
        zp.end()

    pole_img = QImage(100, 100, QImage.Format.Format_ARGB32_Premultiplied)
    pole_img.fill(0)
    pp = QPainter(pole_img)
    try:
        render_guides.draw_celestial_pole_markers(
            pp, geom, pole_viewer, theme=THEME_STYLES_BY_PRESET["night"]
        )
    finally:
        pp.end()

    # Zenith draws orthogonal ticks (e.g. (56, 50)) and leaves diagonals empty.
    assert zenith_img.pixelColor(56, 50).alpha() > 0
    assert zenith_img.pixelColor(54, 54).alpha() == 0
    # Pole draws ring (radius ~3.6) and diagonal ticks (e.g. (54, 54)), leaving (56, 50) empty.
    assert pole_img.pixelColor(54, 54).alpha() > 0
    assert pole_img.pixelColor(56, 50).alpha() == 0


def test_hover_reticle_and_altitude_ring_hairline() -> None:
    assert render_background.ALT_RING_PEN_WIDTH == 1.0
    img = QImage(60, 60, QImage.Format.Format_ARGB32_Premultiplied)
    img.fill(0)
    painter = QPainter(img)
    try:
        render_overlay_info._draw_hover_reticle(
            painter, QPointF(30.0, 30.0), QColor(200, 210, 225)
        )
    finally:
        painter.end()

    # Corner arc hits diagonal (~38, 38) and outward cardinal tick hits (43, 30).
    assert img.pixelColor(38, 38).alpha() > 0
    assert img.pixelColor(43, 30).alpha() > 0
    assert img.pixelColor(30, 30).alpha() == 0
