from __future__ import annotations

from PySide6.QtCore import QRect
from PySide6.QtGui import QColor, QFont, QImage, QPainter

from zstarview.paths import THEME_STYLES_BY_PRESET
from zstarview.render import overlay_info as render_overlay_info
from zstarview.render import text as render_text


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
