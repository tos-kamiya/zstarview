from dataclasses import dataclass
from typing import Any

from PySide6.QtCore import QPointF, QRect, QRectF, Qt
from PySide6.QtGui import (
    QColor,
    QFont,
    QFontMetrics,
    QLinearGradient,
    QPainter,
    QPainterPath,
    QPen,
    QPolygonF,
)

from ..paths import OverlayLayerStyle, ThemeStyle

# Shared white-blend amount for object labels that should stay recognizable but quieter.
LABEL_COLOR_WHITE_BLEND_AMOUNT = 0.67

_STATUS_SEPARATOR_BAR = "\u23ae"
_STATUS_ICON_KEY_BY_TOKEN: dict[str, str] = {
    "\u25b3": "terrain",        # △
    "W": "water",
    "R": "road",
    "\U0001f093": "urban",      # 🂓
    "\u2601": "cloud",          # ☁
    "\u2602": "precipitation",  # ☂
    "TC": "cyclone",
    "\U0001f6f0": "satellite",  # 🛰
    "\u2708": "aircraft",       # ✈
    "M": "meteor",
}
_STATUS_ACTIVE_TOKENS = ("downloading", "loading", "projecting", "updating")
_STATUS_WARN_TOKENS = ("failed", "unavailable", "error", "timed out", "not cached")
_STATUS_ACTIVE_RGB = (166, 214, 242)
_STATUS_WARN_RGB = (236, 170, 124)


@dataclass(frozen=True, slots=True)
class ResolvedTextStyle:
    font: QFont
    text_color: QColor
    outline_color: QColor
    outline_width: float


def _qcolor_from_rgba(color: tuple[int, ...]) -> QColor:
    if len(color) == 3:
        return QColor(color[0], color[1], color[2])
    return QColor(color[0], color[1], color[2], color[3])


def blend_color_toward_white(color: QColor, amount: float = 0.1) -> QColor:
    """Blend a color slightly toward white while preserving alpha."""
    t = max(0.0, min(1.0, float(amount)))
    return QColor(
        int(round(color.red() * (1.0 - t) + 255.0 * t)),
        int(round(color.green() * (1.0 - t) + 255.0 * t)),
        int(round(color.blue() * (1.0 - t) + 255.0 * t)),
        color.alpha(),
    )


def _text_bounds_at_baseline(text: str, font: QFont, baseline_pos: QPointF) -> QRectF:
    fm = QFontMetrics(font)
    bounds = fm.tightBoundingRect(text)
    return QRectF(
        baseline_pos.x() + bounds.x(),
        baseline_pos.y() + bounds.y(),
        bounds.width(),
        bounds.height(),
    )


def wrap_text_lines(text: str, font: QFont, max_width: float) -> list[str]:
    """Wrap text to fit a pixel width while preserving explicit line breaks."""
    width = max(1.0, float(max_width))
    metrics = QFontMetrics(font)
    wrapped: list[str] = []
    for source_line in str(text).splitlines() or [""]:
        remaining = source_line
        if not remaining:
            wrapped.append("")
            continue
        while remaining:
            if metrics.horizontalAdvance(remaining) <= width:
                wrapped.append(remaining)
                break
            end = 1
            while end < len(remaining) and metrics.horizontalAdvance(remaining[: end + 1]) <= width:
                end += 1
            break_at = remaining.rfind(" ", 0, end + 1)
            if break_at > 0:
                wrapped.append(remaining[:break_at])
                remaining = remaining[break_at + 1 :].lstrip()
            else:
                wrapped.append(remaining[:end])
                remaining = remaining[end:]
    return wrapped


def status_line_text_lines(text: str) -> list[str]:
    """Split status text only at explicit line breaks."""
    return str(text).splitlines() or [""]


def _rect_overlap_count(rect: QRectF, others: list[QRectF], pad_px: float = 2.0) -> int:
    if not others:
        return 0
    test = rect.adjusted(-pad_px, -pad_px, pad_px, pad_px)
    return sum(
        1
        for other in others
        if test.intersects(other.adjusted(-pad_px, -pad_px, pad_px, pad_px))
    )


def _rects_overlap(rect_a: QRectF, rect_b: QRectF, pad_px: float = 2.0) -> bool:
    return rect_a.adjusted(-pad_px, -pad_px, pad_px, pad_px).intersects(
        rect_b.adjusted(-pad_px, -pad_px, pad_px, pad_px)
    )


def _label_candidate_offsets() -> tuple[tuple[float, float], ...]:
    """Return an ordered search pattern for label placement."""
    offsets = [
        (0.0, 0.0),
        (12.0, 0.0),
        (-12.0, 0.0),
        (0.0, -12.0),
        (0.0, 12.0),
        (20.0, -10.0),
        (-20.0, -10.0),
        (24.0, 0.0),
        (-24.0, 0.0),
        (0.0, -24.0),
        (0.0, 24.0),
        (30.0, -14.0),
        (-30.0, -14.0),
        (30.0, 14.0),
        (-30.0, 14.0),
    ]
    for radius in (42.0, 54.0, 66.0):
        offsets.extend(
            [
                (radius, 0.0),
                (-radius, 0.0),
                (0.0, -radius),
                (0.0, radius),
                (radius, -radius * 0.5),
                (-radius, -radius * 0.5),
                (radius, radius * 0.5),
                (-radius, radius * 0.5),
            ]
        )
    return tuple(offsets)


def _clamp_baseline_pos_to_viewport(
    text: str,
    font: QFont,
    baseline_pos: QPointF,
    viewport: QRectF,
    *,
    margin_px: float = 2.0,
) -> QPointF:
    """Shift baseline position so text bounds stay inside viewport."""
    rect = _text_bounds_at_baseline(text, font, baseline_pos)
    dx = 0.0
    dy = 0.0
    left = viewport.left() + margin_px
    right = viewport.right() - margin_px
    top = viewport.top() + margin_px
    bottom = viewport.bottom() - margin_px

    if rect.left() < left:
        dx += left - rect.left()
    elif rect.right() > right:
        dx -= rect.right() - right

    if rect.top() < top:
        dy += top - rect.top()
    elif rect.bottom() > bottom:
        dy -= rect.bottom() - bottom

    return QPointF(baseline_pos.x() + dx, baseline_pos.y() + dy)


def _label_candidate_layout(
    text: str,
    font: QFont,
    anchor: QPointF,
    viewport: QRectF,
) -> tuple[QPointF, QRectF]:
    baseline_pos = _clamp_baseline_pos_to_viewport(text, font, anchor, viewport)
    rect = _text_bounds_at_baseline(text, font, baseline_pos)
    return baseline_pos, rect


def _cluster_label_candidate_groups(
    items: list[dict[str, Any]],
    *,
    pad_px: float = 2.0,
) -> list[list[int]]:
    if len(items) <= 1:
        return [list(range(len(items)))] if items else []

    parent = list(range(len(items)))

    def find(index: int) -> int:
        root = index
        while parent[root] != root:
            root = parent[root]
        while parent[index] != index:
            parent[index], index = root, parent[index]
        return root

    def union(left: int, right: int) -> None:
        left_root = find(left)
        right_root = find(right)
        if left_root != right_root:
            parent[right_root] = left_root

    for left_index in range(len(items)):
        left_rect = items[left_index]["base_rect"]
        if not isinstance(left_rect, QRectF):
            continue
        for right_index in range(left_index + 1, len(items)):
            right_rect = items[right_index]["base_rect"]
            if not isinstance(right_rect, QRectF):
                continue
            if _rects_overlap(left_rect, right_rect, pad_px=pad_px):
                union(left_index, right_index)

    grouped_indices: dict[int, list[int]] = {}
    for index in range(len(items)):
        root = find(index)
        grouped_indices.setdefault(root, []).append(index)

    ordered_groups: list[list[int]] = []
    seen_roots: set[int] = set()
    for index in range(len(items)):
        root = find(index)
        if root in seen_roots:
            continue
        seen_roots.add(root)
        ordered_groups.append(grouped_indices[root])
    return ordered_groups


def _order_label_candidate_group(
    items: list[dict[str, Any]],
    group: list[int],
) -> list[int]:
    if len(group) <= 1:
        return list(group)

    if any(not bool(items[index].get("allow_shift", True)) for index in group):
        return sorted(
            group,
            key=lambda index: (
                int(items[index]["priority"]),
                int(items[index]["order_index"]),
                index,
            ),
        )

    if len(group) == 2:
        return sorted(
            group,
            key=lambda index: (
                float(items[index]["anchor"].y()),
                int(items[index]["priority"]),
                float(items[index]["anchor"].x()),
                index,
            ),
        )

    cx = sum(float(items[index]["base_rect"].center().x()) for index in group) / float(len(group))
    cy = sum(float(items[index]["base_rect"].center().y()) for index in group) / float(len(group))
    return sorted(
        group,
        key=lambda index: (
            (
                float(items[index]["base_rect"].center().x()) - cx
            )
            ** 2
            + (
                float(items[index]["base_rect"].center().y()) - cy
            )
            ** 2,
            float(items[index]["base_rect"].top()),
            float(items[index]["base_rect"].left()),
            int(items[index]["priority"]),
            index,
        ),
    )


def get_text_style(
    theme: ThemeStyle,
    *,
    status_line: bool = False,
) -> tuple[QColor, QColor]:
    """Return (text_color, outline_color) for the selected theme and text role."""
    style = theme.status_text if status_line else theme.text
    return _qcolor_from_rgba(style.foreground_rgb), _qcolor_from_rgba(style.outline_rgba)


def get_text_outline_width(
    theme: ThemeStyle,
    *,
    status_line: bool = False,
) -> float:
    """Return the outline stroke width for the selected theme and text role."""
    style = theme.status_text if status_line else theme.text
    return float(style.outline_width)


def resolve_text_style(
    theme: ThemeStyle,
    font: QFont,
    *,
    status_line: bool = False,
    opacity: float = 1.0,
) -> ResolvedTextStyle:
    """Resolve a theme into a concrete text render style."""
    text_color, outline_color = get_text_style(theme, status_line=status_line)
    alpha_scale = max(0.0, min(1.0, float(opacity)))
    if alpha_scale < 1.0:
        text_color = QColor(text_color)
        outline_color = QColor(outline_color)
        text_color.setAlpha(max(0, min(255, int(round(text_color.alpha() * alpha_scale)))))
        outline_color.setAlpha(max(0, min(255, int(round(outline_color.alpha() * alpha_scale)))))
    return ResolvedTextStyle(
        font=font,
        text_color=text_color,
        outline_color=outline_color,
        outline_width=get_text_outline_width(theme, status_line=status_line),
    )


def resolve_label_text_style(
    theme: ThemeStyle,
    font: QFont,
    *,
    opacity: float = 1.0,
) -> ResolvedTextStyle:
    """Resolve a label style using the theme's text and outline colors."""
    return resolve_text_style(theme, font, opacity=opacity)


def resolve_overlay_label_text_style(
    theme: ThemeStyle,
    layer_style: OverlayLayerStyle,
    font: QFont,
    *,
    opacity: float = 1.0,
) -> ResolvedTextStyle:
    """Resolve label text style with an optional overlay-specific label color."""
    style = resolve_text_style(theme, font, opacity=opacity)
    if layer_style.label_rgb is None and layer_style.label_outline_rgba is None:
        return style

    text_color = QColor(style.text_color)
    if layer_style.label_rgb is not None:
        text_color = QColor(*layer_style.label_rgb)
        text_color.setAlpha(style.text_color.alpha())

    outline_color = QColor(style.outline_color)
    if layer_style.label_outline_rgba is not None:
        outline_color = QColor(*layer_style.label_outline_rgba)
        alpha_scale = max(0.0, min(1.0, float(opacity)))
        outline_color.setAlpha(
            max(0, min(255, int(round(outline_color.alpha() * alpha_scale))))
        )

    return ResolvedTextStyle(
        font=style.font,
        text_color=text_color,
        outline_color=outline_color,
        outline_width=style.outline_width,
    )


def recolor_text_style(
    style: ResolvedTextStyle,
    rgb: tuple[int, int, int],
) -> ResolvedTextStyle:
    """Return a copy of a resolved text style with a new text color."""
    text_color = QColor(*rgb)
    text_color.setAlpha(style.text_color.alpha())
    return ResolvedTextStyle(
        font=style.font,
        text_color=text_color,
        outline_color=QColor(style.outline_color),
        outline_width=style.outline_width,
    )


def draw_outlined_text(
    painter: QPainter,
    text: str,
    pos: QPointF,
    font: QFont | None = None,
    text_color: QColor = QColor(255, 255, 255),
    outline_color: QColor = QColor.fromRgbF(0, 0, 0, 0.3),
    outline_width: float = 3.0,
    *,
    style: ResolvedTextStyle | None = None,
) -> None:
    painter.save()
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    if style is not None:
        font = style.font
        text_color = style.text_color
        outline_color = style.outline_color
        outline_width = style.outline_width
    if font is None:
        raise ValueError("draw_outlined_text requires either a font or a style")

    path = QPainterPath()
    path.addText(pos, font, text)

    pen = QPen(outline_color, outline_width)
    # Do not fill glyphs with the caller's brush before applying text_color.
    painter.strokePath(path, pen)
    painter.fillPath(path, text_color)
    painter.restore()


def _draw_label_candidates(
    painter: QPainter,
    candidates: list[dict[str, Any]],
    text_font: QFont,
) -> None:
    """Draw label candidates as the final label layer with overlap avoidance."""
    if not candidates:
        return
    painter.save()
    painter.setFont(text_font)
    viewport = QRectF(painter.viewport())
    ordered = sorted(candidates, key=lambda c: int(c.get("priority", 999)))
    items: list[dict[str, Any]] = []
    for order_index, cand in enumerate(ordered):
        text = str(cand.get("text", "")).strip()
        if not text:
            continue
        anchor = cand.get("pos")
        if not isinstance(anchor, QPointF):
            continue
        style = cand.get("style")
        if not isinstance(style, ResolvedTextStyle):
            text_color = cand.get("text_color")
            outline_color = cand.get("outline_color")
            if not isinstance(text_color, QColor) or not isinstance(outline_color, QColor):
                continue
            style = ResolvedTextStyle(
                font=text_font,
                text_color=text_color,
                outline_color=outline_color,
                outline_width=float(cand.get("outline_width", 3.0)),
            )
        cand_font = style.font
        base_pos, base_rect = _label_candidate_layout(text, cand_font, anchor, viewport)
        items.append(
            {
                "cand": cand,
                "text": text,
                "anchor": anchor,
                "style": style,
                "font": cand_font,
                "base_pos": base_pos,
                "base_rect": base_rect,
                "priority": int(cand.get("priority", 999)),
                "hide_on_overlap": bool(cand.get("hide_on_overlap", False)),
                "allow_shift": bool(cand.get("allow_shift", True)),
                "order_index": order_index,
            }
        )

    reservations: list[QRectF] = []
    offsets = _label_candidate_offsets()
    placement_order: list[dict[str, Any]] = []
    for group in _cluster_label_candidate_groups(items):
        for index in _order_label_candidate_group(items, group):
            placement_order.append(items[index])

    for item in placement_order:
        text = item["text"]
        anchor = item["anchor"]
        style = item["style"]
        cand_font = item["font"]
        hide_on_overlap = bool(item["hide_on_overlap"])
        candidate_offsets = offsets if bool(item["allow_shift"]) else ((0.0, 0.0),)
        placed = False
        best_nonfree: tuple[int, float, QPointF, QRectF] | None = None
        for dx, dy in candidate_offsets:
            pos = QPointF(anchor.x() + dx, anchor.y() + dy)
            pos = _clamp_baseline_pos_to_viewport(text, cand_font, pos, viewport)
            rect = _text_bounds_at_baseline(text, cand_font, pos)
            overlap_count = _rect_overlap_count(rect, reservations)
            if overlap_count > 0:
                if not hide_on_overlap:
                    distance2 = (pos.x() - anchor.x()) ** 2 + (pos.y() - anchor.y()) ** 2
                    score = (overlap_count, distance2, pos, rect)
                    if best_nonfree is None or score[:2] < best_nonfree[:2]:
                        best_nonfree = score
                continue
            draw_outlined_text(
                painter,
                text,
                pos,
                style=style,
            )
            reservations.append(rect)
            placed = True
            break
        if not placed and not hide_on_overlap and best_nonfree is not None:
            _, _, pos, rect = best_nonfree
            draw_outlined_text(
                painter,
                text,
                pos,
                style=style,
            )
            reservations.append(rect)
        elif not placed:
            continue
    painter.restore()


@dataclass(frozen=True, slots=True)
class _ParsedStatusSegment:
    icon_key: str | None
    text: str
    state: str  # "normal" | "hidden" | "active" | "warn"


def _classify_status_segment_state(text: str) -> str:
    lowered = text.strip().casefold()
    if lowered == "---":
        return "hidden"
    if any(token in lowered for token in _STATUS_WARN_TOKENS) or " ? " in f" {lowered} ":
        return "warn"
    if any(token in lowered for token in _STATUS_ACTIVE_TOKENS):
        return "active"
    return "normal"


def _parse_status_line_segments(line: str) -> list[_ParsedStatusSegment] | None:
    """Parse a pipe-delimited status line into structured segments."""
    if _STATUS_SEPARATOR_BAR not in line:
        return None
    raw_parts = [part.strip() for part in line.split(_STATUS_SEPARATOR_BAR) if part.strip()]
    if not raw_parts:
        return []
    segments: list[_ParsedStatusSegment] = []
    for part in raw_parts:
        pieces = part.split(None, 1)
        token = pieces[0]
        rest = pieces[1].strip() if len(pieces) > 1 else ""
        icon_key = _STATUS_ICON_KEY_BY_TOKEN.get(token)
        if icon_key is not None:
            segments.append(
                _ParsedStatusSegment(
                    icon_key=icon_key,
                    text=rest,
                    state=_classify_status_segment_state(rest),
                )
            )
        else:
            segments.append(
                _ParsedStatusSegment(
                    icon_key=None,
                    text=part,
                    state=_classify_status_segment_state(part),
                )
            )
    return segments


def _draw_status_vector_icon(
    painter: QPainter,
    icon_key: str,
    box: QRectF,
    color: QColor,
    outline_color: QColor,
) -> None:
    """Draw a minimal monochrome instrument icon inside ``box``."""
    x = box.left()
    y = box.top()
    w = box.width()
    h = box.height()
    cx = box.center().x()
    cy = box.center().y()

    def _pt(u: float, v: float) -> QPointF:
        return QPointF(x + w * u, y + h * v)

    def _stroke(pen: QPen) -> None:
        painter.setPen(pen)
        painter.setBrush(Qt.BrushStyle.NoBrush)
        if icon_key == "terrain":
            poly = QPolygonF([_pt(0.06, 0.84), _pt(0.38, 0.22), _pt(0.60, 0.58), _pt(0.75, 0.38), _pt(0.96, 0.84)])
            painter.drawPolyline(poly)
        elif icon_key == "water":
            for v0 in (0.38, 0.72):
                path = QPainterPath(_pt(0.05, v0))
                path.cubicTo(_pt(0.28, v0 - 0.18), _pt(0.42, v0 + 0.18), _pt(0.55, v0))
                path.cubicTo(_pt(0.72, v0 - 0.18), _pt(0.84, v0 + 0.18), _pt(0.95, v0))
                painter.drawPath(path)
        elif icon_key == "road":
            painter.drawLine(_pt(0.32, 0.14), _pt(0.10, 0.88))
            painter.drawLine(_pt(0.68, 0.14), _pt(0.90, 0.88))
            painter.drawLine(_pt(0.50, 0.20), _pt(0.50, 0.42))
            painter.drawLine(_pt(0.50, 0.60), _pt(0.50, 0.84))
        elif icon_key == "urban":
            painter.drawPolyline(
                QPolygonF(
                    [
                        _pt(0.08, 0.88),
                        _pt(0.08, 0.46),
                        _pt(0.34, 0.46),
                        _pt(0.34, 0.88),
                    ]
                )
            )
            painter.drawPolyline(
                QPolygonF(
                    [
                        _pt(0.34, 0.46),
                        _pt(0.34, 0.16),
                        _pt(0.68, 0.16),
                        _pt(0.68, 0.88),
                    ]
                )
            )
            painter.drawPolyline(
                QPolygonF(
                    [
                        _pt(0.68, 0.54),
                        _pt(0.92, 0.54),
                        _pt(0.92, 0.88),
                    ]
                )
            )
        elif icon_key == "cloud":
            path = QPainterPath(_pt(0.24, 0.78))
            path.lineTo(_pt(0.78, 0.78))
            path.cubicTo(_pt(0.96, 0.78), _pt(0.96, 0.46), _pt(0.76, 0.46))
            path.cubicTo(_pt(0.74, 0.22), _pt(0.42, 0.18), _pt(0.34, 0.40))
            path.cubicTo(_pt(0.10, 0.40), _pt(0.06, 0.78), _pt(0.24, 0.78))
            painter.drawPath(path)
        elif icon_key == "precipitation":
            painter.drawLine(_pt(0.28, 0.18), _pt(0.16, 0.56))
            painter.drawLine(_pt(0.56, 0.26), _pt(0.44, 0.72))
            painter.drawLine(_pt(0.84, 0.18), _pt(0.72, 0.62))
        elif icon_key == "cyclone":
            r = min(w, h) * 0.22
            painter.drawEllipse(QPointF(cx, cy), r, r)
            arc1 = QPainterPath(QPointF(cx - r * 0.8, cy - r * 0.6))
            arc1.quadTo(_pt(0.35, 0.08), _pt(0.82, 0.22))
            arc2 = QPainterPath(QPointF(cx + r * 0.8, cy + r * 0.6))
            arc2.quadTo(_pt(0.65, 0.92), _pt(0.18, 0.78))
            painter.drawPath(arc1)
            painter.drawPath(arc2)
        elif icon_key == "satellite":
            painter.drawRect(QRectF(x + w * 0.38, y + h * 0.36, w * 0.24, h * 0.28))
            painter.drawLine(_pt(0.06, 0.28), _pt(0.38, 0.46))
            painter.drawLine(_pt(0.62, 0.54), _pt(0.94, 0.72))
            painter.drawLine(_pt(0.14, 0.16), _pt(0.02, 0.38))
            painter.drawLine(_pt(0.98, 0.62), _pt(0.86, 0.84))
        elif icon_key == "aircraft":
            painter.drawLine(_pt(0.14, 0.84), _pt(0.86, 0.16))
            painter.drawLine(_pt(0.28, 0.38), _pt(0.72, 0.52))
            painter.drawLine(_pt(0.14, 0.66), _pt(0.36, 0.86))
        elif icon_key == "meteor":
            painter.drawLine(_pt(0.14, 0.20), _pt(0.82, 0.78))
            painter.drawLine(_pt(0.72, 0.78), _pt(0.92, 0.78))
            painter.drawLine(_pt(0.82, 0.68), _pt(0.82, 0.88))

    painter.save()
    painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
    halo_pen = QPen(outline_color, 2.3)
    halo_pen.setCapStyle(Qt.PenCapStyle.RoundCap)
    halo_pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
    _stroke(halo_pen)

    fg_pen = QPen(color, 1.05)
    fg_pen.setCapStyle(Qt.PenCapStyle.RoundCap)
    fg_pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
    _stroke(fg_pen)
    painter.restore()


def _status_segment_colors(
    base_color: QColor,
    base_outline: QColor,
    state: str,
) -> tuple[QColor, QColor, QColor]:
    """Return (icon_color, text_color, outline_color) for a status segment."""
    outline = QColor(base_outline)
    if outline.alpha() < 145:
        outline.setAlpha(145)

    if state == "hidden":
        text_color = QColor(base_color)
        text_color.setAlpha(int(round(base_color.alpha() * 0.44)))
        icon_color = QColor(base_color)
        icon_color.setAlpha(int(round(base_color.alpha() * 0.40)))
        outline.setAlpha(int(round(outline.alpha() * 0.55)))
        return icon_color, text_color, outline

    if state == "active":
        text_color = QColor(*_STATUS_ACTIVE_RGB, min(255, int(round(base_color.alpha() * 0.96))))
        icon_color = QColor(*_STATUS_ACTIVE_RGB, min(255, int(round(base_color.alpha() * 0.92))))
        return icon_color, text_color, outline

    if state == "warn":
        text_color = QColor(*_STATUS_WARN_RGB, min(255, int(round(base_color.alpha() * 0.96))))
        icon_color = QColor(*_STATUS_WARN_RGB, min(255, int(round(base_color.alpha() * 0.92))))
        return icon_color, text_color, outline

    text_color = QColor(base_color)
    text_color.setAlpha(int(round(base_color.alpha() * 0.88)))
    icon_color = QColor(base_color)
    icon_color.setAlpha(int(round(base_color.alpha() * 0.78)))
    return icon_color, text_color, outline


def _draw_status_line_text(
    painter: QPainter,
    message: str,
    status_line_font: QFont,
    viewport_rect: QRect,
    *,
    theme: ThemeStyle,
) -> None:
    """Draw one or more status lines at the bottom-left corner."""
    if not message:
        return
    text_color, outline_color = get_text_style(theme, status_line=True)
    outline_width = max(2.2, get_text_outline_width(theme, status_line=True))
    fallback_style = ResolvedTextStyle(
        font=status_line_font,
        text_color=text_color,
        outline_color=outline_color,
        outline_width=outline_width,
    )

    painter.save()
    is_real_painter = isinstance(painter, QPainter)
    if is_real_painter:
        painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
    painter.setFont(status_line_font)
    fm = painter.fontMetrics()
    margin = fm.lineSpacing()
    baseline_y = viewport_rect.bottom() - margin // 4
    x_start = float(margin)
    lines = status_line_text_lines(message)

    # Soft bottom wash behind status lines to preserve legibility without a box.
    if is_real_painter and lines:
        wash_height = float(len(lines) * margin + margin * 1.4)
        wash_top = max(float(viewport_rect.top()), float(viewport_rect.bottom()) - wash_height)
        wash_rect = QRectF(
            float(viewport_rect.left()),
            wash_top,
            float(viewport_rect.width()),
            float(viewport_rect.bottom()) - wash_top + 1.0,
        )
        grad = QLinearGradient(QPointF(0.0, wash_rect.top()), QPointF(0.0, wash_rect.bottom()))
        wash_alpha = 92 if theme.window_background.flat_background else 118
        grad.setColorAt(0.0, QColor(4, 6, 10, 0))
        grad.setColorAt(0.45, QColor(4, 6, 10, int(round(wash_alpha * 0.55))))
        grad.setColorAt(1.0, QColor(4, 6, 10, wash_alpha))
        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(grad)
        painter.drawRect(wash_rect)

    for index, line in enumerate(reversed(lines)):
        row_baseline_y = float(baseline_y - index * margin)
        parsed = _parse_status_line_segments(line) if is_real_painter else None
        if parsed is None:
            draw_outlined_text(
                painter,
                line,
                QPointF(x_start, row_baseline_y),
                status_line_font,
                style=fallback_style,
            )
            continue

        ascent = float(fm.ascent())
        icon_size = max(7.5, min(11.0, ascent * 0.92))
        icon_gap = 4.0
        sep_pad = 6.5
        dot_color = QColor(text_color)
        dot_color.setAlpha(int(round(text_color.alpha() * 0.34)))

        cursor_x = x_start
        icon_top = row_baseline_y - ascent + (ascent - icon_size) * 0.55
        dot_center_y = row_baseline_y - ascent * 0.36
        for seg_idx, segment in enumerate(parsed):
            if seg_idx > 0:
                cursor_x += sep_pad
                painter.setPen(Qt.PenStyle.NoPen)
                painter.setBrush(dot_color)
                painter.drawEllipse(QPointF(cursor_x, dot_center_y), 1.15, 1.15)
                cursor_x += sep_pad

            icon_color, seg_text_color, seg_outline = _status_segment_colors(
                text_color,
                outline_color,
                segment.state,
            )
            if segment.icon_key is not None:
                icon_box = QRectF(cursor_x, icon_top, icon_size, icon_size)
                _draw_status_vector_icon(
                    painter,
                    segment.icon_key,
                    icon_box,
                    icon_color,
                    seg_outline,
                )
                cursor_x += icon_size + (icon_gap if segment.text else 0.0)

            if segment.text:
                seg_style = ResolvedTextStyle(
                    font=status_line_font,
                    text_color=seg_text_color,
                    outline_color=seg_outline,
                    outline_width=outline_width,
                )
                draw_outlined_text(
                    painter,
                    segment.text,
                    QPointF(cursor_x, row_baseline_y),
                    status_line_font,
                    style=seg_style,
                )
                cursor_x += float(fm.horizontalAdvance(segment.text))
    painter.restore()


def _draw_mode_status_line_text(
    painter: QPainter,
    message: str,
    status_line_font: QFont,
    viewport_rect: QRect,
    *,
    theme: ThemeStyle,
    below_message: str | None = None,
) -> None:
    """Draw the transient display-mode indicator pill above the status lines."""
    if not message:
        return
    accent_color, _ = get_text_style(theme, status_line=True)
    pill_font = QFont(status_line_font)
    pill_font.setWeight(QFont.Weight.Medium)
    painter.save()
    painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
    painter.setFont(pill_font)
    fm = painter.fontMetrics()
    margin = fm.lineSpacing()
    lines = status_line_text_lines(message)
    below_line_count = len(status_line_text_lines(below_message)) if below_message else 0
    baseline_y = viewport_rect.bottom() - margin // 4 - (below_line_count + 1) * margin
    x = float(margin)

    pad_x = 8.5
    pad_y = 2.5
    dot_radius = 2.1
    dot_gap = 5.5
    pill_bg = QColor(12, 16, 24, 214)
    pill_rim = QColor(196, 212, 234, 88)
    pill_text = QColor(238, 244, 252, 244)
    dot_color = blend_color_toward_white(accent_color, amount=0.25)
    dot_color.setAlpha(235)

    for index, line in enumerate(reversed(lines)):
        line_baseline_y = float(baseline_y - index * margin)
        text_width = float(fm.horizontalAdvance(line))
        pill_height = float(fm.ascent() + fm.descent()) + pad_y * 2.0
        pill_width = pad_x * 2.0 + dot_radius * 2.0 + dot_gap + text_width
        pill_top = line_baseline_y - float(fm.ascent()) - pad_y
        pill_rect = QRectF(x, pill_top, pill_width, pill_height)
        radius = pill_height * 0.5

        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(pill_bg)
        painter.drawRoundedRect(pill_rect, radius, radius)

        rim_pen = QPen(pill_rim, 1.0)
        rim_pen.setCosmetic(True)
        painter.setPen(rim_pen)
        painter.setBrush(Qt.BrushStyle.NoBrush)
        painter.drawRoundedRect(pill_rect.adjusted(0.5, 0.5, -0.5, -0.5), radius - 0.5, radius - 0.5)

        dot_cx = x + pad_x + dot_radius
        dot_cy = pill_rect.center().y()
        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(dot_color)
        painter.drawEllipse(QPointF(dot_cx, dot_cy), dot_radius, dot_radius)

        text_x = dot_cx + dot_radius + dot_gap
        painter.setPen(pill_text)
        painter.drawText(QPointF(text_x, line_baseline_y), line)
    painter.restore()
