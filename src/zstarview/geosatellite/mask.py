from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

import numpy as np
from PIL import Image

from ..paths import GEOSATELLITE_GRAY_COMMON_MASK_FILE

DEFAULT_GRAY_SPREAD = 0.33
DEFAULT_WHITE_BRIGHTNESS = 0.58
DEFAULT_FLAT_TOLERANCE = 8
DEFAULT_MIN_PALETTE_COUNT = 50
DEFAULT_OFF_PALETTE_RATIO = 0.70
DEFAULT_TIMESTAMP_LEFT_PAD_PX = 24
DEFAULT_MASK_PATH = Path(GEOSATELLITE_GRAY_COMMON_MASK_FILE)
DEFAULT_MASK_THRESHOLD = 127.0
DEFAULT_RADIUS = 1
DEFAULT_MAX_ITERATIONS = 256


def _rgb_features(rgb: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    rgb = np.asarray(rgb, dtype=np.float32) / 255.0
    max_rgb = np.max(rgb, axis=2)
    min_rgb = np.min(rgb, axis=2)
    spread = max_rgb - min_rgb
    brightness = 0.2126 * rgb[..., 0] + 0.7152 * rgb[..., 1] + 0.0722 * rgb[..., 2]
    return spread.astype(np.float32), brightness.astype(np.float32)


def _encode_rgb24(rgb: np.ndarray) -> np.ndarray:
    return (
        (rgb[..., 0].astype(np.int32) << 16)
        | (rgb[..., 1].astype(np.int32) << 8)
        | rgb[..., 2].astype(np.int32)
    )


def _border_connected_mask(binary: np.ndarray) -> np.ndarray:
    """Return the subset of ``binary`` 4-connected to the image border."""
    height, width = binary.shape
    connected = np.zeros_like(binary, dtype=bool)
    if height == 0 or width == 0 or not np.any(binary):
        return connected

    stack: list[tuple[int, int]] = []
    for x in range(width):
        if binary[0, x]:
            stack.append((0, x))
        if height > 1 and binary[height - 1, x]:
            stack.append((height - 1, x))
    for y in range(1, height - 1):
        if binary[y, 0]:
            stack.append((y, 0))
        if width > 1 and binary[y, width - 1]:
            stack.append((y, width - 1))

    while stack:
        cy, cx = stack.pop()
        if connected[cy, cx]:
            continue
        connected[cy, cx] = True
        if cy > 0 and binary[cy - 1, cx] and not connected[cy - 1, cx]:
            stack.append((cy - 1, cx))
        if cy + 1 < height and binary[cy + 1, cx] and not connected[cy + 1, cx]:
            stack.append((cy + 1, cx))
        if cx > 0 and binary[cy, cx - 1] and not connected[cy, cx - 1]:
            stack.append((cy, cx - 1))
        if cx + 1 < width and binary[cy, cx + 1] and not connected[cy, cx + 1]:
            stack.append((cy, cx + 1))

    return connected


def build_palette_overlay_mask(
    images: Sequence[Image.Image],
    *,
    flat_tolerance: int = DEFAULT_FLAT_TOLERANCE,
    min_palette_count: int = DEFAULT_MIN_PALETTE_COUNT,
    off_palette_ratio: float = DEFAULT_OFF_PALETTE_RATIO,
    timestamp_left_pad_px: int = DEFAULT_TIMESTAMP_LEFT_PAD_PX,
) -> Image.Image:
    """Build a static overlay mask from multiple Geo-satellite frames.

    MET Norway infrared frames map sea, land, and clouds onto a compact
    discrete RGB palette, whereas coastlines, borders, and UI elements blend
    or draw off-palette colors at fixed pixel positions. This helper extracts
    the palette from spatially flat interior regions, marks pixels that fall
    off-palette in at least ``off_palette_ratio`` of frames, and adds the
    border-connected white out-of-view band, top-left logo box, and
    bottom-right timestamp bar.
    """
    if len(images) < 2:
        raise ValueError("Provide at least 2 input images.")

    arrays = [np.asarray(image.convert("RGB"), dtype=np.uint8) for image in images]
    shape = arrays[0].shape
    for array in arrays[1:]:
        if array.shape != shape:
            raise ValueError("All input images must have the same dimensions.")

    stack = np.stack(arrays, axis=0)  # (N, H, W, 3)
    _, height, width, _ = stack.shape
    if height < 3 or width < 3:
        raise ValueError("Input images must be at least 3x3 pixels.")

    exact_invariant = np.all(stack == stack[0:1], axis=0).all(axis=-1)
    always_white = np.all(stack == 255, axis=-1).all(axis=0)
    border_white = _border_connected_mask(always_white)
    near_black = np.max(stack, axis=-1) <= 5

    stack_i = stack.astype(np.int16)
    max_neighbor_diff = np.maximum.reduce(
        [
            np.max(np.abs(stack_i[:, 1:-1, 1:-1] - stack_i[:, :-2, 1:-1]), axis=-1),
            np.max(np.abs(stack_i[:, 1:-1, 1:-1] - stack_i[:, 2:, 1:-1]), axis=-1),
            np.max(np.abs(stack_i[:, 1:-1, 1:-1] - stack_i[:, 1:-1, :-2]), axis=-1),
            np.max(np.abs(stack_i[:, 1:-1, 1:-1] - stack_i[:, 1:-1, 2:]), axis=-1),
        ]
    )
    flat_interior = (
        (max_neighbor_diff <= int(flat_tolerance))
        & (~exact_invariant[None, 1:-1, 1:-1])
        & (~near_black[:, 1:-1, 1:-1])
    )
    flat_pixels = stack[:, 1:-1, 1:-1, :][flat_interior]
    if flat_pixels.size == 0:
        fallback_flat = (
            (max_neighbor_diff <= int(flat_tolerance))
            & (~border_white[None, 1:-1, 1:-1])
            & (~near_black[:, 1:-1, 1:-1])
        )
        flat_pixels = stack[:, 1:-1, 1:-1, :][fallback_flat]

    if flat_pixels.size == 0:
        palette_codes = np.empty(0, dtype=np.int32)
    else:
        flat_codes = _encode_rgb24(flat_pixels)
        unique_codes, counts = np.unique(flat_codes, return_counts=True)
        palette_codes = unique_codes[counts >= int(min_palette_count)]

    all_codes = _encode_rgb24(stack)
    off_palette_frac = (~np.isin(all_codes, palette_codes)).mean(axis=0)
    line_mask = off_palette_frac >= float(off_palette_ratio)

    # Top-left logo bounding box: static non-white pixels inside the top-left corner.
    logo_mask = np.zeros((height, width), dtype=bool)
    logo_y_lim = max(1, int(round(height * 0.15)))
    logo_x_lim = max(1, int(round(width * 0.20)))
    logo_non_white = exact_invariant[:logo_y_lim, :logo_x_lim] & (~always_white[:logo_y_lim, :logo_x_lim])
    if np.any(logo_non_white) and np.any(border_white[:logo_y_lim, :logo_x_lim]):
        ly, lx = np.where(logo_non_white)
        logo_mask[: min(height, int(ly.max()) + 4), : min(width, int(lx.max()) + 4)] = True

    # Bottom-right timestamp banner: expand the union of near-black pixels to a full corner rectangle.
    timestamp_mask = np.zeros((height, width), dtype=bool)
    ts_y_start = max(0, height - max(1, int(round(height * 0.10))))
    ts_x_start = max(0, width - max(1, int(round(width * 0.35))))
    br_black = np.any(near_black[:, ts_y_start:, ts_x_start:], axis=0)
    if np.any(br_black):
        by, bx = np.where(br_black)
        y0 = ts_y_start + int(by.min())
        x0 = max(0, ts_x_start + int(bx.min()) - max(0, int(timestamp_left_pad_px)))
        timestamp_mask[y0:, x0:] = True

    combined = line_mask | border_white | logo_mask | timestamp_mask
    mask = np.where(combined, 255, 0).astype(np.uint8)
    return Image.fromarray(mask, mode="L")


def build_common_mask(
    images: list[Image.Image],
    *,
    gray_spread: float = DEFAULT_GRAY_SPREAD,
    white_brightness: float = DEFAULT_WHITE_BRIGHTNESS,
) -> Image.Image:
    arrays = [np.asarray(image.convert("RGB"), dtype=np.uint8) for image in images]
    shape = arrays[0].shape
    for array in arrays[1:]:
        if array.shape != shape:
            raise ValueError("All input images must have the same dimensions.")

    common = np.ones(shape[:2], dtype=bool)
    for array in arrays:
        spread, brightness = _rgb_features(array)
        keep = (spread <= float(gray_spread)) & (brightness <= float(white_brightness))
        common &= keep

    mask = np.where(common, 255, 0).astype(np.uint8)
    return Image.fromarray(mask, mode="L")


def load_default_mask() -> Image.Image:
    with Image.open(DEFAULT_MASK_PATH) as image:
        return image.convert("L")


def _accumulate_neighborhood(values: np.ndarray, valid: np.ndarray, radius: int) -> tuple[np.ndarray, np.ndarray]:
    if radius < 1:
        raise ValueError("radius must be >= 1")

    padded_values = np.pad(values, radius, mode="constant", constant_values=0.0)
    padded_valid = np.pad(valid.astype(np.float32), radius, mode="constant", constant_values=0.0)
    height, width = values.shape
    sum_acc = np.zeros((height, width), dtype=np.float32)
    count_acc = np.zeros((height, width), dtype=np.float32)

    for dy in range(-radius, radius + 1):
        y0 = radius + dy
        y1 = y0 + height
        for dx in range(-radius, radius + 1):
            x0 = radius + dx
            x1 = x0 + width
            sum_acc += padded_values[y0:y1, x0:x1] * padded_valid[y0:y1, x0:x1]
            count_acc += padded_valid[y0:y1, x0:x1]

    return sum_acc, count_acc


def fill_masked_regions(
    image: np.ndarray,
    mask: np.ndarray,
    *,
    radius: int = DEFAULT_RADIUS,
    max_iterations: int = DEFAULT_MAX_ITERATIONS,
) -> np.ndarray:
    if image.shape != mask.shape:
        raise ValueError("Image and mask must have the same dimensions.")

    result = image.astype(np.float32, copy=True)
    working_mask = mask.astype(bool, copy=True)
    known = ~working_mask

    for _ in range(max_iterations):
        sum_acc, count_acc = _accumulate_neighborhood(result, known, radius)
        fillable = working_mask & (count_acc > 0.0)
        if not np.any(fillable):
            break
        result[fillable] = sum_acc[fillable] / count_acc[fillable]
        known[fillable] = True
        working_mask = working_mask & ~fillable
        if not np.any(working_mask):
            break

    if np.any(working_mask):
        fallback = float(np.mean(result[known])) if np.any(known) else 0.0
        result[working_mask] = fallback

    return np.clip(result, 0.0, 255.0)
