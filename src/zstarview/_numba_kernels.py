"""Small numerical kernels used by the rendering/data-preparation paths."""

from __future__ import annotations

from math import ceil

import numpy as np
from numba import njit


@njit(cache=True)
def accumulate_glow_strengths_numba(
    source_azimuths: np.ndarray,
    source_altitudes: np.ndarray,
    source_strengths: np.ndarray,
    target_azimuths: np.ndarray,
    target_altitudes: np.ndarray,
    az_lut: np.ndarray,
    alt_lut: np.ndarray,
    lut_step_deg: float,
    max_az_delta_deg: float,
) -> np.ndarray:
    result = np.zeros(target_azimuths.shape[0], dtype=np.float64)
    for source_index in range(source_strengths.shape[0]):
        source_az = source_azimuths[source_index]
        source_alt = source_altitudes[source_index]
        strength = source_strengths[source_index]
        for target_index in range(target_azimuths.shape[0]):
            delta_az = abs((source_az - target_azimuths[target_index] + 180.0) % 360.0 - 180.0)
            if delta_az > max_az_delta_deg:
                continue
            az_lut_index = int(np.rint(delta_az / lut_step_deg))
            if az_lut_index >= az_lut.shape[0]:
                az_lut_index = az_lut.shape[0] - 1
            delta_alt = abs(source_alt - target_altitudes[target_index])
            alt_lut_index = int(np.rint(delta_alt / lut_step_deg))
            if alt_lut_index >= alt_lut.shape[0]:
                alt_lut_index = alt_lut.shape[0] - 1
            result[target_index] += strength * az_lut[az_lut_index] * alt_lut[alt_lut_index]
    return result


@njit(cache=True)
def accumulate_glow_field_numba(
    source_azimuths: np.ndarray,
    source_altitudes: np.ndarray,
    source_strengths: np.ndarray,
    target_azimuths: np.ndarray,
    target_altitudes: np.ndarray,
    az_lut: np.ndarray,
    alt_lut: np.ndarray,
    lut_step_deg: float,
    max_az_delta_deg: float,
) -> np.ndarray:
    result = np.zeros((target_altitudes.shape[0], target_azimuths.shape[0]), dtype=np.float64)
    for source_index in range(source_strengths.shape[0]):
        source_az = source_azimuths[source_index]
        source_alt = source_altitudes[source_index]
        strength = source_strengths[source_index]
        if strength < 0.0:
            strength = 0.0
        for az_index in range(target_azimuths.shape[0]):
            delta_az = abs((source_az - target_azimuths[az_index] + 180.0) % 360.0 - 180.0)
            if delta_az > max_az_delta_deg:
                continue
            az_lut_index = int(np.rint(delta_az / lut_step_deg))
            if az_lut_index >= az_lut.shape[0]:
                az_lut_index = az_lut.shape[0] - 1
            az_weight = az_lut[az_lut_index]
            for alt_index in range(target_altitudes.shape[0]):
                alt_lut_index = int(np.rint(abs(source_alt - target_altitudes[alt_index]) / lut_step_deg))
                if alt_lut_index >= alt_lut.shape[0]:
                    alt_lut_index = alt_lut.shape[0] - 1
                result[alt_index, az_index] += strength * az_weight * alt_lut[alt_lut_index]
    return result


@njit(cache=True)
def accumulate_glow_strengths_weighted_numba(
    source_altitudes: np.ndarray,
    source_strengths: np.ndarray,
    target_altitudes: np.ndarray,
    azimuth_weights: np.ndarray,
    alt_lut: np.ndarray,
    lut_step_deg: float,
) -> np.ndarray:
    result = np.zeros(target_altitudes.shape[0], dtype=np.float64)
    for source_index in range(source_strengths.shape[0]):
        for target_index in range(target_altitudes.shape[0]):
            alt_lut_index = int(np.rint(abs(source_altitudes[source_index] - target_altitudes[target_index]) / lut_step_deg))
            if alt_lut_index >= alt_lut.shape[0]:
                alt_lut_index = alt_lut.shape[0] - 1
            result[target_index] += source_strengths[source_index] * azimuth_weights[source_index, target_index] * alt_lut[alt_lut_index]
    return result


@njit(cache=True)
def accumulate_glow_field_weighted_numba(
    source_altitudes: np.ndarray,
    source_strengths: np.ndarray,
    target_azimuths: np.ndarray,
    target_altitudes: np.ndarray,
    azimuth_weights: np.ndarray,
    alt_lut: np.ndarray,
    lut_step_deg: float,
) -> np.ndarray:
    result = np.zeros((target_altitudes.shape[0], target_azimuths.shape[0]), dtype=np.float64)
    for source_index in range(source_strengths.shape[0]):
        strength = max(0.0, source_strengths[source_index])
        for az_index in range(target_azimuths.shape[0]):
            az_weight = azimuth_weights[source_index, az_index]
            for alt_index in range(target_altitudes.shape[0]):
                alt_lut_index = int(np.rint(abs(source_altitudes[source_index] - target_altitudes[alt_index]) / lut_step_deg))
                if alt_lut_index >= alt_lut.shape[0]:
                    alt_lut_index = alt_lut.shape[0] - 1
                result[alt_index, az_index] += strength * az_weight * alt_lut[alt_lut_index]
    return result


@njit(cache=True)
def scatter_cloud_samples_numba(
    flat_indices: np.ndarray,
    finite_mask: np.ndarray,
    valid_amount_mask: np.ndarray,
    shell_amounts: np.ndarray,
    amount_values: np.ndarray,
    sample_count: np.ndarray,
) -> None:
    for index in range(flat_indices.shape[0]):
        flat_index = flat_indices[index]
        if finite_mask[index]:
            sample_count[flat_index] += 1
        if valid_amount_mask[index] and amount_values[index] > shell_amounts[flat_index]:
            shell_amounts[flat_index] = amount_values[index]


@njit(cache=True)
def stamp_cloud_cells_numba(
    x_px: np.ndarray,
    y_px: np.ndarray,
    amounts: np.ndarray,
    height: int,
    width: int,
    base_radius_px: float,
    max_radius_px: float,
    opacity_scale: float,
) -> np.ndarray:
    """Accumulate solid cloud-cell discs into a float32 alpha image."""
    alpha_buffer = np.zeros((height, width), dtype=np.float32)
    radius_span = max_radius_px - base_radius_px

    for index in range(amounts.shape[0]):
        # np.rint follows Python round's ties-to-even behavior.
        cx = int(np.rint(x_px[index]))
        cy = int(np.rint(y_px[index]))
        amount = float(amounts[index])
        if amount <= 0.0 or cx < 0 or cx >= width or cy < 0 or cy >= height:
            continue

        radius = base_radius_px + amount * radius_span
        stamp_radius = max(1, int(ceil(radius)))
        alpha_max = amount * opacity_scale
        radius_squared = radius * radius

        for dy in range(-stamp_radius, stamp_radius + 1):
            y = cy + dy
            if y < 0 or y >= height:
                continue
            for dx in range(-stamp_radius, stamp_radius + 1):
                if dx * dx + dy * dy > radius_squared:
                    continue
                x = cx + dx
                if x < 0 or x >= width:
                    continue
                alpha_buffer[y, x] += alpha_max

    # Apply a mild 3x3 filter: retain most of each pixel and spread a small
    # portion evenly across its eight immediate neighbors.
    softened = np.zeros((height, width), dtype=np.float32)
    for y in range(height):
        for x in range(width):
            value = alpha_buffer[y, x] * 0.75
            neighbor_sum = 0.0
            for dy in range(-1, 2):
                neighbor_y = y + dy
                if neighbor_y < 0 or neighbor_y >= height:
                    continue
                for dx in range(-1, 2):
                    if dx == 0 and dy == 0:
                        continue
                    neighbor_x = x + dx
                    if 0 <= neighbor_x < width:
                        neighbor_sum += alpha_buffer[neighbor_y, neighbor_x]
            softened[y, x] = value + neighbor_sum * (0.25 / 8.0)

    return softened


# Star canvas kernels.
#
# The star renderer accumulates float64 star colours into a float32 RGB canvas.
# The first write to a pixel sets ``mark`` and appends its flat index to
# ``touched`` (``count[0]`` holds the length), so the final RGBA conversion
# visits only lit pixels instead of scanning the whole surface. Each add is
# ``float32(float64(canvas) + colour)``, matching NumPy's ``np.add.at`` and
# ``canvas[...] += colour`` on a float32 canvas with float64 colours.


@njit(cache=True)
def _touch_star_pixel(mark, touched, count, x, y, width):
    if mark[y, x] == 0:
        mark[y, x] = 1
        touched[count[0]] = y * width + x
        count[0] += 1


@njit(cache=True)
def mark_star_rect_numba(
    mark: np.ndarray,
    touched: np.ndarray,
    count: np.ndarray,
    x0: int,
    y0: int,
    x1: int,
    y1: int,
) -> None:
    """Record ``[y0, y1) x [x0, x1)`` (clipped to the canvas) as touched."""
    height, width = mark.shape
    for y in range(max(0, y0), min(height, y1)):
        for x in range(max(0, x0), min(width, x1)):
            _touch_star_pixel(mark, touched, count, x, y, width)


@njit(cache=True)
def add_star_points_numba(
    canvas: np.ndarray,
    mark: np.ndarray,
    touched: np.ndarray,
    count: np.ndarray,
    xs: np.ndarray,
    ys: np.ndarray,
    colors: np.ndarray,
) -> None:
    """Add one colour per (x, y) pixel, in order."""
    width = canvas.shape[1]
    for i in range(xs.size):
        x = xs[i]
        y = ys[i]
        for c in range(3):
            canvas[y, x, c] = np.float32(np.float64(canvas[y, x, c]) + colors[i, c])
        _touch_star_pixel(mark, touched, count, x, y, width)


@njit(cache=True)
def add_star_2x2_numba(
    canvas: np.ndarray,
    layer: np.ndarray,
    mark: np.ndarray,
    touched: np.ndarray,
    count: np.ndarray,
    x0s: np.ndarray,
    y0s: np.ndarray,
    colors: np.ndarray,
) -> None:
    """Add 2x2 stars via a zeroed scratch ``layer``, then merge it into ``canvas``.

    Contributions are summed per offset (top-left, top-right, bottom-left,
    bottom-right) across all stars, then the layer is added to the canvas,
    reproducing four ``np.add.at`` calls followed by ``canvas += layer``.
    The touched layer pixels are reset to zero.
    """
    width = canvas.shape[1]
    for offset in range(4):
        dx = offset % 2
        dy = offset // 2
        for i in range(x0s.size):
            x = x0s[i] + dx
            y = y0s[i] + dy
            for c in range(3):
                layer[y, x, c] = np.float32(np.float64(layer[y, x, c]) + colors[i, c])
    for offset in range(4):
        dx = offset % 2
        dy = offset // 2
        for i in range(x0s.size):
            x = x0s[i] + dx
            y = y0s[i] + dy
            for c in range(3):
                canvas[y, x, c] = canvas[y, x, c] + layer[y, x, c]
                layer[y, x, c] = np.float32(0.0)
            _touch_star_pixel(mark, touched, count, x, y, width)


@njit(cache=True)
def add_star_rects_numba(
    canvas: np.ndarray,
    mark: np.ndarray,
    touched: np.ndarray,
    count: np.ndarray,
    x0s: np.ndarray,
    y0s: np.ndarray,
    x1s: np.ndarray,
    y1s: np.ndarray,
    colors: np.ndarray,
) -> None:
    """Add a filled rectangle per star (``[y0, y1) x [x0, x1)``), in order."""
    width = canvas.shape[1]
    for i in range(x0s.size):
        for y in range(y0s[i], y1s[i]):
            for x in range(x0s[i], x1s[i]):
                for c in range(3):
                    canvas[y, x, c] = np.float32(np.float64(canvas[y, x, c]) + colors[i, c])
                _touch_star_pixel(mark, touched, count, x, y, width)


@njit(cache=True)
def star_canvas_to_rgba_numba(
    canvas: np.ndarray,
    flat_indices: np.ndarray,
    rgba: np.ndarray,
) -> None:
    """Convert the listed canvas pixels to straight-alpha RGBA8888.

    Matches the dense conversion: clip to [0, 255], truncate to uint8, use the
    channel maximum as alpha, and un-premultiply in float32 with round-half-
    to-even. ``rgba`` must be zero-initialised; unlisted pixels stay zero.
    """
    width = canvas.shape[1]
    scale = np.float32(255.0)
    for k in range(flat_indices.size):
        p = flat_indices[k]
        y = p // width
        x = p - y * width
        r = np.uint8(min(np.float32(255.0), max(np.float32(0.0), canvas[y, x, 0])))
        g = np.uint8(min(np.float32(255.0), max(np.float32(0.0), canvas[y, x, 1])))
        b = np.uint8(min(np.float32(255.0), max(np.float32(0.0), canvas[y, x, 2])))
        a = max(r, max(g, b))
        if a == 0:
            continue
        alpha = np.float32(a) / scale
        for c in range(3):
            value = r if c == 0 else (g if c == 1 else b)
            straight = (np.float32(value) / scale) / alpha
            straight = min(np.float32(1.0), max(np.float32(0.0), straight))
            rgba[y, x, c] = np.uint8(np.round(straight * scale))
        rgba[y, x, 3] = a
