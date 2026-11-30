"""Numba star canvas kernels must match the dense NumPy renderer bit for bit."""

from __future__ import annotations

import numpy as np

from zstarview._numba_kernels import (
    add_star_2x2_numba,
    add_star_points_numba,
    add_star_rects_numba,
    mark_star_rect_numba,
    star_canvas_to_rgba_numba,
)
from zstarview.render.stars import warm_up_star_kernels

_HEIGHT = 23
_WIDTH = 31


def _buffers() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    return (
        np.zeros((_HEIGHT, _WIDTH, 3), dtype=np.float32),
        np.zeros((_HEIGHT, _WIDTH), dtype=np.uint8),
        np.empty(_HEIGHT * _WIDTH, dtype=np.int64),
        np.zeros(1, dtype=np.int64),
    )


def _touched_set(touched: np.ndarray, count: np.ndarray) -> list[int]:
    values = touched[: int(count[0])].tolist()
    assert len(values) == len(set(values)), "each pixel is listed once"
    return sorted(values)


def _dense_rgba(canvas: np.ndarray) -> np.ndarray:
    """The renderer's previous whole-surface conversion."""
    canvas = canvas.copy()
    np.clip(canvas, 0.0, 255.0, out=canvas)
    canvas_uint8 = canvas.astype(np.uint8)
    rgba = np.zeros(canvas.shape[:2] + (4,), dtype=np.uint8)
    alpha = np.maximum(
        np.maximum(canvas_uint8[:, :, 0], canvas_uint8[:, :, 1]),
        canvas_uint8[:, :, 2],
    )
    lit = np.flatnonzero(alpha)
    if lit.size > 0:
        rgb_float = canvas_uint8.reshape(-1, 3)[lit].astype(np.float32) / 255.0
        alpha_float = alpha.reshape(-1)[lit].astype(np.float32) / 255.0
        rgba_rgb = rgb_float / alpha_float[:, None]
        np.clip(rgba_rgb, 0.0, 1.0, out=rgba_rgb)
        rgba.reshape(-1, 4)[lit, :3] = np.round(rgba_rgb * 255.0).astype(np.uint8)
    rgba[:, :, 3] = alpha
    return rgba


def test_points_match_add_at_and_list_each_pixel_once() -> None:
    rng = np.random.default_rng(3)
    count_stars = 4000
    xs = rng.integers(0, _WIDTH, count_stars).astype(np.int64)
    ys = rng.integers(0, _HEIGHT, count_stars).astype(np.int64)
    colors = rng.random((count_stars, 3)) * 7.3
    canvas, mark, touched, count = _buffers()

    add_star_points_numba(canvas, mark, touched, count, xs, ys, colors)

    expected = np.zeros_like(canvas)
    np.add.at(expected.reshape(-1, 3), ys * _WIDTH + xs, colors)
    np.testing.assert_array_equal(canvas, expected)
    assert _touched_set(touched, count) == sorted(set((ys * _WIDTH + xs).tolist()))
    assert int(mark.sum()) == int(count[0])


def test_2x2_matches_four_add_at_passes_and_layer_merge() -> None:
    rng = np.random.default_rng(4)
    count_stars = 900
    x0s = rng.integers(0, _WIDTH - 1, count_stars).astype(np.int64)
    y0s = rng.integers(0, _HEIGHT - 1, count_stars).astype(np.int64)
    colors = rng.random((count_stars, 3)) * 5.1
    canvas, mark, touched, count = _buffers()
    canvas[:] = (rng.random(canvas.shape) * 3.0).astype(np.float32)
    expected = canvas.copy()
    layer = np.zeros_like(canvas)

    add_star_2x2_numba(canvas, layer, mark, touched, count, x0s, y0s, colors)

    reference_layer = np.zeros_like(expected)
    flat = reference_layer.reshape(-1, 3)
    base = y0s * _WIDTH + x0s
    for offset in (base, base + 1, base + _WIDTH, base + _WIDTH + 1):
        np.add.at(flat, offset, colors)
    expected += reference_layer
    np.testing.assert_array_equal(canvas, expected)
    assert not layer.any(), "scratch layer is reset"
    assert len(_touched_set(touched, count)) == int(np.count_nonzero(reference_layer.any(axis=2)))


def test_rects_match_slice_adds_in_order() -> None:
    rng = np.random.default_rng(5)
    count_stars = 120
    x0s = rng.integers(0, _WIDTH - 1, count_stars).astype(np.int64)
    y0s = rng.integers(0, _HEIGHT - 1, count_stars).astype(np.int64)
    x1s = np.minimum(_WIDTH, x0s + rng.integers(1, 7, count_stars)).astype(np.int64)
    y1s = np.minimum(_HEIGHT, y0s + rng.integers(1, 7, count_stars)).astype(np.int64)
    colors = rng.random((count_stars, 3)) * 9.7
    canvas, mark, touched, count = _buffers()

    add_star_rects_numba(canvas, mark, touched, count, x0s, y0s, x1s, y1s, colors)

    expected = np.zeros_like(canvas)
    for i in range(count_stars):
        expected[y0s[i]:y1s[i], x0s[i]:x1s[i], :] += colors[i]
    np.testing.assert_array_equal(canvas, expected)
    assert _touched_set(touched, count) == np.flatnonzero(mark).tolist()


def test_mark_rect_clips_to_canvas_and_skips_marked_pixels() -> None:
    canvas, mark, touched, count = _buffers()
    mark_star_rect_numba(mark, touched, count, -3, -2, 2, 1)
    mark_star_rect_numba(mark, touched, count, 0, 0, 3, 1)
    mark_star_rect_numba(mark, touched, count, _WIDTH - 1, _HEIGHT - 1, _WIDTH + 4, _HEIGHT + 4)

    assert _touched_set(touched, count) == [0, 1, 2, _HEIGHT * _WIDTH - 1]


def test_rgba_conversion_matches_dense_conversion_for_listed_pixels() -> None:
    rng = np.random.default_rng(6)
    canvas = (rng.random((_HEIGHT, _WIDTH, 3)) * 300.0 - 20.0).astype(np.float32)
    canvas[rng.random((_HEIGHT, _WIDTH)) < 0.4] = 0.0
    canvas[0, 0] = (0.4, 0.2, 0.9)  # truncates to an unlit pixel
    lit = np.flatnonzero(canvas.any(axis=2)).astype(np.int64)
    rgba = np.zeros((_HEIGHT, _WIDTH, 4), dtype=np.uint8)

    star_canvas_to_rgba_numba(canvas, lit, rgba)

    np.testing.assert_array_equal(rgba, _dense_rgba(canvas))


def test_warm_up_star_kernels_runs() -> None:
    warm_up_star_kernels()
