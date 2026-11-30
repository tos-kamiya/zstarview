"""Position-independent star draw inputs are reused across position refreshes."""

from __future__ import annotations

from typing import Any

import numpy as np

from zstarview.render import stars as render_stars


def _stars(
    *,
    alt_offset: float = 0.0,
    vmag: list[float] | None = None,
) -> Any:
    return {
        "star_index": np.array([4, 7, 9, 12], dtype=np.int32),
        "alt": np.array([10.0, 20.0, 30.0, 40.0]) + alt_offset,
        "az": np.array([90.0, 120.0, 180.0, 270.0]),
        "vmag": np.array(vmag if vmag is not None else [1.0, 3.5, 5.0, 6.5]),
        "bv": np.array([0.2, np.nan, 1.1, 0.6]),
        "size_factor": np.array([1.0, 0.6, 0.4, 0.2]),
        "color_factor_base": np.array([1.0, 0.5, 0.2, 0.05]),
    }


def _style(stars: Any, **overrides: Any) -> render_stars._StarStyleArrays | None:
    values: dict[str, Any] = {
        "star_base_radius": 4.0,
        "visibility_boost": 1.0,
        "outline_bright_bodies": False,
        "outline_render_scale": 1.0,
        "draw_vmag_limit": 7.0,
        "draw_vmag_min_exclusive": 2.0,
    }
    values.update(overrides)
    return render_stars._star_style_arrays(stars, **values)


def test_position_refresh_with_equal_rows_reuses_style_arrays() -> None:
    render_stars._star_style_cache.clear()
    first = _style(_stars())
    # A refresh builds new arrays with the same catalogue rows (NaN B-V too).
    refreshed = _style(_stars(alt_offset=0.25))

    assert first is not None
    assert refreshed is first
    np.testing.assert_array_equal(first.source_index, [7, 9, 12])


def test_style_arrays_recompute_when_rows_or_settings_change() -> None:
    render_stars._star_style_cache.clear()
    first = _style(_stars())

    assert _style(_stars(vmag=[1.0, 3.5, 5.0, 6.6])) is not first
    assert _style(_stars(), visibility_boost=1.5) is not first
    assert _style(_stars(), outline_bright_bodies=True, outline_render_scale=2.0) is not first
    assert len(render_stars._star_style_cache) == render_stars._STAR_STYLE_CACHE_SIZE


def test_cached_style_arrays_match_fresh_computation() -> None:
    render_stars._star_style_cache.clear()
    cached = _style(_stars())
    render_stars._star_style_cache.clear()
    fresh = _style(_stars(alt_offset=1.0))

    assert cached is not None and fresh is not None
    for name in ("source_index", "vmag", "size_px", "star_colors"):
        np.testing.assert_array_equal(getattr(cached, name), getattr(fresh, name))


def test_style_arrays_return_none_when_no_star_is_selected() -> None:
    render_stars._star_style_cache.clear()

    assert _style(_stars(), draw_vmag_limit=0.5, draw_vmag_min_exclusive=None) is None
