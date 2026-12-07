"""Drawing order of voxel clouds relative to stars, planets and terrain."""

from types import SimpleNamespace

import pytest

import zstarview.render.pipeline as pipeline_module
import zstarview.render.zstarview_pipeline as zstarview_pipeline_module
from tests._window_render_support import (
    _make_frame,
    _make_hud,
    _make_scene,
    _make_style,
)
from zstarview.cli.args import build_export_image_argument_parser
from zstarview.cli.export_replay_args import parse_replay_args


class _Painter:
    def __init__(self) -> None:
        self._opacity = 1.0

    def save(self) -> None:
        pass

    def restore(self) -> None:
        pass

    def setCompositionMode(self, *_args, **_kwargs) -> None:
        pass

    def setOpacity(self, opacity: float) -> None:
        self._opacity = opacity

    def opacity(self) -> float:
        return self._opacity

    def fillRect(self, *_args, **_kwargs) -> None:
        pass

    def drawImage(self, *_args, **_kwargs) -> None:
        pass


def _record_layers(monkeypatch) -> list[str]:
    calls: list[str] = []
    noop = lambda *_args, **_kwargs: None  # noqa: E731
    for name in ("_clear_background_layer", "_draw_background_layer"):
        monkeypatch.setattr(zstarview_pipeline_module, name, noop)
    monkeypatch.setattr(
        zstarview_pipeline_module,
        "_draw_sky_cloud_layers",
        lambda *_args, style, **_kwargs: calls.append(
            f"sky(cloud_alpha={style.cloud_disc_alpha})"
        ),
    )
    monkeypatch.setattr(
        zstarview_pipeline_module,
        "_draw_cloud_voxel_layer",
        lambda *_args, cloud_alpha, **_kwargs: calls.append(
            f"clouds({cloud_alpha})"
        ),
    )
    monkeypatch.setattr(
        zstarview_pipeline_module,
        "_draw_terrain_foreground_layers",
        lambda *_args, **_kwargs: calls.append("terrain-foreground"),
    )
    monkeypatch.setattr(
        pipeline_module,
        "_draw_star_layer",
        lambda *_args, **_kwargs: calls.append("stars"),
    )
    monkeypatch.setattr(
        pipeline_module,
        "_draw_planet_layer",
        lambda *_args, **_kwargs: calls.append("planets"),
    )
    monkeypatch.setattr(
        pipeline_module,
        "_draw_guide_layer",
        lambda *_args, **_kwargs: calls.append("guides"),
    )
    monkeypatch.setattr(pipeline_module.render_text, "_draw_label_candidates", noop)
    monkeypatch.setattr(
        zstarview_pipeline_module.render_time_of_day_marker,
        "draw_time_of_day_marker",
        noop,
    )
    return calls


def _render(style, **kwargs) -> None:
    scene = _make_scene()
    zstarview_pipeline_module.render_base_scene_into_painter(
        _Painter(),
        frame=_make_frame(
            scene,
            SimpleNamespace(radius=600, center=(100, 100)),
            SimpleNamespace(width=lambda: 200, height=lambda: 200),
        ),
        scene=scene,
        style=style,
        hud=_make_hud(),
        compositor=object(),
        **kwargs,
    )


def test_stars_in_front_of_clouds_keeps_existing_order(monkeypatch) -> None:
    calls = _record_layers(monkeypatch)

    _render(_make_style(cloud_disc_alpha=0.2, clouds_in_front_of_stars=False))

    assert calls == [
        "sky(cloud_alpha=0.2)",
        "guides",
        "terrain-foreground",
        "stars",
        "planets",
    ]


def test_clouds_in_front_of_stars_moves_clouds_and_terrain_last(monkeypatch) -> None:
    calls = _record_layers(monkeypatch)

    _render(_make_style(cloud_disc_alpha=0.2, clouds_in_front_of_stars=True))

    assert calls == [
        "sky(cloud_alpha=0.0)",
        "stars",
        "planets",
        "clouds(0.2)",
        "guides",
        "terrain-foreground",
    ]


def test_cached_base_frame_leaves_deferred_clouds_to_caller(monkeypatch) -> None:
    calls = _record_layers(monkeypatch)

    _render(
        _make_style(cloud_disc_alpha=0.2, clouds_in_front_of_stars=True),
        draw_stars=False,
        draw_planets=False,
        draw_deferred_cloud_layers=False,
    )

    assert calls == ["sky(cloud_alpha=0.0)"]


def test_deferred_clouds_skip_simplified_view(monkeypatch) -> None:
    calls = _record_layers(monkeypatch)
    scene = _make_scene()

    zstarview_pipeline_module.render_deferred_cloud_layers_into_painter(
        _Painter(),
        frame=_make_frame(
            scene,
            SimpleNamespace(radius=600, center=(100, 100)),
            SimpleNamespace(width=lambda: 200, height=lambda: 200),
        ),
        scene=scene,
        style=_make_style(cloud_disc_alpha=0.2, clouds_in_front_of_stars=True),
        hud=_make_hud(simplified_view_enabled=True),
        compositor=object(),
    )

    assert calls == ["guides", "terrain-foreground"]


@pytest.mark.parametrize(
    ("argv", "expected"),
    [
        ([], False),
        (["--stars-over-clouds", "true"], True),
        (["--stars-over-clouds", "false"], False),
    ],
)
def test_export_image_stars_over_clouds_option(argv, expected) -> None:
    args = build_export_image_argument_parser().parse_args(argv)

    assert args.stars_over_clouds is expected


def test_gui_parser_has_no_stars_over_clouds_option() -> None:
    from zstarview.cli.args import build_main_argument_parser

    args = build_main_argument_parser().parse_args([])

    assert not hasattr(args, "stars_over_clouds")


def test_export_replay_accepts_stars_over_clouds() -> None:
    args = parse_replay_args(
        ["--list-cache-ranges", "--stars-over-clouds", "true"]
    )

    assert args.stars_over_clouds is True


def test_base_frame_cache_key_tracks_cursor_cloud_order() -> None:
    import zstarview.gui.window_render as window_render_module
    from tests._window_render_support import _WindowStub
    from zstarview.gui.window import SkyWindow
    from zstarview.gui.window_state import SkyWindowState
    from zstarview.types import ViewerData

    viewer = ViewerData(
        location=(35.0, 139.0),
        timezone_name="Asia/Tokyo",
        city_name="Tokyo",
        view_center=(45.0, 180.0),
        observer_height_m=1.7,
    )
    dummy = _WindowStub()
    dummy.width = lambda: 640
    dummy.height = lambda: 480
    dummy.visual_preset = "night"
    dummy._render_cache_stamp = lambda value: (
        window_render_module.SkyWindowRenderMixin._render_cache_stamp(dummy, value)
    )
    dummy._render_cloud_image = lambda: None
    dummy.state = SkyWindowState(render_view_center=(45.0, 180.0))

    def keys() -> tuple[tuple[object, ...], tuple[object, ...]]:
        kwargs = {
            "geometry": SimpleNamespace(center=(100, 100), radius=80),
            "celestial_data": SimpleNamespace(time=None),
            "render_viewer": viewer,
            "include_fast_overlays": False,
        }
        return (
            SkyWindow._render_frame_cache_key(dummy, **kwargs),
            SkyWindow._render_frame_cache_key(
                dummy, include_sky_layers=False, **kwargs
            ),
        )

    base_outside, foreground_outside = keys()
    dummy.state.cursor_inside_window = True
    base_inside, foreground_inside = keys()

    assert base_outside != base_inside
    assert foreground_outside == foreground_inside


@pytest.mark.parametrize(
    ("clouds_in_front", "interaction", "expected_calls"),
    [(True, False, 0), (False, False, 1), (True, True, 1)],
)
def test_volatile_layer_leaves_planets_to_present_frame_under_clouds(
    monkeypatch, clouds_in_front, interaction, expected_calls
) -> None:
    import zstarview.gui.window_render as window_render_module
    from tests._window_render_support import _WindowStub
    from zstarview.gui.window_state import SkyWindowState

    planet_calls: list[object] = []
    noop = lambda *_args, **_kwargs: None  # noqa: E731
    monkeypatch.setattr(
        window_render_module.shared_pipeline,
        "_draw_planet_layer",
        lambda *_args, **_kwargs: planet_calls.append(object()),
    )
    monkeypatch.setattr(
        window_render_module.shared_pipeline, "_draw_twinkle_layer", noop
    )
    monkeypatch.setattr(
        window_render_module, "render_hud_overlay_into_painter", noop
    )
    dummy = _WindowStub()
    dummy.state = SkyWindowState(render_view_center=(45.0, 180.0))
    dummy.state.viewport_interaction_mode = interaction
    dummy._simplified_view_active = lambda: False
    scene = _make_scene()

    window_render_module.SkyWindowRenderMixin._draw_volatile_overlay_layers(
        dummy,
        object(),
        frame=_make_frame(scene, SimpleNamespace(radius=80), None),
        render_inputs=window_render_module.RenderInputs(
            scene=scene,
            style=_make_style(clouds_in_front_of_stars=clouds_in_front),
            hud=_make_hud(),
        ),
        hover_targets=window_render_module.HoverTargets(),
    )

    assert len(planet_calls) == expected_calls


@pytest.mark.parametrize(
    ("clouds_in_front", "expected"),
    [
        (True, ["stars", "stars", "planets", "asterisms", "clouds", "overlays"]),
        (False, ["stars", "stars", "planets", "asterisms", "overlays"]),
    ],
)
def test_present_frame_draws_asterisms_under_front_clouds(
    monkeypatch, clouds_in_front, expected
) -> None:
    import zstarview.gui.window_render as window_render_module
    from tests._window_render_support import _WindowStub
    from zstarview.gui.window_state import SkyWindowState

    calls: list[str] = []
    monkeypatch.setattr(
        window_render_module.shared_pipeline,
        "_draw_star_layer",
        lambda *_args, **_kwargs: calls.append("stars"),
    )
    monkeypatch.setattr(
        window_render_module.shared_pipeline,
        "_draw_planet_layer",
        lambda *_args, **_kwargs: calls.append("planets"),
    )
    monkeypatch.setattr(
        window_render_module.render_asterisms,
        "draw_asterisms",
        lambda *_args, **_kwargs: calls.append("asterisms"),
    )
    monkeypatch.setattr(
        window_render_module,
        "render_deferred_cloud_layers_into_painter",
        lambda *_args, **_kwargs: calls.append("clouds"),
    )
    monkeypatch.setattr(
        window_render_module,
        "render_dynamic_overlay_layers_into_painter",
        lambda *_args, **_kwargs: calls.append("overlays"),
    )
    dummy = _WindowStub()
    dummy.state = SkyWindowState(render_view_center=(45.0, 180.0))
    dummy._compositor = object()
    scene = _make_scene()

    window_render_module.SkyWindowRenderMixin._draw_present_frame_layers(
        dummy,
        frame_painter=_Painter(),
        base_frame_image=object(),
        base_label_candidates=[],
        present_label_candidates=[],
        frame=_make_frame(
            scene,
            SimpleNamespace(radius=80, center=(100, 100)),
            SimpleNamespace(width=lambda: 200, height=lambda: 200),
        ),
        render_inputs=window_render_module.RenderInputs(
            scene=scene,
            style=_make_style(
                show_asterisms=True,
                clouds_in_front_of_stars=clouds_in_front,
            ),
            hud=_make_hud(),
        ),
    )

    assert calls == expected


@pytest.mark.parametrize(
    ("clouds_in_front", "expected"),
    [
        (True, ["asterisms", "stars", "planets", "clouds(0.2)"]),
        (False, ["sky(cloud_alpha=0.2)", "asterisms", "stars", "planets"]),
    ],
)
def test_export_scene_asterisms_follow_cloud_order(
    monkeypatch, clouds_in_front, expected
) -> None:
    calls = _record_layers(monkeypatch)
    monkeypatch.setattr(
        pipeline_module.render_asterisms,
        "draw_asterisms",
        lambda *_args, **_kwargs: calls.append("asterisms"),
    )

    _render(
        _make_style(
            cloud_disc_alpha=0.2,
            show_asterisms=True,
            clouds_in_front_of_stars=clouds_in_front,
        )
    )

    kept = {"asterisms", "stars", "planets", "clouds(0.2)", "sky(cloud_alpha=0.2)"}
    assert [call for call in calls if call in kept] == expected


@pytest.mark.parametrize(
    ("base", "sun_alt_deg", "expected"),
    [
        (0.2, 10.0, 0.2),
        (0.2, -4.0, 0.2),
        (0.2, -6.5, 0.25),
        (0.2, -9.0, 0.3),
        (0.2, -30.0, 0.3),
        (0.2, None, 0.2),
        (0.7, -30.0, 1.0),
        (0.0, -30.0, 0.0),
    ],
)
def test_cloud_display_opacity_rises_at_night(base, sun_alt_deg, expected) -> None:
    from zstarview.cloud_voxel_style import cloud_display_opacity

    assert cloud_display_opacity(base, sun_alt_deg) == pytest.approx(expected)


def test_cloud_voxel_layer_applies_night_opacity() -> None:
    from dataclasses import replace as dc_replace

    from zstarview.types import PlanetBody

    received: list[float] = []

    class _Compositor:
        def draw_cloud_voxel_overlay(self, _painter, *, cloud_alpha, **_kwargs):
            received.append(cloud_alpha)

    scene = _make_scene()
    sun = PlanetBody(name="sun", alt=-20.0, az=0.0, symbol="", is_visible=False)
    scene = dc_replace(
        scene,
        celestial_data=dc_replace(scene.celestial_data, planets=[sun]),
    )

    zstarview_pipeline_module._draw_cloud_voxel_layer(
        _Painter(),
        geometry=SimpleNamespace(radius=80, center=(100, 100)),
        scene=scene,
        viewer=scene.viewer,
        cloud_alpha=0.2,
        compositor=_Compositor(),
    )

    assert received == [pytest.approx(0.3)]


@pytest.mark.parametrize(
    ("base_opacity", "expected"),
    [(0.2, 0.3), (0.4, 0.6), (0.8, 1.0), (0.0, 0.0)],
)
def test_cloud_star_dimming_scales_cloud_opacity(base_opacity, expected) -> None:
    from zstarview.cloud_voxel_style import cloud_star_dimming

    assert cloud_star_dimming(base_opacity) == pytest.approx(expected)


def test_front_cloud_layer_uses_same_star_dimming_day_and_night() -> None:
    from dataclasses import replace as dc_replace

    from zstarview.types import PlanetBody

    received: list[tuple[float, float | None]] = []

    class _Compositor:
        def draw_cloud_voxel_overlay(
            self, _painter, *, cloud_alpha, star_dimming=None, **_kwargs
        ):
            received.append((cloud_alpha, star_dimming))

    base_scene = _make_scene()
    for sun_alt in (30.0, -20.0):
        sun = PlanetBody(
            name="sun", alt=sun_alt, az=0.0, symbol="", is_visible=False
        )
        scene = dc_replace(
            base_scene,
            celestial_data=dc_replace(base_scene.celestial_data, planets=[sun]),
        )
        zstarview_pipeline_module._draw_cloud_voxel_layer(
            _Painter(),
            geometry=SimpleNamespace(radius=80, center=(100, 100)),
            scene=scene,
            viewer=scene.viewer,
            cloud_alpha=0.2,
            compositor=_Compositor(),
            in_front_of_stars=True,
        )

    assert received == [
        (pytest.approx(0.2), pytest.approx(0.3)),
        (pytest.approx(0.3), pytest.approx(0.3)),
    ]


@pytest.mark.parametrize(
    ("star_dimming", "expected"),
    [
        # SourceOver: 255 * (1 - 0.4) + 100 * 0.4
        (None, 193),
        # Same strength as the opacity reproduces SourceOver.
        (0.4, 193),
        # Night: 255 * (1 - 0.8) + 100 * 0.4
        (0.8, 91),
    ],
)
def test_cloud_overlay_separates_star_dimming_from_cloud_light(
    star_dimming, expected
) -> None:
    import numpy as np
    from PySide6.QtGui import QColor, QImage, QPainter

    from zstarview.gui.composite import SkyCompositorCache
    from zstarview.types import ViewProjection

    image = QImage(21, 21, QImage.Format.Format_ARGB32_Premultiplied)
    image.fill(QColor(255, 255, 255, 255))
    cloud = np.zeros((21, 21, 4), dtype=np.uint8)
    cloud[..., :3] = 100
    cloud[..., 3] = 255
    painter = QPainter(image)
    try:
        SkyCompositorCache.draw_cloud_voxel_overlay(
            None,  # type: ignore[arg-type]
            painter,
            geometry=SimpleNamespace(center=(10, 10), radius=10),  # type: ignore[arg-type]
            projection=ViewProjection(
                view_center=(90.0, 0.0), edge_fov_deg=90.0, content_fov_deg=90.0
            ),
            cloud_rgba=cloud,
            cloud_alpha=0.4,
            star_dimming=star_dimming,
        )
    finally:
        painter.end()

    assert QColor(image.pixel(10, 10)).red() == pytest.approx(expected, abs=2)
