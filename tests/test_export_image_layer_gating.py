from __future__ import annotations

import math
import threading
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import numpy as np
import pytest

import zstarview.cli.export_image as mod
from zstarview.cli.args import SKY_OPACITY_DEFAULT
from zstarview.cloud_voxel_style import CloudVoxelMarkStyle
from zstarview.gui.window_inputs import SkyWindowRuntimeOptions
from zstarview.water_mask_interface import WaterSurfaceBandStats
from zstarview.water_overlay import WaterOverlayPoint


@pytest.fixture(autouse=True)
def isolate_export_cooldown(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    monkeypatch.setattr(mod, "CACHE_PATH", tmp_path)


@dataclass
class _City:
    display_name: str = "Test City"
    lat: float = 35.0
    lon: float = 139.0
    tz: str = "UTC"
    observer_height_m: float = 1.7
    ground_elevation_m: float | None = 35.0
    location_height_label: str | None = None
    location_height_m: float | None = None


class _Args:
    city = "Test City"
    place = None
    place_countrycode = None
    place_lang = "en"
    timezone = None
    datetime = None
    days = 0
    hours = 0
    vmag_limit = 6.0
    view_center_alt = 90.0
    view_center_az = 180.0
    cloud_stripe = ("cutout", 16, 1.0)
    theme = "night"
    vmag_brightness_multiplier = 2.5
    content_fov_deg = 100.0
    edge_fov_deg = 95.0
    observer_height_m = None
    search = ""
    list = False
    view_center_alt_specified = False
    view_center_az_specified = False
    output = None
    image_size = (1280, 720)
    layer_timeout_seconds = 30.0
    allow_partial_data = False
    include_direction_grid = False
    window_frame = "frameless"
    clear_long_lived_cache = False
    print_cache_dir = False
    sixel = False
    sky_opacity = SKY_OPACITY_DEFAULT
    sky_disc_style = "smooth"
    sky_disc_altaz_rings = "dimalt"
    sky_disc_altaz_rings_hover = "altaz"
    sky_update_interval = 60
    night_light_opacity = 0.07
    ridge_glow_opacity = 0.04
    cloud_opacity = 0.15
    geo_satellite = False
    satellite_opacity = 0.5
    aircraft_opacity = 0.5
    meteor_trails_opacity = 0.0
    meteor_trails_max_candidates = 200
    tropical_cyclone_opacity = 0.4
    precipitation_opacity = 0.6
    terrain_horizon_opacity = 0.05
    earth_guide_opacity = 0.028
    urban_outline_opacity = 0.2
    overlay_font_size = 11
    bright_bodies = "outline"
    star_base_radius = 4.0
    observation_info = "auto"
    show_dso_initial = None
    show_asterisms_initial = None
    show_guidelines_initial = None
    visibility_boost = 1.0
    urban_outline_radius_km = 2.5
    urban_outline_skyscraper_radius_km = 60.0
    urban_outline_min_height_m = 0.0
    urban_outline_max_candidates = 5000
    urban_outline_download_timeout_seconds = 120.0
    urban_outline_feature_type = "both"
    urban_outline_skyscraper_only = False
    water_surface_opacity = 0.4
    expected_render_width = 600


class _ArgsWithoutWindowFrame(_Args):
    def __getattribute__(self, name: str) -> Any:
        if name == "window_frame":
            raise AttributeError(name)
        return super().__getattribute__(name)


def _patch_common(monkeypatch, *, delta_t: timedelta) -> None:
    monkeypatch.setattr(mod, "resolve_launch_location", lambda *args, **kwargs: _City())
    monkeypatch.setattr(
        mod, "parse_launch_time_arguments", lambda *args, **kwargs: delta_t
    )
    monkeypatch.setattr(
        mod, "_load_star_catalog_for_export", lambda *_args, **_kwargs: object()
    )
    monkeypatch.setattr(mod, "_load_dso_catalog_for_export", lambda: None)
    monkeypatch.setattr(mod, "_verify_ephemeris_for_export", lambda: None)
    monkeypatch.setattr(
        mod,
        "prepare_window_catalogs",
        lambda *args, **kwargs: SimpleNamespace(
            star_catalog_np=None,
            star_catalog_lod6_indices=None,
            star_catalog_meta=None,
            dso_catalog_np=None,
            named_stars_search_all=[],
        ),
    )
    monkeypatch.setattr(
        mod, "prepare_window_viewer_data", lambda *args, **kwargs: SimpleNamespace()
    )


def test_build_window_inputs_disables_all_realtime_overlays_for_past(
    monkeypatch,
) -> None:
    _patch_common(monkeypatch, delta_t=timedelta(days=-1))

    (
        _catalogs,
        _viewer_data,
        user_options,
        _runtime_options,
        _search_overlay_target,
        _place_location,
    ) = mod._build_window_inputs_from_args(_Args())

    assert user_options.cloud_disc_alpha == 0.0
    assert user_options.aircraft_opacity == 0.0
    assert user_options.satellite_opacity == 0.0
    assert user_options.tropical_cyclone_opacity == 0.0
    assert user_options.precipitation_opacity == 0.0
    assert user_options.overlay_font_size == 11


def test_build_window_inputs_disables_all_realtime_overlays_for_future(
    monkeypatch,
) -> None:
    _patch_common(monkeypatch, delta_t=timedelta(days=1))

    (
        _catalogs,
        _viewer_data,
        user_options,
        _runtime_options,
        _search_overlay_target,
        _place_location,
    ) = mod._build_window_inputs_from_args(_Args())

    assert user_options.cloud_disc_alpha == 0.0
    assert user_options.aircraft_opacity == 0.0
    assert user_options.satellite_opacity == 0.0
    assert user_options.tropical_cyclone_opacity == 0.0
    assert user_options.precipitation_opacity == 0.0


def test_build_window_inputs_propagates_meteor_options(monkeypatch) -> None:
    _patch_common(monkeypatch, delta_t=timedelta(0))

    args = _Args()
    args.meteor_trails_opacity = 0.37
    args.meteor_trails_max_candidates = 17
    (
        _catalogs,
        _viewer_data,
        user_options,
        _runtime_options,
        _search_overlay_target,
        _place_location,
    ) = mod._build_window_inputs_from_args(args)

    assert user_options.meteor_trails_opacity == pytest.approx(0.37)
    assert user_options.meteor_trails_max_candidates == 17


def test_build_window_inputs_propagates_cloud_mark_style(monkeypatch) -> None:
    _patch_common(monkeypatch, delta_t=timedelta(0))

    args = _Args()
    args.cloud_stripe = ("cutout", 7, 1.0)
    (
        _catalogs,
        _viewer_data,
        _user_options,
        runtime_options,
        _search_overlay_target,
        _place_location,
    ) = mod._build_window_inputs_from_args(args)

    assert runtime_options.cloud_voxel_mark_style == CloudVoxelMarkStyle("cutout", 7)


def test_build_window_inputs_defaults_export_image_to_frameless(monkeypatch) -> None:
    _patch_common(monkeypatch, delta_t=timedelta(0))

    captured: dict[str, str] = {}
    real_prepare_window_runtime_options = mod.prepare_window_runtime_options

    def _capture_window_frame_mode(*args, **kwargs):
        captured["window_frame_mode"] = kwargs["window_frame_mode"]
        return real_prepare_window_runtime_options(*args, **kwargs)

    monkeypatch.setattr(
        mod, "prepare_window_runtime_options", _capture_window_frame_mode
    )

    mod._build_window_inputs_from_args(_ArgsWithoutWindowFrame())

    assert captured["window_frame_mode"] == "frameless"


def test_render_image_draws_direction_grid_when_requested(monkeypatch) -> None:
    scene = SimpleNamespace(
        viewer=SimpleNamespace(
            view_alt_deg=90.0,
            view_center=(0.0, 0.0),
            edge_fov_deg=95.0,
            content_fov_deg=100.0,
            vertical_fov_deg=45.0,
        ),
        celestial_data=SimpleNamespace(time=None),
    )
    style = SimpleNamespace(
        precipitation_opacity=0.0,
        satellite_opacity=0.0,
        aircraft_opacity=0.0,
        meteor_opacity=0.0,
        tropical_cyclone_opacity=0.0,
    )
    compositor = SimpleNamespace()
    calls: list[tuple[tuple[object, ...], dict[str, object]]] = []

    monkeypatch.setattr(
        mod, "render_base_scene_into_painter", lambda *args, **kwargs: None
    )
    monkeypatch.setattr(
        mod.render_guides,
        "draw_direction_grid_overlay",
        lambda *args, **kwargs: calls.append((args, kwargs)),
    )

    image = mod._render_image(
        image_size=(64, 64),
        viewer=scene.viewer,
        scene=scene,
        style=style,
        compositor=compositor,
        draw_direction_grid=True,
    )

    assert image.width() == 64
    assert image.height() == 64
    assert len(calls) == 1


def test_render_image_starts_with_transparent_canvas(monkeypatch) -> None:
    scene = SimpleNamespace(
        viewer=SimpleNamespace(
            view_alt_deg=90.0,
            view_center=(0.0, 0.0),
            edge_fov_deg=90.0,
            content_fov_deg=90.0,
            vertical_fov_deg=45.0,
        ),
        celestial_data=SimpleNamespace(time=None),
    )

    monkeypatch.setattr(
        mod, "render_base_scene_into_painter", lambda *args, **kwargs: None
    )

    image = mod._render_image(
        image_size=(64, 64),
        viewer=scene.viewer,
        scene=scene,
        style=SimpleNamespace(
            precipitation_opacity=0.0,
            satellite_opacity=0.0,
            aircraft_opacity=0.0,
            meteor_opacity=0.0,
            tropical_cyclone_opacity=0.0,
        ),
        compositor=SimpleNamespace(),
    )

    assert image.pixelColor(32, 48).getRgb() == (0, 0, 0, 0)
    assert image.pixelColor(0, 0).getRgb() == (0, 0, 0, 0)


def test_render_image_places_time_of_day_marker_in_top_left(monkeypatch) -> None:
    scene = SimpleNamespace(
        viewer=SimpleNamespace(
            view_alt_deg=90.0,
            view_center=(0.0, 0.0),
            edge_fov_deg=95.0,
            content_fov_deg=100.0,
            vertical_fov_deg=45.0,
        ),
        celestial_data=SimpleNamespace(time=None),
    )
    captured: dict[str, object] = {}

    def _capture_render(*args, **kwargs) -> None:
        captured["hud"] = kwargs["hud"]

    monkeypatch.setattr(mod, "render_base_scene_into_painter", _capture_render)

    mod._render_image(
        image_size=(64, 64),
        viewer=scene.viewer,
        scene=scene,
        style=SimpleNamespace(
            precipitation_opacity=0.0,
            satellite_opacity=0.0,
            aircraft_opacity=0.0,
            meteor_opacity=0.0,
            tropical_cyclone_opacity=0.0,
        ),
        compositor=SimpleNamespace(),
        draw_direction_grid=False,
    )

    assert captured["hud"].time_of_day_marker_bottom_left is False


def test_fetch_urban_outline_layer_skips_skyscraper_lookup_when_radius_zero(
    monkeypatch,
) -> None:
    viewer_data = SimpleNamespace(lat_deg=35.0, lon_deg=139.0, observer_height_m=1.7)
    runtime_options = SkyWindowRuntimeOptions(
        urban_outline_radius_km=2.5,
        urban_outline_skyscraper_radius_km=0.0,
        urban_outline_feature_type="both",
        urban_outline_min_height_m=0.0,
        urban_outline_skyscraper_only=False,
    )

    monkeypatch.setattr(mod, "_required_feature_types", lambda _mode: ())
    monkeypatch.setattr(
        mod,
        "resolve_overture_release_for_cache_root",
        lambda **_kwargs: None,
    )
    monkeypatch.setattr(
        mod,
        "select_skyscraper_seed_tiles_for_viewer",
        lambda **_kwargs: (_ for _ in ()).throw(
            AssertionError("skyscraper lookup should be skipped")
        ),
    )

    got = mod._fetch_urban_outline_layer(
        viewer_data=viewer_data,
        runtime_options=runtime_options,
        deadline=None,
    )

    assert got.outlines is None
    assert got.source == "Overture Maps"


@pytest.mark.parametrize("wall_radius", [0.0, 0.2, 4.0])
def test_fetch_overture_passes_wall_settings(monkeypatch, tmp_path: Path, wall_radius: float) -> None:
    import zstarview.cli.export_image_layers as layers

    viewer = SimpleNamespace(lat_deg=35.0, lon_deg=139.0, view_center=(0.0, 0.0), content_fov_deg=90.0)
    options = SkyWindowRuntimeOptions(
        urban_outline_radius_km=1.5,
        urban_outline_wall_radius_km=wall_radius,
        urban_outline_skyscraper_radius_km=0.0,
        urban_outline_feature_type="building",
    )
    monkeypatch.setattr(mod, "select_prepared_building_source", lambda **_: SimpleNamespace(source="overture"))
    monkeypatch.setattr(mod, "resolve_overture_release_for_cache_root", lambda **_: None)
    monkeypatch.setattr(layers, "OVERTURE_DERIVED_ROOT_DIR", tmp_path)
    monkeypatch.setattr(layers, "is_offline", lambda: False)
    monkeypatch.setattr(layers, "import_overture_buildings", lambda **_: None)
    calls = []
    monkeypatch.setattr(mod, "resolve_urban_outline_layer_for_viewer", lambda *_, **kwargs: calls.append(kwargs) or [])
    result = mod._fetch_urban_outline_layer(viewer_data=viewer, runtime_options=options, deadline=None)
    assert result.source == "Overture Maps"
    assert calls[0]["include_nearby_walls"] is True
    assert calls[0]["radius_km"] == 1.5
    assert calls[0]["wall_radius_km"] == wall_radius


def test_fetch_urban_outline_layer_uses_plateau_without_overture(monkeypatch) -> None:
    viewer_data = SimpleNamespace(
        lat_deg=35.455,
        lon_deg=133.055,
        view_center=(45.0, 180.0),
        content_fov_deg=90.0,
    )
    runtime_options = SkyWindowRuntimeOptions(
        urban_outline_radius_km=2.5,
        urban_outline_skyscraper_radius_km=60.0,
        urban_outline_feature_type="both",
        urban_outline_min_height_m=0.0,
        urban_outline_skyscraper_only=False,
    )

    monkeypatch.setattr(
        mod,
        "select_prepared_building_source",
        lambda **_kwargs: SimpleNamespace(
            source="plateau", derived_dirs=(Path("plateau") / "bldg",)
        ),
    )
    monkeypatch.setattr(
        mod,
        "resolve_urban_outline_layer_for_viewer",
        lambda *_args, **kwargs: [SimpleNamespace(source="building")],
    )
    monkeypatch.setattr(
        mod,
        "resolve_overture_release_for_cache_root",
        lambda **_kwargs: (_ for _ in ()).throw(
            AssertionError("Overture release lookup should be skipped")
        ),
    )

    result = mod._fetch_urban_outline_layer(
        viewer_data=viewer_data,
        runtime_options=runtime_options,
        deadline=None,
    )

    assert result.outlines == [SimpleNamespace(source="building")]
    assert result.source == "PLATEAU"


def test_fetch_water_overlay_layer_uses_observer_ground_and_eye_height(
    monkeypatch, caplog
) -> None:
    viewer_data = SimpleNamespace(
        lat_deg=35.0,
        lon_deg=139.0,
        observer_height_m=1.7,
        ground_elevation_m=42.0,
        view_center=(45.0, 180.0),
        content_fov_deg=110.0,
    )
    captured: dict[str, float] = {}

    def _sample_water_surface_interface_points(*_args, **kwargs):
        captured["observer_height_m"] = float(kwargs["observer_height_m"])
        captured["max_distance_km"] = float(kwargs["max_distance_km"])
        captured["azimuth_step_deg"] = float(kwargs["azimuth_step_deg"])
        return (
            (WaterOverlayPoint("water", 10.0, 20.0, 0.5, water_category="sea-500"),),
            (
                WaterSurfaceBandStats("125m", 0, 0, 0, 0),
                WaterSurfaceBandStats("250m", 0, 0, 0, 0),
                WaterSurfaceBandStats("500m", 1, 9, 1, 1),
            ),
        )

    monkeypatch.setattr(
        mod,
        "sample_water_surface_interface_points_with_stats",
        _sample_water_surface_interface_points,
    )
    monkeypatch.setattr(
        mod,
        "sample_water_overlay_points_for_observer",
        lambda **_kwargs: (),
    )
    monkeypatch.setattr(mod, "fetch_water_overlay_footprints", lambda **_kwargs: ())

    with caplog.at_level("INFO", logger="zstarview.cli.export_image"):
        got = mod._fetch_water_overlay_dots_layer(
            viewer_data=viewer_data,
            deadline=None,
        )

    assert got == [
        WaterOverlayPoint("water", 10.0, 20.0, 0.5, water_category="sea-500")
    ]
    assert captured["observer_height_m"] == 43.7
    assert captured["azimuth_step_deg"] == 2.0
    assert captured["max_distance_km"] == mod.resolve_water_scan_radius_km(
        43.7,
        minimum_distance_km=mod.DEFAULT_WATER_RADIUS_KM,
    )
    assert "Water band stats: 500m tiles=1 raw=9 collapsed=1 visible=1" in caplog.text
    assert (
        "Water mask dots: 1 visible, nearest sea dot 0.500 km, bands: 125m=0 250m=0 500m=1"
        in caplog.text
    )


def test_fetch_water_overlay_layer_passes_target_ground_sampler(monkeypatch) -> None:
    viewer_data = SimpleNamespace(
        lat_deg=35.0,
        lon_deg=139.0,
        observer_height_m=1.7,
        ground_elevation_m=42.0,
        view_center=(45.0, 180.0),
        content_fov_deg=110.0,
    )
    captured: dict[str, object] = {}

    monkeypatch.setattr(
        mod,
        "sample_water_surface_interface_points_with_stats",
        lambda **_kwargs: (
            (WaterOverlayPoint("water", 10.0, 20.0, 0.5, water_category="sea-500"),),
            (
                WaterSurfaceBandStats("125m", 0, 0, 0, 0),
                WaterSurfaceBandStats("250m", 0, 0, 0, 0),
                WaterSurfaceBandStats("500m", 1, 9, 1, 1),
            ),
        ),
    )
    monkeypatch.setattr(
        mod, "_load_or_fetch_water_overlay_footprints", lambda **_kwargs: ("footprint",)
    )

    def _sample_water_overlay_points_for_observer(*_args, **kwargs):
        captured["target_ground_elevation_m_sampler"] = kwargs[
            "target_ground_elevation_m_sampler"
        ]
        sampler = kwargs["target_ground_elevation_m_sampler"]
        if sampler is None:
            raise AssertionError("expected a DEM sampler")
        captured["sampler_value"] = float(sampler(35.0, 139.0))
        return (WaterOverlayPoint("inland", 11.0, 314.0, 1.5, water_category="lake"),)

    monkeypatch.setattr(
        mod,
        "sample_water_overlay_points_for_observer",
        _sample_water_overlay_points_for_observer,
    )

    got = mod._fetch_water_overlay_dots_layer(
        viewer_data=viewer_data,
        deadline=None,
        target_ground_sampler=lambda *_args: 77.0,
    )

    assert got == [
        WaterOverlayPoint("water", 10.0, 20.0, 0.5, water_category="sea-500"),
        WaterOverlayPoint("inland", 11.0, 314.0, 1.5, water_category="lake"),
    ]
    assert captured["target_ground_elevation_m_sampler"] is not None
    assert captured["sampler_value"] == 77.0


def test_fetch_cloud_layer_skips_clouds_in_supported_band_without_geo_satellite(
    monkeypatch,
) -> None:
    viewer_data = SimpleNamespace(
        lat_deg=51.5,
        lon_deg=-0.1,
        view_alt_deg=12.0,
        view_az_deg=180.0,
        edge_fov_deg=60.0,
    )
    user_options = SimpleNamespace(
        cloud_disc_alpha=0.2,
        geo_satellite=False,
    )

    warnings: list[str] = []
    monkeypatch.setattr(mod, "is_within_europe_band", lambda *_args: True)
    monkeypatch.setattr(
        mod.logger,
        "warning",
        lambda message, *args, **kwargs: warnings.append(
            message % args if args else message
        ),
    )

    cloud_layer = mod._fetch_cloud_layer(
        viewer_data=viewer_data,
        user_options=user_options,
        deadline=None,
    )
    assert cloud_layer == (None, None, None)
    assert warnings == [
        "Cloud rendering is unavailable for this Europe-band location without --geo-satellite true; skipping the cloud layer."
    ]


def test_fetch_cloud_layer_uses_geo_satellite_branch_when_enabled(monkeypatch) -> None:
    viewer_data = SimpleNamespace(
        lat_deg=51.5,
        lon_deg=-0.1,
        view_alt_deg=12.0,
        view_az_deg=180.0,
        edge_fov_deg=60.0,
    )
    user_options = SimpleNamespace(
        cloud_disc_alpha=0.2,
        geo_satellite=True,
    )

    calls: dict[str, object] = {}
    timeout_checks = [False, True]
    monkeypatch.setattr(
        mod,
        "_timed_out",
        lambda _deadline: timeout_checks.pop(0) if timeout_checks else False,
    )
    monkeypatch.setattr(mod, "is_within_europe_band", lambda *_args: True)
    monkeypatch.setattr(
        mod,
        "run_geo_satellite_pipeline",
        lambda **kwargs: calls.setdefault(
            "pipeline",
            SimpleNamespace(
                download=SimpleNamespace(
                    fetched_at_utc=datetime(2026, 5, 26, tzinfo=timezone.utc)
                ),
                altaz_grid=SimpleNamespace(tag="grid"),
                voxel_source=SimpleNamespace(
                    valid_mask=np.array([[True, False], [True, True]])
                ),
            ),
        ),
    )
    cloud_layer = mod._fetch_cloud_layer(
        viewer_data=viewer_data,
        user_options=user_options,
        deadline=None,
    )
    assert len(cloud_layer) == 3
    cloud_coverage_ratio, cloud_altaz_grid, voxel_source = cloud_layer

    assert "pipeline" in calls
    assert cloud_coverage_ratio == pytest.approx(0.75)
    assert cloud_altaz_grid is not None
    assert cloud_altaz_grid.tag == "grid"
    assert voxel_source is calls["pipeline"].voxel_source
    assert timeout_checks == [True]


def test_await_background_task_sets_cancel_event_on_timeout() -> None:
    cancel_event = threading.Event()
    done = threading.Event()
    thread = threading.Thread(target=lambda: None)
    failures: list[str] = []

    result = mod._await_background_task_result(
        label="cloud",
        thread=thread,
        done=done,
        state={},
        deadline=0.0,
        cancel_event=cancel_event,
        layer_failures=failures,
        allow_partial_data=True,
    )

    assert result is None
    assert cancel_event.is_set()
    assert failures == ["cloud"]


def test_fetch_terrain_horizon_layer_uses_sea_level_fallback(monkeypatch) -> None:
    viewer_data = SimpleNamespace(
        lat_deg=35.0,
        lon_deg=139.0,
        observer_height_m=1.7,
    )

    def _raise_no_tiles(**_kwargs):
        raise RuntimeError(
            "No Copernicus DEM tiles were downloaded for the requested area."
        )

    monkeypatch.setattr(mod, "fetch_copernicus_dem", _raise_no_tiles)

    got = mod._fetch_terrain_horizon_layer(viewer_data=viewer_data, deadline=None)

    assert len(got["profile_altaz"]) == 720
    assert len(got["profile_distances_m"]) == 720
    assert len(got["secondary_ridges_altaz_layers"]) >= 1
    assert len(got["secondary_ridges_distances_m_layers"]) >= 1
    assert all(math.isfinite(alt) for alt, _az in got["profile_altaz"])
    assert min(got["profile_distances_m"]) > 0.0
    assert max(got["profile_distances_m"]) == pytest.approx(
        min(got["profile_distances_m"])
    )


@pytest.mark.parametrize("cloud_source_available", [True, False])
def test_main_uses_independent_layer_deadlines(monkeypatch, cloud_source_available) -> None:
    @dataclass
    class TestRenderStyle:
        vmag_limit: float = 6.0
        cloud_disc_alpha: float = 0.15

    deadline_calls = 0
    real_deadline_after = mod._deadline_after
    utc_timezone = timezone.utc

    def _counting_deadline_after(timeout_seconds: float) -> float | None:
        nonlocal deadline_calls
        deadline_calls += 1
        return real_deadline_after(timeout_seconds)

    class _DummyTime:
        def to_datetime(self, timezone=None):
            return datetime(2026, 5, 26, tzinfo=utc_timezone)

    catalogs = SimpleNamespace(
        star_catalog_np=object(),
        star_catalog_lod6_indices=object(),
        star_catalog_meta=None,
        dso_catalog_np=None,
    )
    viewer = SimpleNamespace(
        lat_deg=51.5,
        lon_deg=-0.1,
        observer_height_m=1.7,
        ground_elevation_m=0.0,
        timezone_name="UTC",
        city_name="London",
        view_center=(12.0, 180.0),
        view_alt_deg=12.0,
        view_az_deg=180.0,
        content_fov_deg=100.0,
        vertical_fov_deg=45.0,
        height_add_m=1.7,
        location_height_label=None,
        location_height_m=0.0,
        edge_fov_deg=60.0,
    )
    user_options = SimpleNamespace(
        vmag_limit=6.0,
        sky_disc_alpha=0.05,
        sky_disc_style="smooth",
        cloud_disc_alpha=0.2,
        geo_satellite=True,
        water_overlay_opacity=0.4,
        satellite_opacity=0.2,
        terrain_horizon_opacity=0.05,
        urban_outline_opacity=0.0,
        aircraft_opacity=0.2,
        meteor_trails_opacity=0.0,
        meteor_trails_max_candidates=200,
        overlay_font_size=11,
        visual_preset="night",
        night_light_opacity=0.0,
        precipitation_opacity=0.0,
        road_light_opacity=0.0,
    )
    runtime_options = SimpleNamespace(
        delta_t=0.0,
        cloud_voxel_mark_style=CloudVoxelMarkStyle(),
        star_render_expected_width=600,
        urban_outline_skyscraper_only=False,
        urban_outline_feature_type="both",
        urban_outline_radius_km=2.5,
        urban_outline_skyscraper_radius_km=60.0,
        urban_outline_min_height_m=0.0,
    )

    monkeypatch.setattr(
        mod,
        "parse_export_image_args",
        lambda: SimpleNamespace(
            city="London",
            place=None,
            place_countrycode=None,
            place_lang="en",
            timezone=None,
            datetime=None,
            days=0,
            hours=0,
            vmag_limit=6.0,
            view_center_alt=90.0,
            view_center_az=180.0,
            cloud_stripe=("cutout", 16, 1.0),
            theme="night",
            vmag_brightness_multiplier=2.5,
            content_fov_deg=100.0,
            edge_fov_deg=95.0,
            observer_height_m=None,
            search="",
            list=False,
            view_center_alt_specified=False,
            view_center_az_specified=False,
            output="-",
            image_size=(64, 64),
            layer_timeout_seconds=30.0,
            allow_partial_data=False,
            include_direction_grid=False,
            window_frame="frameless",
            clear_long_lived_cache=False,
            print_cache_dir=False,
            sixel=False,
            sky_opacity=SKY_OPACITY_DEFAULT,
            sky_disc_style="smooth",
            sky_disc_altaz_rings="dimalt",
            sky_disc_altaz_rings_hover="altaz",
            sky_update_interval=60,
            night_light_opacity=0.0,
            ridge_glow_opacity=0.04,
            cloud_opacity=0.15,
            geo_satellite=True,
            satellite_opacity=0.2,
            aircraft_opacity=0.2,
            terrain_horizon_opacity=0.05,
            earth_guide_opacity=0.028,
            urban_outline_opacity=0.0,
            overlay_font_size=11,
            bright_bodies="outline",
            star_base_radius=4.0,
            observation_info="auto",
            show_dso_initial=None,
            show_asterisms_initial=None,
            show_guidelines_initial=None,
            visibility_boost=1.0,
            urban_outline_radius_km=2.5,
            urban_outline_skyscraper_radius_km=60.0,
            urban_outline_min_height_m=0.0,
            urban_outline_feature_type="both",
            urban_outline_skyscraper_only=False,
            water_surface_opacity=0.4,
            expected_render_width=600,
        ),
    )
    monkeypatch.setattr(mod, "setup_root_logger", lambda: None)
    monkeypatch.setattr(mod, "_deadline_after", _counting_deadline_after)
    monkeypatch.setattr(
        mod,
        "setup_app",
        lambda _name: SimpleNamespace(setQuitOnLastWindowClosed=lambda _flag: None),
    )
    monkeypatch.setattr(mod, "_load_fonts", lambda *_args: (object(), object()))
    monkeypatch.setattr(mod, "_build_compositor", lambda *_args, **_kwargs: object())
    monkeypatch.setattr(
        mod,
        "_build_window_inputs_from_args",
        lambda _args: (catalogs, viewer, user_options, runtime_options, None, None),
    )
    monkeypatch.setattr(mod, "load_ephemeris", lambda: object())
    monkeypatch.setattr(
        mod,
        "compute_sky_snapshot",
        lambda **_kwargs: {
            "celestial": SimpleNamespace(
                time=_DummyTime(),
                planets=[SimpleNamespace(name="sun", alt=-10.0, az=300.0)],
            ),
            "sky_disc": None,
        },
    )
    monkeypatch.setattr(mod, "is_within_europe_band", lambda *_args: True)
    monkeypatch.setattr(
        mod,
        "_fetch_cloud_layer",
        lambda **_kwargs: (
            (1.0, None, SimpleNamespace()) if cloud_source_available else (None, None, None)
        ),
    )
    monkeypatch.setattr(
        mod,
        "render_cloud_voxel_image",
        lambda *_args, **_kwargs: np.zeros((3, 3, 4), dtype=np.uint8),
    )
    monkeypatch.setattr(
        mod,
        "_fetch_terrain_horizon_layer",
        lambda **_kwargs: {
            "profile_altaz": [(0.0, 0.0)],
            "profile_distances_m": [0.0],
            "secondary_ridges_altaz_layers": [],
            "secondary_ridges_distances_m_layers": [],
        },
    )
    monkeypatch.setattr(
        mod, "_build_water_target_ground_sampler", lambda **_kwargs: lambda *_args: 0.0
    )
    monkeypatch.setattr(
        mod,
        "_fetch_water_overlay_layer",
        lambda **_kwargs: {"dots": [], "polylines": []},
    )
    monkeypatch.setattr(mod, "_fetch_aircraft_snapshots", lambda **_kwargs: [])
    monkeypatch.setattr(mod, "_fetch_satellite_records_by_group", lambda **_kwargs: {})
    monkeypatch.setattr(
        mod,
        "_build_render_style",
        lambda **_kwargs: TestRenderStyle(),
    )
    monkeypatch.setattr(
        mod, "_write_export_overlay_summary_to_stderr", lambda **_kwargs: None
    )
    def render_image(**kwargs):
        assert kwargs["style"].cloud_disc_alpha == (0.15 if cloud_source_available else 0.0)
        return SimpleNamespace()

    monkeypatch.setattr(mod, "_render_image", render_image)
    monkeypatch.setattr(mod, "_write_png_to_stdout", lambda _image, **_kwargs: True)

    mod.main()

    assert deadline_calls == 6


def test_main_parallelizes_independent_export_layers(monkeypatch) -> None:
    _patch_common(monkeypatch, delta_t=timedelta(0))

    phase1_release = threading.Event()
    phase2_release = threading.Event()
    started: list[str] = []
    started_events = {
        "aircraft": threading.Event(),
        "satellite": threading.Event(),
        "terrain": threading.Event(),
        "urban": threading.Event(),
        "nightlight": threading.Event(),
        "water": threading.Event(),
    }
    lock = threading.Lock()
    night_light_kwargs: dict[str, object] = {}

    def _record_start(name: str) -> None:
        with lock:
            started.append(name)
        started_events[name].set()

    def _make_blocking_task(
        name: str,
        result: object,
        *,
        release_event: threading.Event,
    ):
        def _task(**_kwargs):
            _record_start(name)
            if not release_event.wait(timeout=2.0):
                raise RuntimeError(f"{name} task did not receive release signal")
            return result

        return _task

    catalogs = SimpleNamespace(
        star_catalog_np=object(),
        star_catalog_lod6_indices=object(),
        star_catalog_meta=None,
        dso_catalog_np=None,
    )
    viewer = SimpleNamespace(
        lat_deg=51.5,
        lon_deg=-0.1,
        observer_height_m=1.7,
        ground_elevation_m=35.0,
        timezone_name="UTC",
        city_name="London",
        view_alt_deg=12.0,
        view_az_deg=180.0,
        edge_fov_deg=60.0,
        content_fov_deg=100.0,
        vertical_fov_deg=45.0,
        view_center=(0.0, 0.0),
        height_add_m=1.7,
        location_height_label=None,
        location_height_m=0.0,
    )
    user_options = SimpleNamespace(
        vmag_limit=6.0,
        sky_disc_alpha=0.05,
        sky_disc_style="smooth",
        cloud_disc_alpha=0.0,
        geo_satellite=False,
        satellite_opacity=0.2,
        water_overlay_opacity=0.4,
        aircraft_opacity=0.2,
        meteor_trails_opacity=0.0,
        meteor_trails_max_candidates=200,
        terrain_horizon_opacity=0.05,
        urban_outline_opacity=0.2,
        night_light_opacity=0.07,
        overlay_font_size=11,
        visual_preset="night",
        precipitation_opacity=0.0,
        road_light_opacity=0.0,
    )
    runtime_options = SimpleNamespace(
        delta_t=0.0,
        star_render_expected_width=600,
        urban_outline_skyscraper_only=False,
        urban_outline_feature_type="both",
        urban_outline_radius_km=2.5,
        urban_outline_skyscraper_radius_km=60.0,
        urban_outline_min_height_m=0.0,
        urban_outline_max_candidates=5000,
    )

    class _DummyTime:
        def to_datetime(self, timezone=None):
            return datetime(2026, 5, 26, tzinfo=timezone)

    monkeypatch.setattr(
        mod,
        "parse_export_image_args",
        lambda: SimpleNamespace(
            city="London",
            place=None,
            place_countrycode=None,
            place_lang="en",
            timezone=None,
            datetime=None,
            days=0,
            hours=0,
            vmag_limit=6.0,
            view_center_alt=90.0,
            view_center_az=180.0,
            cloud_stripe=("cutout", 16, 1.0),
            theme="night",
            vmag_brightness_multiplier=2.5,
            content_fov_deg=100.0,
            edge_fov_deg=95.0,
            observer_height_m=None,
            search="",
            list=False,
            view_center_alt_specified=False,
            view_center_az_specified=False,
            output="-",
            image_size=(64, 64),
            layer_timeout_seconds=30.0,
            allow_partial_data=False,
            include_direction_grid=False,
            window_frame="frameless",
            clear_long_lived_cache=False,
            print_cache_dir=False,
            sixel=False,
            sky_opacity=SKY_OPACITY_DEFAULT,
            sky_disc_style="smooth",
            sky_disc_altaz_rings="dimalt",
            sky_disc_altaz_rings_hover="altaz",
            sky_update_interval=60,
            night_light_opacity=0.07,
            ridge_glow_opacity=0.04,
            cloud_opacity=0.0,
            geo_satellite=False,
            satellite_opacity=0.2,
            aircraft_opacity=0.2,
            terrain_horizon_opacity=0.05,
            earth_guide_opacity=0.028,
            urban_outline_opacity=0.2,
            overlay_font_size=11,
            bright_bodies="outline",
            star_base_radius=4.0,
            observation_info="auto",
            show_dso_initial=None,
            show_asterisms_initial=None,
            show_guidelines_initial=None,
            visibility_boost=1.0,
            urban_outline_radius_km=2.5,
            urban_outline_skyscraper_radius_km=60.0,
            urban_outline_min_height_m=0.0,
            urban_outline_feature_type="both",
            urban_outline_skyscraper_only=False,
            water_surface_opacity=0.4,
            expected_render_width=600,
        ),
    )
    monkeypatch.setattr(mod, "setup_root_logger", lambda: None)
    monkeypatch.setattr(
        mod,
        "setup_app",
        lambda _name: SimpleNamespace(setQuitOnLastWindowClosed=lambda _flag: None),
    )
    monkeypatch.setattr(mod, "_load_fonts", lambda *_args: (object(), object()))
    monkeypatch.setattr(mod, "_build_compositor", lambda *_args, **_kwargs: object())
    monkeypatch.setattr(
        mod,
        "_build_window_inputs_from_args",
        lambda _args: (catalogs, viewer, user_options, runtime_options, None, None),
    )
    monkeypatch.setattr(mod, "load_ephemeris", lambda: object())
    monkeypatch.setattr(
        mod,
        "compute_sky_snapshot",
        lambda **_kwargs: {
            "celestial": SimpleNamespace(
                time=_DummyTime(),
                planets=[SimpleNamespace(name="sun", alt=-10.0)],
            ),
            "sky_disc": None,
        },
    )
    monkeypatch.setattr(
        mod,
        "_fetch_aircraft_snapshots",
        _make_blocking_task(
            "aircraft",
            [],
            release_event=phase1_release,
        ),
    )
    monkeypatch.setattr(
        mod,
        "_fetch_satellite_records_by_group",
        _make_blocking_task(
            "satellite",
            {},
            release_event=phase1_release,
        ),
    )
    monkeypatch.setattr(
        mod,
        "_fetch_terrain_horizon_layer",
        _make_blocking_task(
            "terrain",
            {
                "profile_altaz": [(0.0, 0.0)],
                "profile_distances_m": [0.0],
                "secondary_ridges_altaz_layers": [],
                "secondary_ridges_distances_m_layers": [],
                "sample_distances_m": None,
                "sample_terrain_elevation_m": None,
                "ground_elevation_m": 42.0,
            },
            release_event=phase1_release,
        ),
    )
    monkeypatch.setattr(
        mod,
        "_fetch_urban_outline_layer",
        _make_blocking_task(
            "urban",
            [],
            release_event=phase2_release,
        ),
    )

    def _compute_night_light(**kwargs):
        night_light_kwargs.update(kwargs)
        return _make_blocking_task(
            "nightlight",
            SimpleNamespace(),
            release_event=phase2_release,
        )()

    monkeypatch.setattr(mod, "compute_night_light_glow_profile", _compute_night_light)
    monkeypatch.setattr(
        mod,
        "_fetch_water_overlay_layer",
        _make_blocking_task(
            "water",
            {"dots": [], "polylines": []},
            release_event=phase2_release,
        ),
    )
    monkeypatch.setattr(
        mod,
        "_build_render_style",
        lambda **_kwargs: SimpleNamespace(vmag_limit=6.0),
    )
    monkeypatch.setattr(
        mod, "_write_export_overlay_summary_to_stderr", lambda **_kwargs: None
    )
    monkeypatch.setattr(mod, "_render_image", lambda **_kwargs: SimpleNamespace())
    monkeypatch.setattr(mod, "_write_png_to_stdout", lambda _image, **_kwargs: True)

    main_thread = threading.Thread(target=mod.main)
    main_thread.start()

    assert started_events["aircraft"].wait(timeout=2.0)
    assert started_events["satellite"].wait(timeout=2.0)
    assert started_events["terrain"].wait(timeout=2.0)
    assert set(started) == {"aircraft", "satellite", "terrain"}

    phase1_release.set()

    assert started_events["urban"].wait(timeout=2.0)
    assert started_events["nightlight"].wait(timeout=2.0)
    assert started_events["water"].wait(timeout=2.0)
    assert started.index("terrain") < started.index("urban")
    assert started.index("terrain") < started.index("nightlight")
    assert started.index("terrain") < started.index("water")

    phase2_release.set()
    main_thread.join(timeout=2.0)
    assert not main_thread.is_alive()
    assert night_light_kwargs["observer_elevation_m"] == pytest.approx(43.7)


def test_export_place_search_lists_all_candidates(monkeypatch, capsys) -> None:
    from zstarview.search import resolver as search_resolver
    from zstarview.search.models import SearchJumpTarget, SearchResolution

    _patch_common(monkeypatch, delta_t=timedelta(0))
    args = _Args()
    args.search_place = "Station"
    args.search_place_countrycode = "jp"
    args.search_place_lang = "ja"
    args.list = True
    targets = tuple(SearchJumpTarget(label=name, kind="place", sort_key=(i, name), object_key=name)
                    for i, name in enumerate(("First", "Second")))
    calls = []
    def resolve(query, **kwargs):
        calls.append((query, kwargs))
        return SearchResolution(query=query, candidates=targets)
    monkeypatch.setattr(search_resolver, "resolve_place_search", resolve)
    with pytest.raises(SystemExit) as exc:
        mod._build_window_inputs_from_args(args)
    assert exc.value.code == 0
    assert calls == [("Station", {"countrycode": "jp", "language": "ja"})]
    assert "label=First" in capsys.readouterr().out


def test_export_place_search_rejects_ambiguous_result(monkeypatch, capsys) -> None:
    from zstarview.search import resolver as search_resolver
    from zstarview.search.models import SearchJumpTarget, SearchResolution

    _patch_common(monkeypatch, delta_t=timedelta(0))
    args = _Args()
    args.search_place = "Station"
    args.search_place_countrycode = None
    args.search_place_lang = None
    targets = tuple(SearchJumpTarget(label=name, kind="place", sort_key=(i, name))
                    for i, name in enumerate(("First", "Second")))
    monkeypatch.setattr(search_resolver, "resolve_place_search", lambda query, **kwargs:
                        SearchResolution(query=query, candidates=targets))
    with pytest.raises(SystemExit) as exc:
        mod._build_window_inputs_from_args(args)
    assert exc.value.code == 1
    assert "label=First" in capsys.readouterr().err


def test_export_place_search_keeps_observer_and_centers_target(monkeypatch) -> None:
    from zstarview.cli import export_image_inputs
    from zstarview.search import resolver as search_resolver
    from zstarview.search.models import SearchJumpTarget, SearchResolution
    from zstarview.types import ViewerData

    _patch_common(monkeypatch, delta_t=timedelta(0))
    args = _Args()
    args.search_place = "Station"
    args.search_place_countrycode = None
    args.search_place_lang = None
    args.view_center_alt_specified = True
    args.view_center_alt = 10.0
    target = SearchJumpTarget(label="Station", kind="place", sort_key=(0.0, "station"),
                              latitude_deg=36.0, longitude_deg=140.0)
    monkeypatch.setattr(search_resolver, "resolve_place_search", lambda query, **kwargs:
                        SearchResolution(query=query, candidates=(target,), selected_target=target))
    monkeypatch.setattr(mod, "prepare_window_viewer_data", lambda *_a, **_kw: ViewerData(
        location=(35.0, 139.0), timezone_name="UTC", city_name="Test City",
        view_center=(10.0, 180.0), observer_height_m=1.7))
    observed = []
    def project(_target, **kwargs):
        observed.append((kwargs["observer_lat"], kwargs["observer_lon"]))
        return 12.5, 220.0
    monkeypatch.setattr(export_image_inputs, "compute_search_target_altaz", project)
    _, viewer, _, _, overlay, _ = mod._build_window_inputs_from_args(args)
    assert observed == [(35.0, 139.0)]
    assert viewer.view_center == (10.0, 220.0)
    assert overlay.label == "Station"
    assert (overlay.alt_deg, overlay.az_deg) == (12.5, 220.0)


def test_export_place_search_reports_unreachable_service(monkeypatch, capsys) -> None:
    from zstarview.location_resolver import PlaceSearchNetworkError
    from zstarview.search import resolver as search_resolver

    _patch_common(monkeypatch, delta_t=timedelta(0))
    args = _Args()
    args.search_place = "Station"
    args.search_place_countrycode = None
    args.search_place_lang = None

    def unreachable(query, **_kwargs):
        raise PlaceSearchNetworkError("Place search requires a network connection")

    monkeypatch.setattr(search_resolver, "resolve_place_search", unreachable)
    with pytest.raises(SystemExit) as exc:
        mod._build_window_inputs_from_args(args)
    assert exc.value.code == 1
    err = capsys.readouterr().err
    assert "Search for 'Station' could not be completed:" in err
    assert "No search candidates" not in err


def test_export_place_search_reports_no_candidates(monkeypatch, capsys) -> None:
    from zstarview.search import resolver as search_resolver
    from zstarview.search.models import SearchResolution

    _patch_common(monkeypatch, delta_t=timedelta(0))
    args = _Args()
    args.search_place = "Nowhere"
    args.search_place_countrycode = None
    args.search_place_lang = None
    monkeypatch.setattr(
        search_resolver,
        "resolve_place_search",
        lambda query, **_kwargs: SearchResolution(query=query, candidates=()),
    )
    with pytest.raises(SystemExit) as exc:
        mod._build_window_inputs_from_args(args)
    assert exc.value.code == 1
    assert "No search candidates found for 'Nowhere'" in capsys.readouterr().err
