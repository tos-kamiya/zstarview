from __future__ import annotations

import math
from datetime import datetime, timedelta, timezone

import astropy.time
import astropy.units as u
import numpy as np
import pytest
from astropy.coordinates import EarthLocation

from zstarview.astro import (
    StarCatalogArrays,
    apply_icrs_to_altaz_matrix,
    build_icrs_to_altaz_matrix,
)
from zstarview.gui.timelapse_preview import (
    DEFAULT_TIMELAPSE_TIME_SCALE,
    TimelapsePreviewConfig,
    TimelapsePreviewSession,
    altaz_deg_to_neu_vector,
    build_diurnal_rotation_matrix,
    format_timelapse_elapsed,
    interpolate_planet_body,
    neu_vector_to_altaz_deg,
)
from zstarview.types import PlanetBody


def _angular_separation_deg(
    alt1: np.ndarray,
    az1: np.ndarray,
    alt2: np.ndarray,
    az2: np.ndarray,
) -> np.ndarray:
    a1 = np.radians(alt1)
    z1 = np.radians(az1)
    a2 = np.radians(alt2)
    z2 = np.radians(az2)
    cos_sep = np.sin(a1) * np.sin(a2) + np.cos(a1) * np.cos(a2) * np.cos(z1 - z2)
    return np.degrees(np.arccos(np.clip(cos_sep, -1.0, 1.0)))


def _sample_star_catalog() -> StarCatalogArrays:
    ra_deg = np.array([0.0, 45.0, 90.0, 135.0, 180.0, 270.0], dtype=np.float64)
    dec_deg = np.array([0.0, 30.0, -20.0, 60.0, -45.0, 10.0], dtype=np.float64)
    ra_rad = np.radians(ra_deg)
    dec_rad = np.radians(dec_deg)
    unit_vectors = np.column_stack(
        (
            np.cos(dec_rad) * np.cos(ra_rad),
            np.cos(dec_rad) * np.sin(ra_rad),
            np.sin(dec_rad),
        )
    )
    vmag = np.array([0.5, 2.0, 3.8, 4.0, 4.5, 6.0], dtype=np.float64)
    return {
        "catalog_index": np.arange(len(vmag), dtype=np.int32),
        "unit_vectors": unit_vectors,
        "vmag": vmag,
        "bv": np.zeros_like(vmag),
        "size_scale": np.ones_like(vmag),
        "color_base": np.ones_like(vmag),
    }


@pytest.mark.parametrize("lat_deg", [35.68, 0.0, -33.86])
@pytest.mark.parametrize("delta_hours", [1.0, 6.0, 12.0, 24.0])
def test_diurnal_rotation_matches_astropy_within_small_tolerance(
    lat_deg: float,
    delta_hours: float,
) -> None:
    lon_deg = 139.76
    t0 = astropy.time.Time(datetime(2026, 6, 15, 12, 0, 0, tzinfo=timezone.utc))
    t1 = astropy.time.Time(
        datetime(2026, 6, 15, 12, 0, 0, tzinfo=timezone.utc)
        + timedelta(hours=delta_hours)
    )
    location = EarthLocation(lat=lat_deg * u.deg, lon=lon_deg * u.deg, height=0.0 * u.m)

    catalog = _sample_star_catalog()
    unit_vectors = catalog["unit_vectors"]

    m0 = build_icrs_to_altaz_matrix(t0, location)
    m1_exact = build_icrs_to_altaz_matrix(t1, location)
    alt_exact, az_exact = apply_icrs_to_altaz_matrix(unit_vectors, m1_exact)

    rot = build_diurnal_rotation_matrix(lat_deg, delta_hours * 3600.0)
    alt_fast, az_fast = apply_icrs_to_altaz_matrix(unit_vectors, rot @ m0)

    sep_deg = _angular_separation_deg(alt_exact, az_exact, alt_fast, az_fast)
    assert float(np.max(sep_deg)) < 0.02


def test_session_filters_body_and_trail_vmag_and_advances_time() -> None:
    t0 = astropy.time.Time(datetime(2026, 12, 15, 12, 0, 0, tzinfo=timezone.utc))
    catalog = _sample_star_catalog()
    planets = [
        PlanetBody(name="sun", alt=10.0, az=180.0, symbol="S", is_visible=True),
        PlanetBody(name="moon", alt=30.0, az=120.0, symbol="M", is_visible=True),
    ]
    cfg = TimelapsePreviewConfig(
        time_scale=DEFAULT_TIMELAPSE_TIME_SCALE,
        star_body_vmag_limit=6.0,
        star_trail_vmag_limit=4.0,
    )
    session = TimelapsePreviewSession.start(
        start_time=t0,
        start_monotonic_s=100.0,
        lat_deg=35.68,
        lon_deg=139.76,
        observer_height_m=10.0,
        star_catalog_np=catalog,
        initial_planets=planets,
        config=cfg,
    )

    assert len(session.current_stars["star_index"]) == 6
    assert float(np.max(session.current_stars["vmag"])) <= 6.0
    assert len(session.trail_star_local_indices) == 4
    assert float(np.max(session.trail_star_vmag)) <= 4.0

    # Advance 10 real seconds -> 10 * DEFAULT_TIMELAPSE_TIME_SCALE virtual seconds
    session.advance_to_monotonic(110.0)
    assert math.isclose(
        session.elapsed_virtual_seconds,
        10.0 * DEFAULT_TIMELAPSE_TIME_SCALE,
        rel_tol=1e-9,
    )
    assert math.isclose(session.elapsed_real_seconds, 10.0, rel_tol=1e-9)


def test_planet_interpolation_handles_azimuth_wraparound() -> None:
    body_a = PlanetBody(
        name="mars", alt=20.0, az=355.0, symbol="Ma", is_visible=True, vmag=1.0
    )
    body_b = PlanetBody(
        name="mars", alt=22.0, az=5.0, symbol="Ma", is_visible=True, vmag=1.2
    )
    mid = interpolate_planet_body(
        body_a,
        body_b,
        0.5,
        view_center=(20.0, 0.0),
        content_fov_deg=115.0,
    )
    assert mid.az < 2.0 or mid.az > 358.0
    assert 20.5 < mid.alt < 21.6
    assert mid.vmag is not None and math.isclose(mid.vmag, 1.1, rel_tol=1e-6)


def test_planet_prefetch_schedule_and_pruning() -> None:
    t0 = astropy.time.Time(datetime(2026, 12, 15, 12, 0, 0, tzinfo=timezone.utc))
    catalog = _sample_star_catalog()
    sun0 = PlanetBody(name="sun", alt=10.0, az=180.0, symbol="S", is_visible=True)
    cfg = TimelapsePreviewConfig(
        planet_sample_step_seconds=900.0,
        planet_prefetch_horizon_seconds=3600.0,
        planet_prefetch_refill_seconds=1800.0,
    )
    session = TimelapsePreviewSession.start(
        start_time=t0,
        start_monotonic_s=0.0,
        lat_deg=35.68,
        lon_deg=139.76,
        observer_height_m=0.0,
        star_catalog_np=catalog,
        initial_planets=[sun0],
        config=cfg,
    )

    offsets = session.next_planet_prefetch_times()
    assert offsets == [900.0, 1800.0, 2700.0, 3600.0]
    assert session.next_planet_prefetch_times() == []

    session.add_planet_samples(
        [
            (
                t_s,
                [
                    PlanetBody(
                        name="sun",
                        alt=10.0 - t_s / 360.0,
                        az=180.0 + t_s / 240.0,
                        symbol="S",
                        is_visible=True,
                    )
                ],
            )
            for t_s in offsets
        ]
    )
    assert session.next_planet_prefetch_times() == []

    # Advancing past 1800s drops expired t=0 sample while keeping bracket around t_now
    session.advance_to_elapsed(2250.0)
    remaining_times = [s.elapsed_seconds for s in session.planet_trail_samples]
    assert remaining_times[0] == 1800.0
    bodies = session.current_planets(view_center=(5.0, 180.0), content_fov_deg=115.0)
    assert len(bodies) == 1
    assert bodies[0].name == "sun"


def test_format_timelapse_elapsed() -> None:
    assert format_timelapse_elapsed(0.0, time_scale=500.0) == "+00h 00m (x500)"
    assert format_timelapse_elapsed(5520.0, time_scale=500.0) == "+01h 32m (x500)"
    assert (
        format_timelapse_elapsed(26.0 * 3600.0 + 15.0 * 60.0, time_scale=500.0)
        == "+1d 02h 15m (x500)"
    )


def test_neu_roundtrip() -> None:
    vec = altaz_deg_to_neu_vector(42.5, 213.75)
    alt, az = neu_vector_to_altaz_deg(vec)
    assert math.isclose(alt, 42.5, abs_tol=1e-6)
    assert math.isclose(az, 213.75, abs_tol=1e-6)


def test_decay_lut_is_monotonic_and_converges_to_zero() -> None:
    from zstarview.render.timelapse_preview import build_decay_lut

    lut = build_decay_lut(0.98, min_step=1)
    assert lut.shape == (256,)
    assert int(lut[0]) == 0
    # Monotonic non-decreasing (preserves premultiplied alpha invariant)
    assert np.all(np.diff(lut.astype(np.int16)) >= 0)
    # Every non-zero value strictly decreases so 8-bit trails never stall
    assert np.all(lut[1:] < np.arange(1, 256, dtype=np.uint8))

    # Repeated application converges completely to 0
    val = np.arange(256, dtype=np.uint8)
    for _ in range(256):
        val = lut[val]
    assert int(np.max(val)) == 0


def test_project_altaz_arrays_matches_scalar_projection() -> None:
    from zstarview.astro import altaz_to_normalized_xy
    from zstarview.render.geometry import normalized_to_screen_xy
    from zstarview.render.timelapse_preview import project_altaz_arrays_to_screen
    from zstarview.types import ScreenGeometry

    geometry = ScreenGeometry(center=(300, 250), radius=200)
    view_center = (15.0, 180.0)
    alts = np.array([5.0, 45.0, -10.0, 80.0])
    azs = np.array([170.0, 210.0, 185.0, 10.0])
    px, py, in_fov = project_altaz_arrays_to_screen(
        alts,
        azs,
        view_center=view_center,
        edge_fov_deg=90.0,
        content_fov_deg=115.0,
        geometry=geometry,
    )
    for idx in range(len(alts)):
        nx, ny = altaz_to_normalized_xy(
            float(alts[idx]), float(azs[idx]), view_center, edge_fov_deg=90.0
        )
        sx, sy = normalized_to_screen_xy(nx, ny, geometry)
        assert math.isclose(float(px[idx]), sx, abs_tol=1e-4)
        assert math.isclose(float(py[idx]), sy, abs_tol=1e-4)
    assert bool(in_fov[0]) is True


def test_trail_buffer_stamps_and_decays_to_transparent() -> None:
    from PySide6.QtCore import QRect
    from PySide6.QtGui import QFont
    from PySide6.QtWidgets import QApplication

    from zstarview.render.render_types import FrameContext, RenderStyle
    from zstarview.render.timelapse_preview import TimelapseTrailBuffer
    from zstarview.types import CelestialData, ScreenGeometry, ViewerData

    _app = QApplication.instance() or QApplication([])
    t0 = astropy.time.Time(datetime(2026, 12, 15, 12, 0, 0, tzinfo=timezone.utc))
    catalog = _sample_star_catalog()
    moon0 = PlanetBody(name="moon", alt=20.0, az=180.0, symbol="M", is_visible=True)
    cfg = TimelapsePreviewConfig(
        time_scale=500.0,
        trail_half_life_real_seconds=0.5,
        trail_decay_interval_real_seconds=0.1,
    )
    session = TimelapsePreviewSession.start(
        start_time=t0,
        start_monotonic_s=0.0,
        lat_deg=35.68,
        lon_deg=139.76,
        observer_height_m=10.0,
        star_catalog_np=catalog,
        initial_planets=[moon0],
        config=cfg,
    )
    viewer = ViewerData(
        location=(35.68, 139.76),
        timezone_name="Asia/Tokyo",
        city_name="Tokyo",
        view_center=(20.0, 180.0),
    )
    frame = FrameContext(
        viewer=viewer,
        time_obj=t0,
        geometry=ScreenGeometry(center=(100, 100), radius=90),
        viewport_rect=QRect(0, 0, 200, 200),
    )
    style = RenderStyle(
        visual_preset="night",
        text_font=QFont(),
        status_line_font=QFont(),
        show_background_gradient=False,
        show_custom_window_frame=False,
        show_observation_info=False,
        show_dso=False,
        show_asterisms=False,
        show_guidelines=False,
        moon_style="marker",
        moon_scale=1,
        bright_bodies_mode="outline",
        star_base_radius=3.0,
        star_visibility_boost=1.0,
        asterism_visibility_boost=1.0,
        earth_guide_visibility_boost=1.0,
        vmag_limit=6.0,
        sky_disc_altaz_rings="off",
        sky_disc_altaz_rings_hover="off",
        cloud_disc_alpha=0.0,
        satellite_opacity=0.0,
        terrain_horizon_opacity=0.0,
        earth_guide_opacity=0.0,
    )

    def _cel(planets: list[PlanetBody]) -> CelestialData:
        return CelestialData(
            time=session.current_time,
            planets=planets,
            stars=session.current_stars,
            deep_sky_objects={
                "id": np.array([], dtype=object),
                "name": np.array([], dtype=object),
                "type": np.array([], dtype=object),
                "alt": np.array([], dtype=float),
                "az": np.array([], dtype=float),
                "vmag": np.array([], dtype=float),
                "major_arcmin": np.array([], dtype=float),
                "minor_arcmin": np.array([], dtype=float),
                "pa_deg": np.array([], dtype=float),
            },
            celestial_equator_points=[],
            ecliptic_points=[],
            horizon_points=[],
        )

    buf = TimelapseTrailBuffer(config=cfg)
    # Initial frame seeds buffer (transparent)
    img0 = buf.update_and_get_image(
        session=session,
        celestial_data=_cel([moon0]),
        frame=frame,
        style=style,
        current_planets=[moon0],
        line_width_scale=1.0,
    )
    arr0 = np.frombuffer(img0.bits(), dtype=np.uint8)
    assert int(np.max(arr0)) == 0

    # Advance and move Moon -> stamps visible pixels into buffer
    session.advance_to_elapsed(100.0)
    moon1 = PlanetBody(name="moon", alt=22.0, az=184.0, symbol="M", is_visible=True)
    img1 = buf.update_and_get_image(
        session=session,
        celestial_data=_cel([moon1]),
        frame=frame,
        style=style,
        current_planets=[moon1],
        line_width_scale=1.0,
    )
    peak_after_stamp = int(np.max(np.frombuffer(img1.bits(), dtype=np.uint8)))
    assert peak_after_stamp > 100

    # Applying decay without further stamping reduces pixel peak cleanly
    buf._apply_decay_if_due(session.elapsed_real_seconds + 0.5)
    peak_after_decay = int(np.max(np.frombuffer(img1.bits(), dtype=np.uint8)))
    assert peak_after_decay < peak_after_stamp


def test_sky_disc_cache_falls_back_to_black_when_over_budget(monkeypatch) -> None:
    from zstarview.render import timelapse_preview as render_tl
    from zstarview.types import ScreenGeometry, ViewerData

    cfg = TimelapsePreviewConfig(
        sky_disc_max_dim_px=24,
        sky_disc_min_dim_px=16,
        sky_disc_sun_alt_step_deg=0.5,
        sky_disc_budget_ms=5.0,
        sky_disc_slow_strikes_limit=2,
    )
    cache = render_tl.TimelapseSkyDiscCache(config=cfg)
    viewer = ViewerData(
        location=(35.68, 139.76),
        timezone_name="Asia/Tokyo",
        city_name="Tokyo",
        view_center=(5.0, 180.0),
    )
    geometry = ScreenGeometry(center=(200, 200), radius=180)

    clock = iter([1.000, 1.010, 2.000, 2.010])
    monkeypatch.setattr(render_tl.time, "perf_counter", lambda: next(clock))

    img1 = cache.render(
        full_w=400,
        full_h=400,
        geometry=geometry,
        viewer=viewer,
        sun_altaz=(10.0, 180.0),
        sky_disc_alpha=0.27,
        aerosol_optical_depth=0.15,
    )
    assert img1 is not None
    assert cache.fallback_black is False

    img_cached = cache.render(
        full_w=400,
        full_h=400,
        geometry=geometry,
        viewer=viewer,
        sun_altaz=(10.1, 180.1),
        sky_disc_alpha=0.27,
        aerosol_optical_depth=0.15,
    )
    assert img_cached is img1

    img2 = cache.render(
        full_w=400,
        full_h=400,
        geometry=geometry,
        viewer=viewer,
        sun_altaz=(8.0, 182.0),
        sky_disc_alpha=0.27,
        aerosol_optical_depth=0.15,
    )
    assert img2 is None
    assert cache.fallback_black is True


def test_format_overlay_info_lines_appends_time_suffix() -> None:
    from zstarview.render.background import format_overlay_info_lines
    from zstarview.types import CelestialData, ViewerData

    t0 = astropy.time.Time(datetime(2026, 12, 15, 12, 0, 0, tzinfo=timezone.utc))
    celestial = CelestialData(
        time=t0,
        planets=[],
        stars={
            "star_index": np.array([], dtype=np.int32),
            "alt": np.array([], dtype=float),
            "az": np.array([], dtype=float),
            "vmag": np.array([], dtype=float),
            "bv": np.array([], dtype=float),
            "size_factor": np.array([], dtype=float),
            "color_factor_base": np.array([], dtype=float),
        },
        deep_sky_objects={
            "id": np.array([], dtype=object),
            "name": np.array([], dtype=object),
            "type": np.array([], dtype=object),
            "alt": np.array([], dtype=float),
            "az": np.array([], dtype=float),
            "vmag": np.array([], dtype=float),
            "major_arcmin": np.array([], dtype=float),
            "minor_arcmin": np.array([], dtype=float),
            "pa_deg": np.array([], dtype=float),
        },
        celestial_equator_points=[],
        ecliptic_points=[],
        horizon_points=[],
    )
    viewer = ViewerData(
        location=(35.68, 139.76),
        timezone_name="Asia/Tokyo",
        city_name="Tokyo",
        view_center=(5.0, 180.0),
    )
    lines = format_overlay_info_lines(
        celestial, viewer, 6.0, time_suffix="+01h 30m (x500)"
    )
    assert any("+01h 30m (x500)" in line for line in lines)


def test_timelapse_input_f_key_hold_and_ctrl_f_separation() -> None:
    from PySide6.QtCore import QEvent, Qt
    from PySide6.QtGui import QKeyEvent

    from zstarview.gui.window_input import SkyWindowInputMixin

    class DummyBase:
        def keyPressEvent(self, event) -> None:
            pass

    class DummyWindow(SkyWindowInputMixin, DummyBase):
        def __init__(self) -> None:
            self.active = False
            self.started = 0
            self.stopped = 0
            self.rotated = 0

        def _startup_input_blocked(self) -> bool:
            return False

        def _timelapse_preview_active(self) -> bool:
            return self.active

        def _start_timelapse_preview(self) -> None:
            self.active = True
            self.started += 1

        def _stop_timelapse_preview(self) -> None:
            self.active = False
            self.stopped += 1

        def _rotate_view(self, *args, **kwargs) -> None:
            self.rotated += 1

    win = DummyWindow()

    ctrl_f = QKeyEvent(
        QEvent.Type.KeyPress,
        Qt.Key.Key_F,
        Qt.KeyboardModifier.ControlModifier,
    )
    win._handle_client_key_press(ctrl_f)
    assert win.started == 0
    assert win.active is False

    plain_f = QKeyEvent(
        QEvent.Type.KeyPress,
        Qt.Key.Key_F,
        Qt.KeyboardModifier.NoModifier,
    )
    win._handle_client_key_press(plain_f)
    assert win.started == 1
    assert win.active is True

    repeat_f = QKeyEvent(
        QEvent.Type.KeyPress,
        Qt.Key.Key_F,
        Qt.KeyboardModifier.NoModifier,
        "",
        True,
    )
    win._handle_client_key_press(repeat_f)
    assert win.started == 1

    left_key = QKeyEvent(
        QEvent.Type.KeyPress,
        Qt.Key.Key_Left,
        Qt.KeyboardModifier.NoModifier,
    )
    win._handle_client_key_press(left_key)
    assert win.rotated == 0

    repeat_rel = QKeyEvent(
        QEvent.Type.KeyRelease,
        Qt.Key.Key_F,
        Qt.KeyboardModifier.NoModifier,
        "",
        True,
    )
    win._handle_client_key_release(repeat_rel)
    assert win.stopped == 0
    assert win.active is True

    rel_with_shift = QKeyEvent(
        QEvent.Type.KeyRelease,
        Qt.Key.Key_F,
        Qt.KeyboardModifier.ShiftModifier,
    )
    win._handle_client_key_release(rel_with_shift)
    assert win.stopped == 1
    assert win.active is False


def test_timelapse_event_filter_handles_f_key_and_active_window() -> None:
    from PySide6.QtCore import QEvent, Qt
    from PySide6.QtGui import QKeyEvent
    from PySide6.QtWidgets import QApplication

    from zstarview.gui.window_input import SkyWindowInputMixin

    app = QApplication.instance() or QApplication([])

    class DummyBase:
        def eventFilter(self, watched, event) -> bool:
            return False

    class DummyWindow(SkyWindowInputMixin, DummyBase):
        def __init__(self) -> None:
            self.active = False
            self.window_active = False
            self.started = 0
            self.stopped = 0

        def _startup_input_blocked(self) -> bool:
            return False

        def isActiveWindow(self) -> bool:
            return self.window_active

        def _timelapse_preview_active(self) -> bool:
            return self.active

        def _start_timelapse_preview(self) -> None:
            self.active = True
            self.started += 1

        def _stop_timelapse_preview(self) -> None:
            self.active = False
            self.stopped += 1

    win = DummyWindow()

    plain_f_press = QKeyEvent(
        QEvent.Type.KeyPress,
        Qt.Key.Key_F,
        Qt.KeyboardModifier.NoModifier,
    )
    # Window inactive: plain F must not start timelapse.
    assert win.eventFilter(app, plain_f_press) is False
    assert win.started == 0

    win.window_active = True
    # Ctrl+F must pass through when inactive.
    ctrl_f_press = QKeyEvent(
        QEvent.Type.KeyPress,
        Qt.Key.Key_F,
        Qt.KeyboardModifier.ControlModifier,
    )
    assert win.eventFilter(app, ctrl_f_press) is False
    assert win.started == 0

    # Plain F starts timelapse when window is active.
    assert win.eventFilter(app, plain_f_press) is True
    assert win.started == 1
    assert win.active is True

    # Other key presses are consumed while timelapse is active.
    left_press = QKeyEvent(
        QEvent.Type.KeyPress,
        Qt.Key.Key_Left,
        Qt.KeyboardModifier.NoModifier,
    )
    assert win.eventFilter(app, left_press) is True

    # Key_F release stops timelapse even if window became inactive or Shift is held.
    win.window_active = False
    rel_f = QKeyEvent(
        QEvent.Type.KeyRelease,
        Qt.Key.Key_F,
        Qt.KeyboardModifier.ShiftModifier,
    )
    assert win.eventFilter(app, rel_f) is True
    assert win.stopped == 1
    assert win.active is False


def test_timelapse_build_inputs_and_offscreen_render_smoke() -> None:
    from PySide6.QtCore import QRect
    from PySide6.QtGui import QFont, QPainter
    from PySide6.QtWidgets import QApplication

    from zstarview.render.render_types import (
        FrameContext,
        RenderHudState,
        RenderSceneData,
        RenderStyle,
    )
    from zstarview.render.timelapse_preview import (
        TimelapseRenderState,
        build_timelapse_render_inputs,
        render_timelapse_scene_into_painter,
    )
    from zstarview.types import CelestialData, ScreenGeometry, ViewerData

    _app = QApplication.instance() or QApplication([])
    t0 = astropy.time.Time(datetime(2026, 12, 15, 12, 0, 0, tzinfo=timezone.utc))
    catalog = _sample_star_catalog()
    planets = [
        PlanetBody(name="sun", alt=-20.0, az=180.0, symbol="S", is_visible=False),
        PlanetBody(
            name="moon",
            alt=35.0,
            az=170.0,
            symbol="M",
            is_visible=True,
            phase_angle=90.0,
        ),
    ]
    session = TimelapsePreviewSession.start(
        start_time=t0,
        start_monotonic_s=0.0,
        lat_deg=35.68,
        lon_deg=139.76,
        observer_height_m=10.0,
        star_catalog_np=catalog,
        initial_planets=planets,
    )
    session.advance_to_elapsed(5400.0)
    viewer = ViewerData(
        location=(35.68, 139.76),
        timezone_name="Asia/Tokyo",
        city_name="Tokyo",
        view_center=(5.0, 180.0),
    )
    frame = FrameContext(
        viewer=viewer,
        time_obj=t0,
        geometry=ScreenGeometry(center=(200, 200), radius=180),
        viewport_rect=QRect(0, 0, 400, 400),
    )
    base_scene = RenderSceneData(
        celestial_data=CelestialData(
            time=t0,
            planets=planets,
            stars=session.current_stars,
            deep_sky_objects={
                "id": np.array([], dtype=object),
                "name": np.array([], dtype=object),
                "type": np.array([], dtype=object),
                "alt": np.array([], dtype=float),
                "az": np.array([], dtype=float),
                "vmag": np.array([], dtype=float),
                "major_arcmin": np.array([], dtype=float),
                "minor_arcmin": np.array([], dtype=float),
                "pa_deg": np.array([], dtype=float),
            },
            celestial_equator_points=[],
            ecliptic_points=[],
            horizon_points=[],
        ),
        sky_disc_image=None,
        terrain_horizon_profile=None,
        terrain_horizon_profile_distances_m=None,
        terrain_secondary_ridges_altaz_layers=None,
        terrain_secondary_ridges_distances_m_layers=None,
        urban_outlines=None,
    )
    base_style = RenderStyle(
        visual_preset="night",
        text_font=QFont(),
        status_line_font=QFont(),
        show_background_gradient=True,
        show_custom_window_frame=False,
        show_observation_info=True,
        show_dso=True,
        show_asterisms=True,
        show_guidelines=True,
        moon_style="image",
        moon_scale=2,
        bright_bodies_mode="outline",
        star_base_radius=3.0,
        star_visibility_boost=1.0,
        asterism_visibility_boost=1.0,
        earth_guide_visibility_boost=1.0,
        vmag_limit=6.0,
        sky_disc_altaz_rings="dimalt",
        sky_disc_altaz_rings_hover="dimalt",
        cloud_disc_alpha=0.5,
        satellite_opacity=0.8,
        terrain_horizon_opacity=0.1,
        earth_guide_opacity=0.25,
        precipitation_opacity=0.5,
        aircraft_opacity=0.6,
        meteor_opacity=0.5,
        tropical_cyclone_opacity=0.4,
        sky_disc_alpha=0.27,
    )
    base_hud = RenderHudState(
        mouse_pos=None,
        overlay_info_bottom_left=False,
        viewport_interaction_mode=False,
        viewport_interaction_stars=None,
        status_message=None,
        landscape_mode=True,
        landscape_annotation_opacity=0.0,
    )
    render_state = TimelapseRenderState(config=session.config)
    _tl_frame, tl_scene, tl_style, tl_hud, _tl_planets = build_timelapse_render_inputs(
        session=session,
        base_frame=frame,
        base_scene=base_scene,
        base_style=base_style,
        base_hud=base_hud,
        render_state=render_state,
    )

    assert tl_style.cloud_disc_alpha == 0.0
    assert tl_style.satellite_opacity == 0.0
    assert tl_style.aircraft_opacity == 0.0
    assert tl_style.meteor_opacity == 0.0
    assert tl_style.precipitation_opacity == 0.0
    assert tl_style.tropical_cyclone_opacity == 0.0
    assert tl_style.show_dso is False
    assert tl_style.show_asterisms is False
    assert tl_style.moon_style == "sphere"
    assert tl_scene.cloud_voxel_image is None
    assert tl_hud.time_suffix == "+01h 30m (x500)"
    assert tl_hud.landscape_annotation_opacity == 1.0

    image = render_state.ensure_frame_image(400, 400)
    labels: list[dict[str, object]] = []
    painter = QPainter(image)
    try:
        render_timelapse_scene_into_painter(
            painter,
            session=session,
            frame=_tl_frame,
            scene=tl_scene,
            style=tl_style,
            hud=tl_hud,
            render_state=render_state,
            label_candidates=labels,
        )
    finally:
        painter.end()

    assert image.width() == 400 and image.height() == 400
    assert any(label.get("text") == "Moon" for label in labels)


def test_ground_foreground_cache_locks_fixed_when_over_budget(monkeypatch) -> None:
    from PySide6.QtCore import QRect
    from PySide6.QtGui import QFont
    from PySide6.QtWidgets import QApplication

    from zstarview.render import timelapse_preview as render_tl
    from zstarview.render.render_types import (
        FrameContext,
        RenderHudState,
        RenderSceneData,
        RenderStyle,
    )
    from zstarview.types import CelestialData, ScreenGeometry, ViewerData

    _app = QApplication.instance() or QApplication([])
    cfg = TimelapsePreviewConfig(
        ground_sun_alt_step_deg=1.0,
        ground_budget_ms=5.0,
        ground_slow_strikes_limit=2,
    )
    cache = render_tl.TimelapseGroundForegroundCache(config=cfg)
    t0 = astropy.time.Time(datetime(2026, 12, 15, 12, 0, 0, tzinfo=timezone.utc))
    viewer = ViewerData(
        location=(35.68, 139.76),
        timezone_name="Asia/Tokyo",
        city_name="Tokyo",
        view_center=(5.0, 180.0),
    )
    frame = FrameContext(
        viewer=viewer,
        time_obj=t0,
        geometry=ScreenGeometry(center=(100, 100), radius=90),
        viewport_rect=QRect(0, 0, 200, 200),
    )

    def _scene_for_sun(sun_alt: float) -> RenderSceneData:
        return RenderSceneData(
            celestial_data=CelestialData(
                time=t0,
                planets=[
                    PlanetBody(
                        name="sun",
                        alt=sun_alt,
                        az=180.0,
                        symbol="S",
                        is_visible=True,
                    )
                ],
                stars={
                    "star_index": np.array([], dtype=np.int32),
                    "alt": np.array([], dtype=float),
                    "az": np.array([], dtype=float),
                    "vmag": np.array([], dtype=float),
                    "bv": np.array([], dtype=float),
                    "size_factor": np.array([], dtype=float),
                    "color_factor_base": np.array([], dtype=float),
                },
                deep_sky_objects={
                    "id": np.array([], dtype=object),
                    "name": np.array([], dtype=object),
                    "type": np.array([], dtype=object),
                    "alt": np.array([], dtype=float),
                    "az": np.array([], dtype=float),
                    "vmag": np.array([], dtype=float),
                    "major_arcmin": np.array([], dtype=float),
                    "minor_arcmin": np.array([], dtype=float),
                    "pa_deg": np.array([], dtype=float),
                },
                celestial_equator_points=[],
                ecliptic_points=[],
                horizon_points=[],
            ),
            sky_disc_image=None,
            terrain_horizon_profile=None,
            terrain_horizon_profile_distances_m=None,
            terrain_secondary_ridges_altaz_layers=None,
            terrain_secondary_ridges_distances_m_layers=None,
            urban_outlines=None,
        )

    style = RenderStyle(
        visual_preset="night",
        text_font=QFont(),
        status_line_font=QFont(),
        show_background_gradient=False,
        show_custom_window_frame=False,
        show_observation_info=False,
        show_dso=False,
        show_asterisms=False,
        show_guidelines=False,
        moon_style="marker",
        moon_scale=1,
        bright_bodies_mode="outline",
        star_base_radius=3.0,
        star_visibility_boost=1.0,
        asterism_visibility_boost=1.0,
        earth_guide_visibility_boost=1.0,
        vmag_limit=4.0,
        sky_disc_altaz_rings="off",
        sky_disc_altaz_rings_hover="off",
        cloud_disc_alpha=0.0,
        satellite_opacity=0.0,
        terrain_horizon_opacity=0.0,
        earth_guide_opacity=0.0,
    )
    hud = RenderHudState(
        mouse_pos=None,
        overlay_info_bottom_left=False,
        viewport_interaction_mode=False,
        viewport_interaction_stars=None,
        status_message=None,
    )

    clock = iter([1.000, 1.010, 2.000, 2.010])
    monkeypatch.setattr(render_tl.time, "perf_counter", lambda: next(clock))

    img1 = cache.render(frame=frame, scene=_scene_for_sun(-2.0), style=style, hud=hud)
    assert cache.locked_fixed is False
    img2 = cache.render(frame=frame, scene=_scene_for_sun(-5.0), style=style, hud=hud)
    assert cache.locked_fixed is True
    assert img2 is not img1
    img3 = cache.render(frame=frame, scene=_scene_for_sun(-9.0), style=style, hud=hud)
    assert img3 is img2


def test_timelapse_star_style_cache_reuses_plan_across_frames() -> None:
    from dataclasses import replace

    from PySide6.QtGui import QFont
    from PySide6.QtWidgets import QApplication

    from zstarview.render.render_types import RenderStyle
    from zstarview.render.timelapse_preview import TimelapseStarStyleCache
    from zstarview.types import CelestialData

    _app = QApplication.instance() or QApplication([])

    catalog = _sample_star_catalog()
    t0 = astropy.time.Time("2026-06-01T12:00:00", scale="utc")
    cfg = TimelapsePreviewConfig(
        star_body_vmag_limit=6.0,
        star_trail_vmag_limit=6.0,
    )
    session = TimelapsePreviewSession.start(
        start_time=t0,
        start_monotonic_s=0.0,
        lat_deg=35.0,
        lon_deg=139.0,
        observer_height_m=0.0,
        star_catalog_np=catalog,
        initial_planets=[
            PlanetBody(
                name="sun",
                alt=-15.0,
                az=210.0,
                symbol="S",
                is_visible=False,
            )
        ],
        base_icrs_to_altaz=np.eye(3, dtype=np.float64),
        config=cfg,
    )

    def _celestial() -> CelestialData:
        return CelestialData(
            time=session.current_time,
            planets=[],
            stars=session.current_stars,
            deep_sky_objects={
                "id": np.array([], dtype=object),
                "name": np.array([], dtype=object),
                "type": np.array([], dtype=object),
                "alt": np.array([], dtype=float),
                "az": np.array([], dtype=float),
                "vmag": np.array([], dtype=float),
                "major_arcmin": np.array([], dtype=float),
                "minor_arcmin": np.array([], dtype=float),
                "pa_deg": np.array([], dtype=float),
            },
            celestial_equator_points=[],
            ecliptic_points=[],
            horizon_points=[],
        )

    style = RenderStyle(
        visual_preset="night",
        text_font=QFont(),
        status_line_font=QFont(),
        show_background_gradient=False,
        show_custom_window_frame=False,
        show_observation_info=False,
        show_dso=False,
        show_asterisms=False,
        show_guidelines=False,
        moon_style="sphere",
        moon_scale=1,
        bright_bodies_mode="bright",
        star_base_radius=3.5,
        star_visibility_boost=1.0,
        asterism_visibility_boost=1.0,
        earth_guide_visibility_boost=1.0,
        vmag_limit=6.0,
        sky_disc_altaz_rings="off",
        sky_disc_altaz_rings_hover="off",
        cloud_disc_alpha=0.0,
        satellite_opacity=0.0,
        terrain_horizon_opacity=0.0,
        earth_guide_opacity=0.0,
    )

    cache = TimelapseStarStyleCache()
    plan1 = cache.get_or_build(
        session=session,
        celestial_data=_celestial(),
        style=style,
        line_width_scale=1.0,
        opacity_scale=1.0,
    )
    assert cache.build_count == 1
    assert plan1.body_star_count == 6
    assert len(plan1.body_diamond_specs) == 2
    assert sum(1 for k in plan1.trail_batch_keys if k is not None) == 6

    # Advancing time updates alt/az but keeps catalog columns identical -> cache hit
    session.advance_to_elapsed(600.0)
    plan2 = cache.get_or_build(
        session=session,
        celestial_data=_celestial(),
        style=style,
        line_width_scale=1.0,
        opacity_scale=1.0,
    )
    assert plan2 is plan1
    assert cache.build_count == 1

    # Lowering vmag_limit invalidates and filters both body and trail styles
    plan3 = cache.get_or_build(
        session=session,
        celestial_data=_celestial(),
        style=replace(style, vmag_limit=3.0),
        line_width_scale=1.0,
        opacity_scale=1.0,
    )
    assert plan3 is not plan1
    assert cache.build_count == 2
    assert plan3.body_star_count == 2
    assert sum(1 for k in plan3.trail_batch_keys if k is not None) == 2

    # Changing opacity_scale invalidates
    plan4 = cache.get_or_build(
        session=session,
        celestial_data=_celestial(),
        style=replace(style, vmag_limit=3.0),
        line_width_scale=1.0,
        opacity_scale=0.5,
    )
    assert plan4 is not plan3
    assert cache.build_count == 3
