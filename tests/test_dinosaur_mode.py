"""Tests for the wireframe dinosaur Easter egg logic and GUI integration."""

from __future__ import annotations

import math
import random
from types import SimpleNamespace

from PySide6.QtCore import Qt
from PySide6.QtGui import QImage, QKeyEvent, QPainter

from zstarview.gui.dinosaur_mode import (
    DINO_AFTERGLOW_DURATION_S,
    DINO_MIN_SAFE_DISTANCE_M,
    PHASE_AFTERGLOW,
    PHASE_WALKING,
    DinosaurEasterEggSession,
    _segment_min_distance_to_origin,
    build_dinosaur_local_segments,
    build_random_dinosaur_route,
    collapse_duration_seconds,
    group_urban_outlines_for_destruction,
    signed_azimuth_diff_deg,
)
from zstarview.gui.window import SkyWindow
from zstarview.render.dinosaur import (
    draw_collapsing_buildings,
    draw_wireframe_dinosaur,
)
from zstarview.types import ScreenGeometry, UrbanOutlinePolyline, ViewerData


def _sample_building_outlines() -> list[UrbanOutlinePolyline]:
    return [
        # Low building at az=358 deg (near 0/360 seam) with roof + nearby wall
        UrbanOutlinePolyline(
            points=[(3.0, 357.5), (3.0, 358.5), (3.0, 358.5), (3.0, 357.5)],
            height_m=12.0,
            distance_km=0.22,
            source="base",
            building_id="bldg-low",
        ),
        UrbanOutlinePolyline(
            points=[(0.0, 357.5), (0.0, 358.5), (3.0, 358.5), (3.0, 357.5)],
            height_m=12.0,
            distance_km=0.22,
            source="nearby_wall",
            wall_opacity_level=4,
            building_id="bldg-low",
        ),
        # Very tall skyscraper at az=2 deg (much taller than the dinosaur)
        UrbanOutlinePolyline(
            points=[(25.0, 1.0), (25.0, 3.0), (25.0, 3.0), (25.0, 1.0)],
            height_m=300.0,
            distance_km=0.65,
            source="skyscraper",
            building_id="bldg-tall",
        ),
        # Building without an explicit building_id
        UrbanOutlinePolyline(
            points=[(5.0, 8.0), (5.0, 9.0)],
            height_m=45.0,
            distance_km=0.30,
            source="base",
            building_id=None,
        ),
    ]


def test_build_random_dinosaur_route_varies_direction_and_respects_bounds() -> None:
    directions: set[int] = set()
    skews: list[float] = []
    for seed in range(40):
        route = build_random_dinosaur_route(
            view_az_deg=355.0,
            edge_fov_deg=90.0,
            rng=random.Random(seed),
        )
        directions.add(route.direction_sign)
        skews.append(route.heading_skew_deg)
        assert abs(signed_azimuth_diff_deg(route.pass_az_deg, 355.0)) <= 15.0 + 1e-6
        assert 120.0 <= route.closest_dist_m <= 200.0
        assert 16.0 <= route.walk_duration_s <= 22.0
        assert (
            _segment_min_distance_to_origin(route.start_en, route.end_en)
            >= DINO_MIN_SAFE_DISTANCE_M - 1e-3
        )
        assert math.hypot(*route.start_en) <= 400.0
        assert math.hypot(*route.end_en) <= 400.0
        start_diff = abs(
            signed_azimuth_diff_deg(route.azimuth_deg(0.0), route.pass_az_deg)
        )
        end_diff = abs(
            signed_azimuth_diff_deg(route.azimuth_deg(1.0), route.pass_az_deg)
        )
        assert start_diff >= 35.0
        assert end_diff >= 35.0

    assert directions == {-1, 1}
    assert any(s > 5.0 for s in skews)
    assert any(s < -5.0 for s in skews)


def test_dinosaur_local_model_has_constant_height_and_animates() -> None:
    segs_a = build_dinosaur_local_segments(0.0)
    segs_b = build_dinosaur_local_segments(math.pi * 0.5)
    assert len(segs_a) == len(segs_b)
    assert len(segs_a) >= 120

    zs_a = [pt[2] for seg in segs_a for pt in seg]
    assert all(math.isfinite(coord) for seg in segs_a for pt in seg for coord in pt)
    assert min(zs_a) >= -0.5
    assert 58.0 <= max(zs_a) <= 64.0
    assert segs_a != segs_b


def test_collapse_duration_scales_with_height() -> None:
    t_small = collapse_duration_seconds(10.0)
    t_mid = collapse_duration_seconds(40.0)
    t_tall = collapse_duration_seconds(100.0)
    t_super = collapse_duration_seconds(300.0)
    assert 1.5 <= t_small < t_mid < t_tall < t_super <= 6.5
    assert collapse_duration_seconds(0.0) == 1.5
    assert collapse_duration_seconds(1000.0) == 6.5


def test_grouping_merges_roof_and_wall_by_building_id() -> None:
    groups = group_urban_outlines_for_destruction(_sample_building_outlines())
    by_key = {g.key: g for g in groups}
    assert set(by_key.keys()) == {"id:bldg-low", "id:bldg-tall", "poly:3"}
    assert len(by_key["id:bldg-low"].polylines) == 2
    assert by_key["id:bldg-low"].base_alt_deg == 0.0
    assert by_key["id:bldg-tall"].height_m == 300.0


def test_session_sweeps_across_seam_destroys_tall_buildings_and_waits_afterglow() -> None:
    outlines = _sample_building_outlines()
    original_snapshot = list(outlines)
    session = DinosaurEasterEggSession.start(
        view_az_deg=0.0,
        edge_fov_deg=90.0,
        observer_height_m=1.7,
        urban_outlines=outlines,
        rng=random.Random(7),
    )

    # Step through the entire walk in 50 ms increments.
    hit_tall = False
    hit_low = False
    while session.phase == PHASE_WALKING:
        session.advance(0.05)
        collapsing_keys = {c.group.key for c in session.collapsing_buildings}
        if "id:bldg-tall" in collapsing_keys:
            hit_tall = True
        if "id:bldg-low" in collapsing_keys:
            hit_low = True

    assert hit_tall, "Skyscraper taller than the dinosaur must still be destroyed"
    assert hit_low, "Building near 0/360 azimuth seam must be destroyed"
    assert session.phase == PHASE_AFTERGLOW
    assert not session.dinosaur_visible
    assert not session.finished

    # During the 3-second afterglow, the session stays active until the full 3 s elapses.
    assert not session.advance(DINO_AFTERGLOW_DURATION_S - 0.5)
    assert not session.finished
    assert session.advance(0.6)
    assert session.finished
    # Source urban outlines list is untouched.
    assert outlines == original_snapshot


def test_session_runs_cleanly_without_buildings() -> None:
    session = DinosaurEasterEggSession.start(
        view_az_deg=120.0,
        edge_fov_deg=90.0,
        observer_height_m=1.7,
        urban_outlines=None,
        rng=random.Random(3),
    )
    assert session.intact_outlines == []
    total_time = session.route.walk_duration_s + DINO_AFTERGLOW_DURATION_S + 0.5
    steps = int(total_time / 0.1) + 1
    for _ in range(steps):
        if session.advance(0.1):
            break
    assert session.finished


def test_sync_outlines_preserves_existing_destruction_state() -> None:
    outlines = _sample_building_outlines()
    session = DinosaurEasterEggSession.start(
        view_az_deg=0.0,
        edge_fov_deg=90.0,
        observer_height_m=1.7,
        urban_outlines=outlines,
        rng=random.Random(7),
    )
    # Advance until at least one building starts collapsing.
    for _ in range(400):
        session.advance(0.05)
        if session.collapsing_buildings or session.destroyed_count > 0:
            break
    before_collapsing = {c.group.key for c in session.collapsing_buildings}
    before_destroyed = session.destroyed_count
    assert before_collapsing or before_destroyed > 0

    session.sync_outlines(outlines)
    after_collapsing = {c.group.key for c in session.collapsing_buildings}
    assert after_collapsing == before_collapsing
    assert session.destroyed_count == before_destroyed


def test_x_key_starts_and_cancels_without_affecting_other_shortcuts() -> None:
    class _FakeTimer:
        def __init__(self) -> None:
            self.active = False

        def isActive(self) -> bool:
            return self.active

        def start(self) -> None:
            self.active = True

        def stop(self) -> None:
            self.active = False

    updates: list[str] = []
    dso_calls: list[str] = []
    dummy = SimpleNamespace(
        state=SimpleNamespace(
            render_view_center=(10.0, 180.0),
            urban_outlines=_sample_building_outlines(),
            dinosaur_session=None,
            display_updates_paused=False,
            viewport_interaction_mode=False,
        ),
        viewer_data=SimpleNamespace(edge_fov_deg=90.0, observer_height_m=1.7),
        _dinosaur_timer=_FakeTimer(),
        _dinosaur_last_tick_monotonic=None,
        _is_shutting_down=False,
        _startup_input_blocked=lambda: False,
        request_client_update=lambda: updates.append("update"),
        toggle_dso=lambda: dso_calls.append("dso"),
    )
    dummy._stop_dinosaur_easter_egg = lambda: SkyWindow._stop_dinosaur_easter_egg(dummy)
    dummy.toggle_dinosaur_easter_egg = lambda: SkyWindow.toggle_dinosaur_easter_egg(
        dummy
    )

    # Shift+X and auto-repeat X are ignored.
    SkyWindow._handle_client_key_press(
        dummy,
        QKeyEvent(
            QKeyEvent.Type.KeyPress,
            Qt.Key.Key_X,
            Qt.KeyboardModifier.ShiftModifier,
        ),
    )
    assert dummy.state.dinosaur_session is None

    SkyWindow._handle_client_key_press(
        dummy,
        QKeyEvent(
            QKeyEvent.Type.KeyPress,
            Qt.Key.Key_X,
            Qt.KeyboardModifier.NoModifier,
            autorep=True,
        ),
    )
    assert dummy.state.dinosaur_session is None

    # Plain X starts the session and timer.
    SkyWindow._handle_client_key_press(
        dummy,
        QKeyEvent(
            QKeyEvent.Type.KeyPress,
            Qt.Key.Key_X,
            Qt.KeyboardModifier.NoModifier,
        ),
    )
    assert dummy.state.dinosaur_session is not None
    assert dummy._dinosaur_timer.active is True

    # D still triggers DSO toggle.
    SkyWindow._handle_client_key_press(
        dummy,
        QKeyEvent(
            QKeyEvent.Type.KeyPress,
            Qt.Key.Key_D,
            Qt.KeyboardModifier.NoModifier,
        ),
    )
    assert dso_calls == ["dso"]

    # Pressing X again cancels immediately and restores state.
    SkyWindow._handle_client_key_press(
        dummy,
        QKeyEvent(
            QKeyEvent.Type.KeyPress,
            Qt.Key.Key_X,
            Qt.KeyboardModifier.NoModifier,
        ),
    )
    assert dummy.state.dinosaur_session is None
    assert dummy._dinosaur_timer.active is False


def test_dinosaur_timer_pauses_while_hidden_or_interacting() -> None:
    session = DinosaurEasterEggSession.start(
        view_az_deg=180.0,
        edge_fov_deg=90.0,
        observer_height_m=1.7,
        urban_outlines=[],
        rng=random.Random(1),
    )
    updates: list[str] = []
    dummy = SimpleNamespace(
        state=SimpleNamespace(
            dinosaur_session=session,
            display_updates_paused=True,
            viewport_interaction_mode=False,
        ),
        _dinosaur_timer=SimpleNamespace(isActive=lambda: True, stop=lambda: None),
        _dinosaur_last_tick_monotonic=0.0,
        _is_shutting_down=False,
        request_client_update=lambda: updates.append("update"),
    )
    dummy._stop_dinosaur_easter_egg = lambda: SkyWindow._stop_dinosaur_easter_egg(dummy)

    SkyWindow._on_dinosaur_timer_tick(dummy)
    assert session.elapsed_walk_s == 0.0
    assert updates == []

    dummy.state.display_updates_paused = False
    dummy.state.viewport_interaction_mode = True
    SkyWindow._on_dinosaur_timer_tick(dummy)
    assert session.elapsed_walk_s == 0.0
    assert updates == []


def test_render_dinosaur_and_collapsing_buildings_onto_qimage() -> None:
    outlines = _sample_building_outlines()
    session = DinosaurEasterEggSession.start(
        view_az_deg=0.0,
        edge_fov_deg=90.0,
        observer_height_m=1.7,
        urban_outlines=outlines,
        rng=random.Random(7),
    )
    # Advance until at least one building starts collapsing.
    while session.phase == PHASE_WALKING:
        session.advance(0.05)
        if session.collapsing_buildings:
            break
    assert session.collapsing_buildings

    viewer = ViewerData(
        location=(35.68, 139.76),
        timezone_name="Asia/Tokyo",
        city_name="Tokyo",
        view_center=(10.0, 0.0),
        edge_fov_deg=90.0,
        content_fov_deg=115.0,
    )
    geometry = ScreenGeometry(center=(160, 160), radius=140)
    image = QImage(320, 320, QImage.Format.Format_ARGB32_Premultiplied)
    image.fill(Qt.GlobalColor.transparent)
    painter = QPainter(image)
    try:
        draw_collapsing_buildings(
            painter,
            geometry,
            viewer,
            session.collapsing_buildings,
            opacity=0.3,
        )
        draw_wireframe_dinosaur(
            painter,
            geometry,
            viewer,
            session,
            inverted_city=False,
        )
        draw_wireframe_dinosaur(
            painter,
            geometry,
            viewer,
            session,
            inverted_city=True,
        )
    finally:
        painter.end()
