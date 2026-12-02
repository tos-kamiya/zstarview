from __future__ import annotations

from datetime import datetime, timedelta, timezone
from types import SimpleNamespace
from typing import Any

from astropy.time import Time

from zstarview.gui.window import _calendar_second_delay_ms
from zstarview.gui.window_update_sky import SkyWindowSkyUpdatesMixin
from zstarview.gui.window_updates import SkyWindowUpdatesMixin


class _FakeBusyController:
    def __init__(self, busy: bool = False) -> None:
        self._busy = busy

    def has_in_flight_update(self) -> bool:
        return self._busy


class _SchedulerProbe(SkyWindowUpdatesMixin):
    # Fake controllers stand in for the real worker and controller types.
    _sky_worker: Any
    _cloud_controller: Any
    _satellite_controller: Any
    _aircraft_controller: Any
    _tropical_cyclone_controller: Any
    _jpl_small_body_controller: Any
    _terrain_horizon_controller: Any
    _water_overlay_controller: Any
    _urban_outline_controller: Any
    tropical_cyclone_state: Any
    _clouddisc: Any
    _meteor_controller: Any

    def __init__(self) -> None:
        self.state: Any = SimpleNamespace(
            jump_highlight_name=None,
            jump_highlight_altaz=None,
            jump_highlight_until_ms=0.0,
            sky_update_pending=False,
            pending_star_vmag_limit=None,
            viewport_interaction_mode=False,
            display_updates_paused=False,
            precipitation_projection_pending=False,
            celestial_data=None,
            sky_next_refresh_utc=None,
            sky_disc_next_refresh_utc=None,
            star_next_refresh_utc=None,
            cloud_next_refresh_utc=None,
            cloud_projection_next_refresh_utc=None,
            meteor_next_refresh_utc=None,
            persistent_search_next_refresh_utc=None,
            persistent_search_until_ms=0.0,
            satellite_next_refresh_utc=None,
            satellite_projection_next_refresh_utc=None,
            aircraft_next_refresh_utc=None,
            aircraft_projection_next_refresh_utc=None,
            tropical_cyclone_projection_next_refresh_utc=None,
            dynamic_display_second=None,
            dynamic_display_time=None,
            dynamic_planets=None,
            dynamic_planet_bucket=None,
            prepared_dynamic_planets=None,
            prepared_dynamic_planet_bucket=None,
            twinkle_bucket=None,
            twinkle_targets=(),
            simplified_view_enabled=False,
            simplified_view_labels_enabled=True,
        )
        self._is_shutting_down = False
        self.sky_update_interval = 600
        self._sky_worker = _FakeBusyController(False)
        self._geo_satellite_enabled = False
        self._clouddisc = object()
        self.cloud_disc_alpha = 1.0
        self._cloud_controller = _FakeBusyController(False)
        self._geosatellite_controller = None
        self._satellite_controller = _FakeBusyController(False)
        self._aircraft_controller = _FakeBusyController(False)
        self._meteor_controller = _FakeBusyController(False)
        self._precipitation_controller = None
        self._road_night_lights_controller = None
        self._tropical_cyclone_controller = _FakeBusyController(False)
        self._jpl_small_body_controller = _FakeBusyController(False)
        self._terrain_horizon_controller = _FakeBusyController(False)
        self._water_overlay_controller = _FakeBusyController(False)
        self._urban_outline_controller = _FakeBusyController(False)
        self.twinkle_enabled = True
        self.twinkle_count = 30
        self.meteor_opacity = 0.0
        self.tropical_cyclone_state = SimpleNamespace(
            projection_next_refresh_utc=None,
            next_check_utc=None,
            next_refresh_utc=None,
        )
        self.start_calls: list[tuple[str, dict[str, object]]] = []
        self.client_updates = 0
        self.current_time = Time(101.2, format="unix")

    def _current_time_obj(self) -> Time:
        return self.current_time

    def _request_dynamic_planet_update(self, target_time: Time | None = None) -> None:
        self.requested_planet_time = target_time

    def request_client_update(self) -> None:
        self.client_updates += 1

    def start_background_sky_data_update(self, *args: Any, **kwargs: Any) -> bool:
        self.start_calls.append(("sky", dict(kwargs)))
        return True

    def start_background_sky_disc_update(self, *args: Any, **kwargs: Any) -> bool:
        self.start_calls.append(("sky_disc", dict(kwargs)))
        return True

    def start_background_cloud_update(self, *args: Any, **kwargs: Any) -> None:
        self.start_calls.append(("cloud", dict(kwargs)))
        self._cloud_controller._busy = True

    def start_background_satellite_update(self, *args: Any, **kwargs: Any) -> bool:
        self.start_calls.append(("satellite", dict(kwargs)))
        return True

    def start_background_aircraft_update(self, *args: Any, **kwargs: Any) -> bool:
        self.start_calls.append(("aircraft", dict(kwargs)))
        return True

    def _satellite_layer_enabled(self) -> bool:
        return True

    def _aircraft_layer_enabled(self) -> bool:
        return True

    def reproject_satellite_overlay(self) -> None:
        self.start_calls.append(("satellite_projection", {}))
        self.state.satellite_projection_next_refresh_utc = datetime.now(timezone.utc) + timedelta(
            seconds=2
        )

    def reproject_aircraft_overlay(self) -> None:
        self.start_calls.append(("aircraft_projection", {}))
        self.state.aircraft_projection_next_refresh_utc = datetime.now(timezone.utc) + timedelta(
            seconds=2
        )

    def _tropical_cyclone_layer_enabled(self) -> bool:
        return True

    def reproject_tropical_cyclone_overlay(
        self, *, allow_during_viewport_interaction: bool = False
    ) -> None:
        self.start_calls.append(("tropical_projection", {}))
        next_refresh = datetime.now(timezone.utc) + timedelta(seconds=2)
        self.state.tropical_cyclone_projection_next_refresh_utc = next_refresh
        self.tropical_cyclone_state.projection_next_refresh_utc = next_refresh

    def _start_persistent_search_refresh(self, *, reason: str = "timer") -> bool:
        self.start_calls.append(("jpl", {"reason": reason}))
        return True


def test_calendar_second_delay_tracks_next_boundary() -> None:
    assert _calendar_second_delay_ms(100.0) == 1000
    assert _calendar_second_delay_ms(100.001) == 999
    assert _calendar_second_delay_ms(100.999) == 1


def test_planet_worker_result_is_buffered_without_repaint() -> None:
    probe = SimpleNamespace(
        _is_shutting_down=False,
        _disc_generation=7,
        state=SimpleNamespace(
            prepared_dynamic_planets=None,
            prepared_dynamic_planet_bucket=None,
            dynamic_planet_requested_bucket=51,
        ),
        request_client_update=lambda: (_ for _ in ()).throw(
            AssertionError("worker completion must not repaint")
        ),
    )
    planets = [object()]

    SkyWindowSkyUpdatesMixin._on_planet_data_calculated(
        probe,
        {
            "planets": planets,
            "time_unix": 102.0,
            "render_generation": 7,
        },
    )

    assert probe.state.prepared_dynamic_planets == planets
    assert probe.state.prepared_dynamic_planet_bucket == 51
    assert probe.state.dynamic_planet_requested_bucket is None


def test_scheduler_tick_runs_one_task_per_idle_tick() -> None:
    probe = _SchedulerProbe()
    now = datetime.now(timezone.utc)
    probe.state.sky_next_refresh_utc = now - timedelta(seconds=1)
    probe.state.cloud_next_refresh_utc = now - timedelta(seconds=1)

    probe._on_scheduler_tick()
    assert [name for name, _ in probe.start_calls] == ["sky"]
    assert probe.state.sky_next_refresh_utc is not None
    assert probe.state.cloud_next_refresh_utc is not None

    probe._on_scheduler_tick()
    assert [name for name, _ in probe.start_calls] == ["sky", "cloud"]


def test_scheduler_tick_skips_when_busy() -> None:
    probe = _SchedulerProbe()
    now = datetime.now(timezone.utc)
    probe.state.sky_next_refresh_utc = now - timedelta(seconds=1)
    probe.state.cloud_next_refresh_utc = now - timedelta(seconds=1)
    probe._sky_worker = _FakeBusyController(True)

    probe._on_scheduler_tick()

    assert probe.start_calls == []


def test_scheduler_tick_does_not_repaint_dynamic_layers_on_odd_second() -> None:
    probe = _SchedulerProbe()
    probe._clouddisc = None
    probe._sky_worker = _FakeBusyController(True)
    probe.state.aircraft_projection_next_refresh_utc = datetime.now(timezone.utc) - timedelta(
        seconds=1
    )
    probe.state.satellite_projection_next_refresh_utc = datetime.now(timezone.utc) - timedelta(
        seconds=1
    )

    probe._on_scheduler_tick()

    assert probe.start_calls == []
    assert probe.client_updates == 0


def test_scheduler_tick_publishes_dynamic_layers_once_on_even_second() -> None:
    probe = _SchedulerProbe()
    probe.current_time = Time(102.8, format="unix")
    planets = [object()]
    probe.state.prepared_dynamic_planets = planets
    probe.state.prepared_dynamic_planet_bucket = 51

    probe._on_scheduler_tick()
    assert probe.client_updates == 1
    assert probe.state.dynamic_display_second == 102
    assert abs(float(probe.state.dynamic_display_time.unix) - 102.0) < 1e-9
    assert probe.state.dynamic_planets == planets

    probe._on_scheduler_tick()
    assert probe.client_updates == 1


def test_scheduler_tick_projects_tropical_cyclone_even_when_busy() -> None:
    probe = _SchedulerProbe()
    probe._sky_worker = _FakeBusyController(True)
    probe.state.tropical_cyclone_projection_next_refresh_utc = datetime.now(timezone.utc) - timedelta(
        seconds=1
    )

    probe._on_scheduler_tick()

    assert [name for name, _ in probe.start_calls] == ["tropical_projection"]
    assert probe.state.tropical_cyclone_projection_next_refresh_utc is not None
    assert (
        probe.state.tropical_cyclone_projection_next_refresh_utc
        > datetime.now(timezone.utc)
    )


def test_scheduler_tick_groups_data_refreshes_together() -> None:
    probe = _SchedulerProbe()
    now = datetime.now(timezone.utc)
    probe.state.cloud_next_refresh_utc = now - timedelta(seconds=1)
    probe.state.satellite_next_refresh_utc = now - timedelta(seconds=1)
    probe.state.aircraft_next_refresh_utc = now - timedelta(seconds=1)

    probe._on_scheduler_tick()
    assert [name for name, _ in probe.start_calls] == ["cloud"]

    probe._cloud_controller._busy = False
    probe._on_scheduler_tick()
    assert [name for name, _ in probe.start_calls] == ["cloud", "satellite"]

    probe._on_scheduler_tick()
    assert [name for name, _ in probe.start_calls] == ["cloud", "satellite", "aircraft"]


def test_scheduler_tick_requests_star_only_refresh_between_sky_discs() -> None:
    probe = _SchedulerProbe()
    now = datetime.now(timezone.utc)
    probe.state.star_next_refresh_utc = now - timedelta(seconds=1)
    probe.state.sky_disc_next_refresh_utc = now + timedelta(seconds=40)

    probe._on_scheduler_tick()

    assert probe.start_calls == [
        (
            "sky_disc",
            {"reason": "scheduler", "include_sky_disc": False, "include_stars": True},
        )
    ]
    assert probe.state.star_next_refresh_utc > now + timedelta(seconds=14)
    assert probe.state.sky_disc_next_refresh_utc == now + timedelta(seconds=40)


def test_scheduler_tick_sky_disc_refresh_carries_stars() -> None:
    probe = _SchedulerProbe()
    now = datetime.now(timezone.utc)
    probe.state.sky_disc_next_refresh_utc = now - timedelta(seconds=1)
    probe.state.star_next_refresh_utc = now + timedelta(seconds=10)

    probe._on_scheduler_tick()

    assert probe.start_calls == [
        (
            "sky_disc",
            {"reason": "scheduler", "include_sky_disc": True, "include_stars": True},
        )
    ]
    # Both timers restart together, keeping equal twilight cadences merged.
    star_delay = probe.state.star_next_refresh_utc - now
    assert timedelta(seconds=14) < star_delay <= timedelta(seconds=16)


def test_scheduler_tick_merges_sky_disc_due_within_one_second() -> None:
    probe = _SchedulerProbe()
    now = datetime.now(timezone.utc)
    probe.state.star_next_refresh_utc = now - timedelta(seconds=1)
    probe.state.sky_disc_next_refresh_utc = now + timedelta(milliseconds=500)

    probe._on_scheduler_tick()

    assert [kwargs["include_sky_disc"] for _, kwargs in probe.start_calls] == [True]


def test_scheduler_tick_skips_star_refresh_when_full_updates_are_as_fast() -> None:
    probe = _SchedulerProbe()
    probe.sky_update_interval = 15
    now = datetime.now(timezone.utc)
    probe.state.star_next_refresh_utc = now - timedelta(seconds=1)

    probe._on_scheduler_tick()

    assert probe.start_calls == []

def test_scheduler_pauses_display_but_keeps_due_source_refresh() -> None:
    probe = _SchedulerProbe()
    due = datetime.now(timezone.utc) - timedelta(seconds=1)
    probe.state.display_updates_paused = True
    probe.state.sky_next_refresh_utc = due
    probe.state.cloud_next_refresh_utc = due
    probe.state.precipitation_projection_pending = True

    probe._on_scheduler_tick()

    assert [name for name, _ in probe.start_calls] == ["cloud"]
    assert probe.state.sky_next_refresh_utc == due
    assert probe.state.dynamic_display_second is None
    assert probe.state.precipitation_projection_pending

    probe._cloud_controller._busy = False
    probe.state.display_updates_paused = False
    probe._on_scheduler_tick()

    assert [name for name, _ in probe.start_calls] == ["cloud", "sky"]


def test_search_result_expires_during_viewport_interaction(monkeypatch) -> None:
    probe = _SchedulerProbe()
    probe.state.persistent_search_until_ms = 180000.0
    probe.state.viewport_interaction_mode = True
    cleared = []
    probe._clear_search_results = lambda: cleared.append(True)
    monkeypatch.setattr("zstarview.gui.window_updates.time.monotonic", lambda: 179.0)
    probe._on_scheduler_tick()
    assert not cleared
    monkeypatch.setattr("zstarview.gui.window_updates.time.monotonic", lambda: 180.0)
    probe._on_scheduler_tick()
    assert cleared == [True]
