from __future__ import annotations

from datetime import datetime, timedelta, timezone
from types import SimpleNamespace
from typing import Any

import numpy as np
import pytest

from zstarview.cloud_refresh import CloudRefreshSchedule
from zstarview.gui.cloud_state import CloudImageState
from zstarview.gui.geosatellite_state import GeoSatelliteState
from zstarview.gui.overlay_source import OverlaySource
from zstarview.gui.window_state import SkyWindowState
from zstarview.gui.window_update_cloud import SkyWindowCloudUpdatesMixin

T = datetime(2026, 10, 16, 0, 30, tzinfo=timezone.utc)


@pytest.mark.parametrize(
    "age,expected", [(0, 600), (1799, 600), (1800, 300), (3600, 300)]
)
def test_refresh_age_threshold(age: int, expected: int) -> None:
    assert (
        CloudRefreshSchedule().next_delay_seconds(
            observed_at=T - timedelta(seconds=age), completed_at=T, source="HIMAWARI"
        )
        == expected
    )


def test_repeated_old_observation_does_not_keep_accelerating() -> None:
    policy = CloudRefreshSchedule()
    for minute, expected in ((0, 300), (5, 600), (15, 600)):
        assert (
            policy.next_delay_seconds(
                observed_at=T - timedelta(minutes=40),
                completed_at=T + timedelta(minutes=minute),
                source="HIMAWARI",
            )
            == expected
        )
    assert (
        policy.next_delay_seconds(
            observed_at=T - timedelta(minutes=30),
            completed_at=T + timedelta(minutes=25),
            source="HIMAWARI",
        )
        == 300
    )
    assert (
        policy.next_delay_seconds(
            observed_at=T - timedelta(minutes=30),
            completed_at=T + timedelta(minutes=25),
            source="G19",
        )
        == 300
    )


def test_missing_future_and_timezone_timestamps() -> None:
    policy = CloudRefreshSchedule()
    assert (
        policy.next_delay_seconds(observed_at=None, completed_at=T, source="x") == 600
    )
    assert (
        policy.next_delay_seconds(
            observed_at=T + timedelta(seconds=1), completed_at=T, source="x"
        )
        == 600
    )
    observed = (T - timedelta(minutes=30)).astimezone(timezone(timedelta(hours=9)))
    assert (
        policy.next_delay_seconds(observed_at=observed, completed_at=T, source="x")
        == 300
    )
    assert (
        policy.next_delay_seconds(
            observed_at=observed.astimezone(timezone.utc).replace(tzinfo=None),
            completed_at=T.replace(tzinfo=None),
            source="x",
        )
        == 600
    )


def test_native_source_success_advances_then_restores_refresh() -> None:
    owner: Any = SimpleNamespace(
        cloud_state=CloudImageState(),
        state=SkyWindowState(render_view_center=(45, 180)),
        reproject_cloud_overlay=lambda **_: None,
        _geo_satellite_mode_active=lambda: False,
    )
    observed = T - timedelta(minutes=40)
    cloud_source = SimpleNamespace(satellite="HIMAWARI", time_utc=observed)

    def payload(refreshed_at: datetime) -> dict[str, object]:
        return {"source_snapshot": OverlaySource(cloud_source, observed, refreshed_at)}

    SkyWindowCloudUpdatesMixin._on_cloud_source_ready(owner, payload(T))
    assert owner.state.cloud_next_refresh_utc == T + timedelta(minutes=5)
    SkyWindowCloudUpdatesMixin._on_cloud_source_ready(
        owner, payload(T + timedelta(minutes=5))
    )
    assert owner.state.cloud_next_refresh_utc == T + timedelta(minutes=15)


def test_geo_source_success_advances_then_restores_refresh() -> None:
    owner: Any = SimpleNamespace(
        geosatellite_state=GeoSatelliteState(),
        state=SkyWindowState(render_view_center=(45, 180)),
        _disc_generation=0,
        _is_shutting_down=False,
        _compositor=SimpleNamespace(invalidate=lambda: None),
        _safe_request_cloud_repaint=lambda: None,
    )
    download = SimpleNamespace(kind="infrared")
    observed = T - timedelta(minutes=40)

    def payload(refreshed_at: datetime) -> dict[str, object]:
        return {"source_snapshot": OverlaySource(download, observed, refreshed_at)}

    SkyWindowCloudUpdatesMixin._on_geosatellite_source_ready(owner, payload(T))
    assert owner.state.cloud_next_refresh_utc == T + timedelta(minutes=5)
    SkyWindowCloudUpdatesMixin._on_geosatellite_source_ready(
        owner, payload(T + timedelta(minutes=5))
    )
    assert owner.state.cloud_next_refresh_utc == T + timedelta(minutes=15)


def test_failure_keeps_last_frame_and_normal_retry(monkeypatch) -> None:
    import zstarview.gui.window_update_cloud as module

    class Clock(datetime):
        @classmethod
        def now(cls, tz=None):
            return T

    monkeypatch.setattr(module, "datetime", Clock)
    image = np.zeros((1, 1, 4))
    owner: Any = SimpleNamespace(
        cloud_state=CloudImageState(image=image),
        geosatellite_state=GeoSatelliteState(image=image),
        state=SkyWindowState(render_view_center=(45, 180)),
        _safe_request_cloud_repaint=lambda: None,
    )
    SkyWindowCloudUpdatesMixin._on_cloud_failed(owner, {})
    assert owner.state.cloud_next_refresh_utc == T + timedelta(minutes=10)
    assert owner.cloud_state.image is image
    SkyWindowCloudUpdatesMixin._on_geosatellite_failed(owner, {})
    assert owner.state.cloud_next_refresh_utc == T + timedelta(minutes=10)
    assert owner.geosatellite_state.image is image


def test_clearing_cloud_data_resets_refresh_history() -> None:
    for state in (CloudImageState(), GeoSatelliteState()):
        assert (
            state.refresh_schedule.next_delay_seconds(
                observed_at=T - timedelta(minutes=40), completed_at=T, source="x"
            )
            == 300
        )
        state.clear_data()
        assert (
            state.refresh_schedule.next_delay_seconds(
                observed_at=T - timedelta(minutes=40), completed_at=T, source="x"
            )
            == 300
        )


def _native_reprojection_owner(due: datetime | None) -> tuple[Any, list[str]]:
    calls: list[str] = []
    owner: Any = SimpleNamespace(
        cloud_state=CloudImageState(source_refresh_due_utc=due),
        state=SkyWindowState(render_view_center=(45, 180)),
        _is_shutting_down=False,
        _viewport_interaction_active=lambda: False,
        _geo_satellite_mode_active=lambda: False,
        _cloud_layer_enabled=lambda: True,
        _cloud_controller=SimpleNamespace(has_source_data=lambda: True),
        start_background_cloud_update=lambda reason: calls.append("fetch:" + reason),
        _on_scheduler_tick=lambda: calls.append("project"),
    )
    owner._cloud_source_reusable = lambda: (
        SkyWindowCloudUpdatesMixin._cloud_source_reusable(owner)
    )
    return owner, calls


def test_native_reprojection_reuses_source_until_refresh_due() -> None:
    now = datetime.now(timezone.utc)
    owner, calls = _native_reprojection_owner(now + timedelta(minutes=5))

    SkyWindowCloudUpdatesMixin.reproject_cloud_overlay(owner, reason="toggle-on")

    assert calls == ["project"]
    assert owner.state.cloud_projection_next_refresh_utc is not None


def test_native_reprojection_fetches_after_refresh_due() -> None:
    now = datetime.now(timezone.utc)
    owner, calls = _native_reprojection_owner(now - timedelta(seconds=1))

    SkyWindowCloudUpdatesMixin.reproject_cloud_overlay(owner, reason="toggle-on")

    assert calls == ["fetch:toggle-on"]
    assert owner.state.cloud_projection_next_refresh_utc is None


def test_native_source_ready_records_refresh_due() -> None:
    owner: Any = SimpleNamespace(
        cloud_state=CloudImageState(),
        state=SkyWindowState(render_view_center=(45, 180)),
        reproject_cloud_overlay=lambda **_: None,
        _geo_satellite_mode_active=lambda: False,
    )
    source = SimpleNamespace(satellite="HIMAWARI")
    SkyWindowCloudUpdatesMixin._on_cloud_source_ready(
        owner, {"source_snapshot": OverlaySource(source, T, T)}
    )

    assert owner.cloud_state.source_refresh_due_utc == T + timedelta(minutes=10)
    assert owner.state.cloud_next_refresh_utc == T + timedelta(minutes=10)


def test_native_fetch_failure_extends_source_reuse_until_retry() -> None:
    owner: Any = SimpleNamespace(
        cloud_state=CloudImageState(source_refresh_due_utc=T),
        state=SkyWindowState(render_view_center=(45, 180)),
        _compositor=SimpleNamespace(invalidate=lambda: None),
        _safe_request_cloud_repaint=lambda: None,
    )

    SkyWindowCloudUpdatesMixin._on_cloud_failed(owner, {"banner": "x"})

    assert owner.cloud_state.source_refresh_due_utc == owner.state.cloud_next_refresh_utc


@pytest.mark.parametrize("due_offset_s, expected", [(300, "render"), (-1, "fetch:scheduler")])
def test_native_scheduled_projection_respects_refresh_due(
    due_offset_s: int, expected: str
) -> None:
    owner, calls = _native_reprojection_owner(
        datetime.now(timezone.utc) + timedelta(seconds=due_offset_s)
    )
    owner._cloud_controller.update_render = lambda **_: calls.append("render") or True
    owner.viewer_data = SimpleNamespace(view_center=(45.0, 180.0), edge_fov_deg=90.0)
    owner.content_fov_deg = 115.0
    owner._disc_generation = 0

    SkyWindowCloudUpdatesMixin._start_cloud_projection_update(owner, reason="scheduler")

    assert calls == [expected]
