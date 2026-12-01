from __future__ import annotations

from datetime import datetime, timedelta, timezone
from types import SimpleNamespace
from typing import Any

import numpy as np

from zstarview.gui.geosatellite_state import GeoSatelliteState
from zstarview.gui.overlay_source import OverlaySource
from zstarview.gui.window_render_cache import SkyWindowRenderCacheMixin
from zstarview.gui.window_state import SkyWindowState
from zstarview.gui.window_update_cloud import SkyWindowCloudUpdatesMixin

T = datetime(2026, 11, 21, 0, 0, tzinfo=timezone.utc)


def _owner(view_center: tuple[float, float]) -> Any:
    owner: Any = SimpleNamespace(
        geosatellite_state=GeoSatelliteState(
            image=np.zeros((1, 1, 4)),
            image_hidden_until_reprojected=True,
        ),
        state=SkyWindowState(render_view_center=view_center),
        viewer_data=SimpleNamespace(view_center=view_center),
        _disc_generation=0,
        _is_shutting_down=False,
        _compositor=SimpleNamespace(invalidate=lambda: None),
        _safe_request_cloud_repaint=lambda: None,
    )
    owner._geo_satellite_payload_matches_view = lambda payload: (
        SkyWindowCloudUpdatesMixin._geo_satellite_payload_matches_view(owner, payload)
    )
    return owner


def _payload(alt: float, az: float) -> dict[str, object]:
    return {
        "image": np.ones((1, 1, 4)),
        "alt": alt,
        "az": az,
        "captured_at_utc": T - timedelta(minutes=10),
        "fetched_at_utc": T - timedelta(minutes=9),
    }


def test_geo_result_for_current_view_shows_image() -> None:
    owner = _owner((20.0, 0.0))

    SkyWindowCloudUpdatesMixin._on_geosatellite_ready(owner, _payload(20.0, 360.0))

    assert owner.geosatellite_state.image_hidden_until_reprojected is False


def test_geo_result_for_previous_view_stays_hidden() -> None:
    owner = _owner((20.0, 90.0))

    SkyWindowCloudUpdatesMixin._on_geosatellite_ready(owner, _payload(20.0, 85.0))

    assert owner.geosatellite_state.image_hidden_until_reprojected is True


def test_geo_failure_falls_back_to_previous_image() -> None:
    owner = _owner((20.0, 90.0))
    image = owner.geosatellite_state.image

    SkyWindowCloudUpdatesMixin._on_geosatellite_failed(owner, {"banner": "x"})

    assert owner.geosatellite_state.image_hidden_until_reprojected is False
    assert owner.geosatellite_state.image is image


def test_hidden_geo_image_is_not_rendered() -> None:
    geo_state = GeoSatelliteState(image=np.zeros((1, 1, 4)))
    owner: Any = SimpleNamespace(_render_cloud_state=lambda: geo_state)

    assert SkyWindowRenderCacheMixin._render_cloud_image(owner) is geo_state.image
    geo_state.image_hidden_until_reprojected = True
    assert SkyWindowRenderCacheMixin._render_cloud_image(owner) is None
    geo_state.clear_data()
    assert geo_state.image_hidden_until_reprojected is False


def test_geo_source_reserves_refresh_before_projection() -> None:
    owner = _owner((20.0, 90.0))
    payload = _payload(20.0, 90.0)
    SkyWindowCloudUpdatesMixin._on_geosatellite_source_ready(
        owner,
        {
            "source_snapshot": OverlaySource(
                SimpleNamespace(kind="infrared"), T - timedelta(minutes=10), T
            )
        },
    )
    deadline = owner.state.cloud_next_refresh_utc

    assert deadline is not None
    assert deadline > T

    SkyWindowCloudUpdatesMixin._on_geosatellite_failed(
        owner, {"banner": "projection failed", "source_acquired": True}
    )
    assert owner.state.cloud_next_refresh_utc == deadline

    SkyWindowCloudUpdatesMixin._on_geosatellite_ready(owner, payload)
    assert owner.state.cloud_next_refresh_utc == deadline


def test_geo_reprojection_reuses_source_until_refresh_due() -> None:
    owner = _owner((20.0, 90.0))
    calls: list[tuple[str, bool]] = []
    owner.start_background_geo_satellite_update = (
        lambda reason="manual", *, reuse_source=False: calls.append(
            (reason, reuse_source)
        )
        or True
    )
    owner._geo_satellite_source_reusable = lambda: (
        SkyWindowCloudUpdatesMixin._geo_satellite_source_reusable(owner)
    )
    fetching = [False]
    owner._geosatellite_controller = SimpleNamespace(
        is_fetching_source=lambda: fetching[0]
    )
    now = datetime.now(timezone.utc)

    SkyWindowCloudUpdatesMixin.reproject_geo_satellite_overlay(owner, "view-change")
    SkyWindowCloudUpdatesMixin._on_geosatellite_source_ready(
        owner,
        {
            "source_snapshot": OverlaySource(
                SimpleNamespace(kind="infrared"), now - timedelta(minutes=10), now
            )
        },
    )
    assert owner.geosatellite_state.source_refresh_due_utc == (
        owner.state.cloud_next_refresh_utc
    )
    SkyWindowCloudUpdatesMixin.reproject_geo_satellite_overlay(owner, "view-change")
    owner.geosatellite_state.source_refresh_due_utc = now - timedelta(seconds=1)
    SkyWindowCloudUpdatesMixin.reproject_geo_satellite_overlay(owner, "view-change")
    fetching[0] = True
    SkyWindowCloudUpdatesMixin.reproject_geo_satellite_overlay(owner, "view-change")

    assert calls == [
        ("view-change", False),
        ("view-change", True),
        ("view-change", False),
        # A fetch in progress will publish a source the request can reuse.
        ("view-change", True),
    ]


def test_geo_fetch_failure_extends_source_reuse_until_retry() -> None:
    owner = _owner((20.0, 90.0))
    owner.geosatellite_state.source_refresh_due_utc = T

    SkyWindowCloudUpdatesMixin._on_geosatellite_failed(owner, {"banner": "x"})

    assert owner.geosatellite_state.source_refresh_due_utc == (
        owner.state.cloud_next_refresh_utc
    )


def test_geo_stale_generation_result_requests_reprojection() -> None:
    owner = _owner((20.0, 90.0))
    owner._disc_generation = 1
    owner._geo_satellite_mode_active = lambda: True
    calls: list[str] = []
    owner.reproject_geo_satellite_overlay = lambda reason="manual": calls.append(reason)
    image = owner.geosatellite_state.image

    SkyWindowCloudUpdatesMixin._on_geosatellite_ready(
        owner, {**_payload(20.0, 90.0), "render_generation": 0}
    )

    assert owner.geosatellite_state.image is image
    assert calls == ["stale-render"]


def test_geo_stale_generation_result_is_discarded_during_shutdown() -> None:
    owner = _owner((20.0, 90.0))
    owner._disc_generation = 1
    owner._is_shutting_down = True
    calls: list[str] = []
    owner.reproject_geo_satellite_overlay = lambda reason="manual": calls.append(reason)
    image = owner.geosatellite_state.image

    SkyWindowCloudUpdatesMixin._on_geosatellite_ready(
        owner, {**_payload(20.0, 90.0), "render_generation": 0}
    )

    assert owner.geosatellite_state.image is image
    assert calls == []
