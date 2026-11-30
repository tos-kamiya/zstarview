"""Star-only position refreshes between full sky snapshots."""

from __future__ import annotations

from dataclasses import replace
from datetime import datetime, timedelta, timezone
from types import SimpleNamespace
from typing import Any

import astropy.time
import numpy as np
import polars as pl

from zstarview.astro import calculate_visible_stars, prepare_star_catalog_arrays
from zstarview.gui.sky_worker import StarRefreshRequest, compute_sky_disc_snapshot
from zstarview.gui.window_render_cache import SkyWindowRenderCacheMixin
from zstarview.gui.window_state import SkyWindowState
from zstarview.gui.window_update_sky import SkyWindowSkyUpdatesMixin
from zstarview.paths import THEME_STYLES_BY_PRESET
from zstarview.render import geometry as render_geometry
from zstarview.types import CelestialData, ViewerData

_VIEWER = ViewerData(
    location=(35.47, 133.05),
    timezone_name="Asia/Tokyo",
    city_name="Matsue",
    view_center=(90.0, 180.0),
)


def _star_catalog():
    frame = pl.DataFrame(
        {
            "RAh": [2.53, 6.75, 18.62],
            "Dec": [89.26, -16.72, 38.78],
            "Vmag": [1.98, -1.46, 0.03],
            "B-V": [0.6, 0.0, 0.0],
        }
    )
    return prepare_star_catalog_arrays(frame)


def _celestial_data(catalog, time_obj: astropy.time.Time) -> CelestialData:
    stars, _ = calculate_visible_stars(catalog, 35.47, 133.05, 1.7, time_obj)
    return CelestialData(
        time=time_obj,
        planets=[],
        stars=stars,
        deep_sky_objects={},  # type: ignore[typeddict-item]
        celestial_equator_points=[],
        ecliptic_points=[],
        horizon_points=[],
        star_time=time_obj,
    )


class _Counter:
    def __init__(self) -> None:
        self.count = 0

    def invalidate(self) -> None:
        self.count += 1


class _SkyUpdateProbe(SkyWindowSkyUpdatesMixin):
    def __init__(self, celestial_data: CelestialData) -> None:
        self.state = SkyWindowState(render_view_center=(90.0, 180.0))
        self.state.celestial_data = celestial_data
        self.viewer_data = _VIEWER
        self._disc_generation = 3
        self.sky_update_interval = 60
        self._compositor: Any = _Counter()
        self.client_updates = 0

    def client_width(self) -> int:
        return 640

    def client_height(self) -> int:
        return 480

    def request_client_update(self) -> None:
        self.client_updates += 1

    def geometry(self):
        return render_geometry.get_screen_geometry(
            640,
            480,
            _VIEWER.view_alt_deg,
            edge_fov_deg=_VIEWER.edge_fov_deg,
            content_fov_deg=_VIEWER.content_fov_deg,
        )


def _refreshed_stars(catalog, celestial_data: CelestialData, seconds: float):
    time_obj = celestial_data.time + astropy.time.TimeDelta(seconds, format="sec")
    stars, _ = calculate_visible_stars(
        catalog,
        35.47,
        133.05,
        1.7,
        time_obj,
        subset_indices=celestial_data.stars["star_index"],
    )
    return stars, time_obj


def test_compute_star_only_refresh_keeps_rows_and_skips_sky_disc() -> None:
    catalog = _star_catalog()
    payload = compute_sky_disc_snapshot(
        ephemeris=None,
        viewer_data=_VIEWER,
        geometry=render_geometry.get_screen_geometry(64, 64, 90.0),
        delta_t=timedelta(0),
        sky_disc_alpha=1.0,
        theme=THEME_STYLES_BY_PRESET["night"],
        include_sky_disc=False,
        star_refresh=StarRefreshRequest(
            star_catalog=catalog,
            star_indices=np.array([2, 0], dtype=np.int32),
            refresh_interval_s=15.0,
        ),
    )

    assert payload["sky_disc"] is None
    stars: Any = payload["stars"]
    star_time: Any = payload["star_time"]
    np.testing.assert_array_equal(stars["star_index"], [2, 0])
    # Positions are computed for the middle of the next refresh interval.
    ahead_s = float((star_time - astropy.time.Time.now()).sec)
    assert 5.0 < ahead_s <= 7.5
    expected, _ = calculate_visible_stars(
        catalog, 35.47, 133.05, _VIEWER.observer_height_m, star_time,
        subset_indices=np.array([2, 0]),
    )
    np.testing.assert_allclose(stars["alt"], expected["alt"])
    np.testing.assert_allclose(stars["az"], expected["az"])


def test_star_refresh_payload_replaces_only_star_table() -> None:
    catalog = _star_catalog()
    celestial = _celestial_data(catalog, astropy.time.Time("2026-11-30T12:00:00"))
    probe = _SkyUpdateProbe(celestial)
    probe.state.star_refresh_source = celestial
    stars, star_time = _refreshed_stars(catalog, celestial, 15.0)

    probe._on_sky_disc_calculated(
        {
            "sky_disc": None,
            "geometry": probe.geometry(),
            "view_center": _VIEWER.view_center,
            "render_generation": 3,
            "stars": stars,
            "star_time": star_time,
        }
    )

    updated = probe.state.celestial_data
    assert updated is not None
    assert updated is not celestial
    assert updated.stars is stars
    assert updated.star_time is star_time
    assert updated.planets is celestial.planets
    assert updated.time is celestial.time
    assert probe.state.star_refresh_source is None
    assert probe._compositor.count == 0
    assert probe.client_updates == 1


def test_star_refresh_payload_is_dropped_after_newer_snapshot() -> None:
    catalog = _star_catalog()
    old = _celestial_data(catalog, astropy.time.Time("2026-11-30T12:00:00"))
    newer = _celestial_data(catalog, astropy.time.Time("2026-11-30T12:01:00"))
    probe = _SkyUpdateProbe(newer)
    probe.state.star_refresh_source = old
    stars, star_time = _refreshed_stars(catalog, old, 15.0)

    probe._on_sky_disc_calculated(
        {
            "sky_disc": None,
            "geometry": probe.geometry(),
            "view_center": _VIEWER.view_center,
            "render_generation": 3,
            "stars": stars,
            "star_time": star_time,
        }
    )

    assert probe.state.celestial_data is newer
    assert probe.client_updates == 0


def test_twilight_sky_disc_and_stars_apply_together_with_aligned_timers() -> None:
    catalog = _star_catalog()
    celestial = _celestial_data(catalog, astropy.time.Time("2026-11-30T12:00:00"))
    probe = _SkyUpdateProbe(celestial)
    probe.state.star_refresh_source = celestial
    stars, star_time = _refreshed_stars(catalog, celestial, 15.0)
    sky_disc_image = object()
    before = datetime.now(timezone.utc)

    probe._on_sky_disc_calculated(
        {
            "sky_disc": sky_disc_image,
            "sun_alt_deg": -5.0,
            "geometry": probe.geometry(),
            "view_center": _VIEWER.view_center,
            "render_generation": 3,
            "stars": stars,
            "star_time": star_time,
        }
    )

    assert probe.state.sky_disc_image is sky_disc_image
    assert probe.state.celestial_data is not None
    assert probe.state.celestial_data.stars is stars
    # The composite cache is keyed on the disc image; glow masks stay cached.
    assert probe._compositor.count == 0
    assert probe.client_updates == 1
    star_next = probe.state.star_next_refresh_utc
    assert star_next is not None
    assert star_next == probe.state.sky_disc_next_refresh_utc
    assert star_next >= before + timedelta(seconds=15)


def test_render_cache_stamps_separate_star_table_from_scene() -> None:
    catalog = _star_catalog()
    celestial = _celestial_data(catalog, astropy.time.Time("2026-11-30T12:00:00"))
    stars, star_time = _refreshed_stars(catalog, celestial, 15.0)
    refreshed = replace(celestial, stars=stars, star_time=star_time)
    stub = SimpleNamespace(_render_cache_stamp=lambda value: None if value is None else id(value))

    assert SkyWindowRenderCacheMixin._celestial_scene_cache_stamp(
        stub, celestial
    ) == SkyWindowRenderCacheMixin._celestial_scene_cache_stamp(stub, refreshed)
    assert SkyWindowRenderCacheMixin._star_table_cache_stamp(
        stub, celestial
    ) != SkyWindowRenderCacheMixin._star_table_cache_stamp(stub, refreshed)
    newer = _celestial_data(catalog, astropy.time.Time("2026-11-30T12:01:00"))
    assert SkyWindowRenderCacheMixin._celestial_scene_cache_stamp(
        stub, celestial
    ) != SkyWindowRenderCacheMixin._celestial_scene_cache_stamp(stub, newer)
