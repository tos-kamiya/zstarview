from __future__ import annotations

import logging
from datetime import datetime, timedelta, timezone
from typing import cast

from ..cloud_night_lighting import cloud_illumination_key, cloud_moon_input
from ..clouddisc.types import CloudSourceData
from ..geosatellite.pipeline import is_within_europe_band
from ..geosatellite.types import GeoSatelliteDownloadResult
from ..overlay_time import (
    overlay_availability_for_delta,
    overlay_source_time_utc_from_delta,
)
from ..paths import CLOUD_UPDATE_INTERVAL
from .cloud_state import CloudImageState
from .geosatellite_state import GeoSatelliteState
from .overlay_source import OverlaySource
from .window_shared_state import SkyWindowSharedState
from .window_update_common import (
    _CloudProjectionUpdateOwner,
    _request_cloud_projection_update,
)

logger = logging.getLogger(__name__)


def _source_refresh_not_due(due: datetime | None) -> bool:
    return due is not None and datetime.now(timezone.utc) < due


def _postpone_source_refresh_due(
    state: CloudImageState | GeoSatelliteState, retry_at: datetime
) -> None:
    """Keep reusing the held source until the scheduled retry after a failure."""
    if state.source_refresh_due_utc is not None:
        state.source_refresh_due_utc = max(state.source_refresh_due_utc, retry_at)


def _source_refresh_times(
    state: CloudImageState | GeoSatelliteState,
    source: OverlaySource[object],
    *,
    schedule_source: str,
) -> tuple[datetime, datetime]:
    """Return a new source's refresh time and its next-fetch deadline.

    The deadline is also how long the source may be reprojected without a
    refetch.
    """
    refreshed_at = source.refreshed_at_utc or datetime.now(timezone.utc)
    delay = state.refresh_schedule.next_delay_seconds(
        observed_at=source.observed_at_utc,
        completed_at=refreshed_at,
        source=schedule_source,
    )
    return refreshed_at, refreshed_at + timedelta(seconds=delay)


class SkyWindowCloudUpdatesMixin(SkyWindowSharedState):
    def request_cloud_projection_update(self, *, reason: str) -> None:
        _request_cloud_projection_update(
            cast(_CloudProjectionUpdateOwner, self), reason=reason
        )

    def _geo_satellite_mode_active(self) -> bool:
        return bool(
            self._geo_satellite_enabled
            and self._geosatellite_controller is not None
            and float(self.cloud_disc_alpha) > 0.0
            and overlay_availability_for_delta(
                self.delta_t, allow_cached_history=True
            ).cloud
            and is_within_europe_band(
                float(self.viewer_data.lat_deg), float(self.viewer_data.lon_deg)
            )
        )

    def _active_cloud_state(self):
        if self._geo_satellite_mode_active():
            return self.geosatellite_state
        return self.cloud_state

    def _cloud_projection_next_refresh_delay_ms(self) -> int | None:
        next_refresh_utc = self.state.cloud_projection_next_refresh_utc
        if next_refresh_utc is None:
            return None
        return max(
            0,
            int(
                round(
                    (next_refresh_utc - datetime.now(timezone.utc)).total_seconds()
                    * 1000.0
                )
            ),
        )

    def _safe_request_cloud_repaint(self) -> None:
        """Best-effort repaint request; ignores teardown-time signal errors."""
        if self._is_shutting_down:
            return
        try:
            self.cloud_repaint_requested.emit()
        except RuntimeError:
            logger.debug("Skip cloud repaint emit during shutdown.")

    def _cloud_layer_enabled(self) -> bool:
        if float(self.cloud_disc_alpha) <= 0.0:
            return False
        if self._geo_satellite_mode_active():
            return self._geosatellite_controller is not None
        return self._clouddisc is not None and self._cloud_controller is not None

    def start_background_cloud_update(self, reason: str = "manual") -> None:
        if self._is_shutting_down:
            return
        if self._viewport_interaction_active():
            return
        if self._geo_satellite_mode_active():
            self.start_background_geo_satellite_update(reason=reason)
            return
        if not (self._cloud_controller and self._cloud_layer_enabled()):
            return
        lat, lon = self.viewer_data.location
        self._cloud_controller.update_source(
            lat=lat,
            lon=lon,
            reason=reason,
            target_time_utc=overlay_source_time_utc_from_delta(self.delta_t),
        )

    def start_background_geo_satellite_update(
        self, reason: str = "manual", *, reuse_source: bool = False
    ) -> bool:
        if self._is_shutting_down:
            return False
        if self._viewport_interaction_active():
            return False
        if not self._geo_satellite_mode_active():
            return False
        if self._geosatellite_controller is None:
            return False
        lat, lon = self.viewer_data.location
        sun_altaz = next(
            (
                (float(body.alt), float(body.az))
                for body in (
                    self.state.celestial_data.planets
                    if self.state.celestial_data is not None
                    else ()
                )
                if body.name == "sun"
            ),
            (-90.0, 0.0),
        )
        return self._geosatellite_controller.update(
            observer_lat=lat,
            observer_lon=lon,
            alt=float(self.viewer_data.view_alt_deg),
            az=float(self.viewer_data.view_az_deg),
            fov_deg=float(self.viewer_data.edge_fov_deg) + 2.0,
            radius_px=int(self.state.cloud_base_size),
            content_fov_deg=float(self.content_fov_deg),
            sun_alt_deg=sun_altaz[0],
            sun_az_deg=sun_altaz[1],
            moon_altaz_phase=cloud_moon_input(
                self.state.celestial_data.planets if self.state.celestial_data else ()
            ),
            target_time_utc=overlay_source_time_utc_from_delta(self.delta_t),
            render_generation=int(self._disc_generation),
            reason=reason,
            reuse_source=reuse_source,
        )

    def _geo_satellite_source_reusable(self) -> bool:
        # A fetch already running will publish a source that a reuse request
        # picks up; asking for another fetch would only queue a duplicate.
        controller = self._geosatellite_controller
        return _source_refresh_not_due(self.geosatellite_state.source_refresh_due_utc) or (
            controller is not None and controller.is_fetching_source()
        )

    def _cloud_source_reusable(self) -> bool:
        return _source_refresh_not_due(self.cloud_state.source_refresh_due_utc)

    def reproject_geo_satellite_overlay(self, reason: str = "manual") -> bool:
        """Reproject Geo-sat, fetching only when the held source is due."""
        return self.start_background_geo_satellite_update(
            reason=reason, reuse_source=self._geo_satellite_source_reusable()
        )

    def _start_cloud_projection_update(self, reason: str = "manual") -> bool:
        if self._is_shutting_down or self.state.display_updates_paused:
            return False
        if self._viewport_interaction_active():
            return False
        if self._geo_satellite_mode_active():
            return self.reproject_geo_satellite_overlay(reason=reason)
        if not (self._cloud_controller and self._cloud_layer_enabled()):
            return False
        if not self._cloud_controller.has_source_data():
            return False
        if not self._cloud_source_reusable():
            # Fetch first; source-ready reprojects for the then-current view.
            self.state.cloud_projection_next_refresh_utc = None
            self.start_background_cloud_update(reason=reason)
            return False
        alt, az = self.viewer_data.view_center
        return self._cloud_controller.update_render(
            alt=alt,
            az=az,
            radius_px=self.state.cloud_base_size,
            content_fov_deg=float(self.content_fov_deg),
            edge_fov_deg=float(self.viewer_data.edge_fov_deg),
            sun_altaz=next(
                (
                    (float(body.alt), float(body.az))
                    for body in (self.state.celestial_data.planets if self.state.celestial_data else ())
                    if body.name == "sun"
                ),
                (-90.0, 0.0),
            ),
            reason=reason,
            render_generation=int(self._disc_generation),
            moon_altaz_phase=cloud_moon_input(
                self.state.celestial_data.planets if self.state.celestial_data else ()
            ),
        )

    def reproject_cloud_overlay(self, reason: str = "manual") -> None:
        if self._is_shutting_down:
            return
        if self._viewport_interaction_active():
            return
        if self._geo_satellite_mode_active():
            self.reproject_geo_satellite_overlay(reason=reason)
            return
        if not (self._cloud_controller and self._cloud_layer_enabled()):
            return
        if not (
            self._cloud_controller.has_source_data() and self._cloud_source_reusable()
        ):
            self.state.cloud_projection_next_refresh_utc = None
            self.start_background_cloud_update(reason=reason)
            return
        self.state.cloud_projection_next_refresh_utc = datetime.now(timezone.utc)
        if not self.state.display_updates_paused:
            self._on_scheduler_tick()

    def _on_geosatellite_started(self, payload: dict) -> None:
        if bool(payload.get("historical")):
            self.geosatellite_state.clear_data()
            self._compositor.invalidate()
            self._safe_request_cloud_repaint()
        banner = str(payload.get("banner", "")).strip()
        if banner:
            self.geosatellite_state.set_banner(banner)
        self.request_client_update()

    def _on_geosatellite_source_ready(self, payload: dict) -> None:
        source: OverlaySource[GeoSatelliteDownloadResult] = payload["source_snapshot"]
        refreshed_at, refresh_due = _source_refresh_times(
            self.geosatellite_state,
            source,
            schedule_source="geo-satellite:" + str(source.data.kind),
        )
        banner = str(payload.get("banner", "")).strip()
        self.geosatellite_state.set_source_ready(
            refreshed_at_utc=refreshed_at,
            refresh_due_utc=refresh_due,
            banner_text=banner or "Geo-sat + Projecting",
            current_source="Geo-sat",
        )
        self.state.cloud_next_refresh_utc = refresh_due
        self.state.cloud_projection_next_refresh_utc = None

    def _on_geosatellite_ready(self, payload: dict) -> None:
        if payload.get("lighting_key") is not None and self._cloud_lighting_result_is_stale(payload):
            return
        current_generation = int(self._disc_generation)
        payload_generation = int(payload.get("render_generation", current_generation))
        if payload_generation != current_generation and not self._is_shutting_down:
            logger.debug(
                "Discard stale Geo-satellite payload generation=%s current=%s",
                payload_generation,
                current_generation,
            )
            return
        captured_at_utc = payload.get("captured_at_utc")
        if not isinstance(captured_at_utc, datetime):
            captured_at_utc = payload.get("time_utc")
        if not isinstance(captured_at_utc, datetime):
            captured_at_utc = datetime.now(timezone.utc)
        fetched_at_utc = payload.get("fetched_at_utc")
        if not isinstance(fetched_at_utc, datetime):
            fetched_at_utc = captured_at_utc
        if self.geosatellite_state.image_hidden_until_reprojected:
            # A result requested before the latest view change is still for
            # the previous view; keep it hidden until the newer request lands.
            self.geosatellite_state.image_hidden_until_reprojected = (
                not self._geo_satellite_payload_matches_view(payload)
            )
        self.geosatellite_state.set_result(
            payload["image"],
            payload.get("meta"),
            az=float(payload["az"]),
            time_utc=captured_at_utc,
            altaz_grid=payload.get("altaz_grid"),
            coverage_ratio=payload.get("coverage_ratio"),
            source_key=payload.get("source_key"),
            request_id=payload.get("request_id"),
            current_source="Geo-sat",
            captured_at_utc=captured_at_utc,
            fetched_at_utc=fetched_at_utc,
        )
        self.state.cloud_projection_next_refresh_utc = None
        self._compositor.invalidate()
        if self.state.interaction_mode:
            self.state.cloud_repaint_deferred = True
            return
        self._safe_request_cloud_repaint()

    def _geo_satellite_payload_matches_view(self, payload: dict) -> bool:
        try:
            payload_alt = float(payload["alt"])
            payload_az = float(payload["az"])
        except (KeyError, TypeError, ValueError):
            return True
        view_alt, view_az = self.viewer_data.view_center
        az_diff = (payload_az - float(view_az) + 180.0) % 360.0 - 180.0
        return abs(payload_alt - float(view_alt)) < 1e-6 and abs(az_diff) < 1e-6

    def _on_geosatellite_failed(self, payload: dict) -> None:
        if self.geosatellite_state.image_hidden_until_reprojected:
            # Fall back to the previous image rather than an empty cloud layer.
            self.geosatellite_state.image_hidden_until_reprojected = False
            self._compositor.invalidate()
        if bool(payload.get("historical")):
            self.geosatellite_state.clear_data()
            self._compositor.invalidate()
        banner = str(payload.get("banner", "")).strip()
        if banner:
            self.geosatellite_state.set_error_banner(banner)
        if not payload.get("source_acquired"):
            retry_at = datetime.now(timezone.utc) + timedelta(seconds=CLOUD_UPDATE_INTERVAL)
            self.state.cloud_next_refresh_utc = retry_at
            _postpone_source_refresh_due(self.geosatellite_state, retry_at)
        self.state.cloud_projection_next_refresh_utc = None
        if self.state.interaction_mode:
            self.state.cloud_repaint_deferred = True
        if banner:
            self._safe_request_cloud_repaint()

    def _on_cloud_started(self, payload: dict) -> None:
        if bool(payload.get("historical")):
            self.cloud_state.clear_data()
            self._compositor.invalidate()
            self._safe_request_cloud_repaint()
        sat = str(payload.get("satellite", "")).strip()
        banner = str(payload.get("banner", "")).strip()
        if sat:
            self.cloud_state.current_satellite = sat
        if banner:
            self.cloud_state.set_error_banner(banner)
        if sat or banner:
            self.request_client_update()

    def _on_cloud_source_ready(self, payload: dict) -> None:
        source: OverlaySource[CloudSourceData] = payload["source_snapshot"]
        cloud_source = source.data
        sat = str(getattr(cloud_source, "satellite", "")).strip()
        source_key = getattr(cloud_source, "source_key", None)
        refreshed_at, refresh_due = _source_refresh_times(
            self.cloud_state,
            source,
            schedule_source=sat + ":" + str(getattr(source_key, "provider", "")),
        )
        banner = str(payload.get("banner", "")).strip()
        self.cloud_state.set_source_ready(
            refreshed_at_utc=refreshed_at,
            refresh_due_utc=refresh_due,
            satellite=sat or None,
            source_key=source_key,
            banner_text=banner or "Clouds: projecting...",
            altaz_grid=getattr(cloud_source, "altaz_grid", None),
        )
        self.state.cloud_next_refresh_utc = refresh_due
        self.state.cloud_projection_next_refresh_utc = datetime.now(timezone.utc)
        if self.state.interaction_mode:
            self.state.cloud_repaint_deferred = True
        elif not self.state.display_updates_paused:
            # While paused, the projection deadline above resumes the work.
            _request_cloud_projection_update(
                cast(_CloudProjectionUpdateOwner, self), reason="source-ready"
            )

    def _on_cloud_ready(self, payload: dict) -> None:
        if payload.get("lighting_key") is not None and self._cloud_lighting_result_is_stale(payload):
            return
        current_generation = int(self._disc_generation)
        payload_generation = int(payload.get("render_generation", current_generation))
        if payload_generation != current_generation:
            logger.debug(
                "Discard stale cloud payload generation=%s current=%s",
                payload_generation,
                current_generation,
            )
            if not self._is_shutting_down:
                _request_cloud_projection_update(
                    cast(_CloudProjectionUpdateOwner, self), reason="stale-render"
                )
            return
        self.cloud_state.set_result(
            payload["image"],
            payload.get("meta"),
            az=float(payload["az"]),
            time_utc=payload["time_utc"],
            altaz_grid=payload.get("altaz_grid"),
            coverage_ratio=payload.get("coverage_ratio"),
            source_key=payload.get("source_key"),
            request_id=payload.get("request_id"),
            source_expected_count=payload.get("source_expected_count"),
            source_available_count=payload.get("source_available_count"),
            source_completeness_ratio=payload.get("source_completeness_ratio"),
        )
        self.state.cloud_projection_next_refresh_utc = None
        self._compositor.invalidate()
        if self.state.interaction_mode:
            self.state.cloud_repaint_deferred = True
            return
        self._safe_request_cloud_repaint()

    def _cloud_lighting_result_is_stale(self, payload: dict) -> bool:
        lighting_key = payload.get("lighting_key")
        if lighting_key is None or self._is_shutting_down:
            return False
        current_key = cloud_illumination_key(
            self.state.celestial_data.planets if self.state.celestial_data else ()
        )
        if lighting_key == current_key:
            return False
        self.state.cloud_projection_next_refresh_utc = datetime.now(timezone.utc)
        logger.debug("Discard cloud image with outdated illumination")
        return True

    def _on_cloud_failed(self, payload: dict) -> None:
        if bool(payload.get("historical")):
            self.cloud_state.clear_data()
            self._compositor.invalidate()
        banner = str(payload.get("banner", "")).strip()
        if banner:
            self.cloud_state.set_error_banner(banner)
        retry_at = datetime.now(timezone.utc) + timedelta(seconds=CLOUD_UPDATE_INTERVAL)
        self.state.cloud_next_refresh_utc = retry_at
        _postpone_source_refresh_due(self.cloud_state, retry_at)
        self.state.cloud_projection_next_refresh_utc = None
        if self.state.interaction_mode:
            self.state.cloud_repaint_deferred = True
        if banner:
            self._safe_request_cloud_repaint()
