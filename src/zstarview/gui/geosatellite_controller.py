from __future__ import annotations

import logging
import threading
import time
from concurrent.futures import Future
from datetime import datetime, timezone
from types import SimpleNamespace

from PySide6.QtCore import QObject, Signal

from ..cloud_night_lighting import cloud_light_input_key
from ..cloud_voxel_style import (
    DEFAULT_CLOUD_VOXEL_MARK_STYLE,
    CloudVoxelMarkStyle,
    render_cloud_voxel_image,
)
from ..geosatellite.pipeline import (
    fetch_geo_satellite_source,
    project_geo_satellite_source,
)
from ..geosatellite.types import GeoSatelliteDownloadResult
from .application_services import ApplicationServices, wait_for_gui_futures
from .overlay_source import OverlaySource

logger = logging.getLogger(__name__)


class GeoSatelliteController(QObject):
    geo_started = Signal(object)
    geo_source_ready = Signal(object)
    geo_ready = Signal(object)
    geo_failed = Signal(object)

    def __init__(
        self,
        services: ApplicationServices | None = None,
        parent: QObject | None = None,
        *,
        cloud_voxel_mark_style: CloudVoxelMarkStyle = DEFAULT_CLOUD_VOXEL_MARK_STYLE,
    ) -> None:
        super().__init__(parent)
        self._owns_services = services is None
        self._services = services or ApplicationServices()
        self._cloud_voxel_mark_style = cloud_voxel_mark_style
        self._running = False
        self._stopping = False
        self._pending_request: dict[str, object] | None = None
        self._projection_paused = False
        self._deferred_projection: dict[str, object] | None = None
        self._latest_request_id = 0
        self._active_workers: set[Future[None]] = set()
        self._lock = threading.Lock()

    def shutdown(self, *, wait_timeout_s: float | None = None) -> None:
        with self._lock:
            self._stopping = True
            self._pending_request = None
            self._deferred_projection = None
        self._wait_for_workers(wait_timeout_s)
        if self._owns_services:
            self._services.shutdown(wait=True)

    def has_in_flight_update(self) -> bool:
        with self._lock:
            return bool(self._running or self._pending_request is not None or self._active_workers)

    def set_projection_paused(self, paused: bool) -> None:
        with self._lock:
            self._projection_paused = paused
            if paused or self._stopping or self._deferred_projection is None:
                return
            request = self._deferred_projection
            self._deferred_projection = None
            if self._running:
                self._pending_request = request
                return
            self._running = True
        self._spawn_worker(request)

    def update(
        self,
        *,
        observer_lat: float,
        observer_lon: float,
        alt: float,
        az: float,
        fov_deg: float,
        radius_px: int = 255,
        content_fov_deg: float | None = None,
        sun_alt_deg: float = -90.0,
        sun_az_deg: float = 0.0,
        moon_altaz_phase: tuple[float, float, float] | None = None,
        target_time_utc: datetime | None = None,
        render_generation: int = 0,
        reason: str = "manual",
    ) -> bool:
        target = (
            target_time_utc.astimezone(timezone.utc)
            if target_time_utc is not None
            else None
        )
        historical = bool(
            target is not None
            and (datetime.now(timezone.utc) - target).total_seconds() > 300.0
        )
        request: dict[str, object] = {
            "observer_lat": float(observer_lat),
            "observer_lon": float(observer_lon),
            "alt": float(alt),
            "az": float(az),
            "fov_deg": float(fov_deg),
            "radius_px": max(1, int(radius_px)),
            "content_fov_deg": float(content_fov_deg if content_fov_deg is not None else fov_deg),
            "sun_alt_deg": float(sun_alt_deg),
            "sun_az_deg": float(sun_az_deg),
            "moon_altaz_phase": moon_altaz_phase,
            "target_time_utc": target,
            "historical": historical,
            "render_generation": int(render_generation),
            "reason": str(reason),
        }
        with self._lock:
            if self._stopping:
                return False
            self._latest_request_id += 1
            self._deferred_projection = None
            request["request_id"] = int(self._latest_request_id)
            if self._running:
                self._pending_request = dict(request)
                return False
            self._running = True

        self.geo_started.emit(
            {
                "banner": "Geo-sat + Cache" if historical else "Geo-sat + Downloading",
                "historical": historical,
            }
        )
        self._spawn_worker(request)
        return True

    def _spawn_worker(self, request: dict[str, object]) -> None:
        worker = self._services.submit(self._run_update, request, **request)
        with self._lock:
            if self._stopping:
                return
            self._active_workers.add(worker)
            if worker.done():
                self._active_workers.discard(worker)
                return
        worker.add_done_callback(self._unregister_worker)

    def _unregister_worker(self, worker: Future[None]) -> None:
        with self._lock:
            self._active_workers.discard(worker)

    def _wait_for_workers(self, wait_timeout_s: float | None) -> None:
        deadline = None if wait_timeout_s is None else time.monotonic() + max(0.0, float(wait_timeout_s))
        while True:
            with self._lock:
                workers = tuple(self._active_workers)
            if not workers:
                return
            if deadline is None:
                wait_for_gui_futures(workers, None)
                continue
            remaining = deadline - time.monotonic()
            if remaining <= 0.0:
                logger.warning(
                    "Timed out waiting for %d Geo-satellite worker task(s) to finish during shutdown",
                    len(workers),
                )
                return
            wait_for_gui_futures(workers, remaining)

    def _should_skip_projection(
        self, request: dict[str, object], download: GeoSatelliteDownloadResult
    ) -> bool:
        with self._lock:
            if self._stopping or request["request_id"] != self._latest_request_id:
                return True
            if self._projection_paused:
                self._deferred_projection = {**request, "download": download}
                return True
        return False

    def _run_update(
        self,
        request: dict[str, object],
        *,
        observer_lat: float,
        observer_lon: float,
        alt: float,
        az: float,
        fov_deg: float,
        radius_px: int,
        content_fov_deg: float,
        sun_alt_deg: float,
        sun_az_deg: float,
        render_generation: int,
        reason: str,
        request_id: int,
        target_time_utc: datetime | None = None,
        historical: bool = False,
        moon_altaz_phase: tuple[float, float, float] | None = None,
        download: GeoSatelliteDownloadResult | None = None,
    ) -> None:
        next_req: dict[str, object] | None = None
        try:
            if download is None:
                logger.info("Fetching Geo-satellite data (%s)...", reason)
                download = fetch_geo_satellite_source(
                    target_time_utc=target_time_utc,
                    historical=historical,
                )
                with self._lock:
                    is_latest = not self._stopping and request_id == self._latest_request_id
                if is_latest:
                    refreshed_at = datetime.now(timezone.utc)
                    self.geo_source_ready.emit(
                        {
                            "source_snapshot": OverlaySource(
                                download,
                                download.captured_at_utc or download.fetched_at_utc,
                                refreshed_at,
                            ),
                            "download": download,
                            "captured_at_utc": download.captured_at_utc,
                            "fetched_at_utc": download.fetched_at_utc,
                            "refreshed_at_utc": refreshed_at,
                            "banner": "Geo-sat + Projecting",
                            "historical": historical,
                        }
                    )

            if self._should_skip_projection(request, download):
                return
            with self._services.native_work_lock:
                if self._should_skip_projection(request, download):
                    return
                result = project_geo_satellite_source(
                    download,
                    observer_lat=observer_lat,
                    observer_lon=observer_lon,
                    alt=alt,
                    az=az,
                    fov_deg=fov_deg,
                )

            if result.voxel_source is None:
                raise RuntimeError("Geo-satellite pipeline returned no voxel source")
            voxel_source = result.voxel_source
            if self._should_skip_projection(request, download):
                return
            cloud_rgba = render_cloud_voxel_image(
                voxel_source,
                lat=float(observer_lat),
                lon=float(observer_lon),
                view_center=(float(alt), float(az)),
                edge_fov_deg=float(fov_deg),
                content_fov_deg=float(content_fov_deg),
                radius_px=int(radius_px),
                sun_alt_deg=float(sun_alt_deg),
                sun_az_deg=float(sun_az_deg),
                request_id=int(request_id),
                timeout_s=120.0,
                mark_style=self._cloud_voxel_mark_style,
                moon_altaz_phase=moon_altaz_phase,
                native_work_lock=self._services.native_work_lock,
            )
            download = result.download
            captured_at_utc = download.captured_at_utc or download.fetched_at_utc
            meta = SimpleNamespace(
                satellite="Geo-sat",
                product=str(download.kind),
                time_utc=captured_at_utc,
                src_paths=[],
            )
            with self._lock:
                is_latest = not self._stopping and request_id == self._latest_request_id
            if is_latest:
                self.geo_ready.emit(
                    {
                        "image": cloud_rgba,
                        "meta": meta,
                        "alt": float(alt),
                        "az": float(az),
                        "time_utc": captured_at_utc,
                        "altaz_grid": result.altaz_grid,
                        "coverage_ratio": float(voxel_source.valid_mask.mean()),
                        "source_key": None,
                        "request_id": request_id,
                        "render_generation": int(render_generation),
                        "lighting_key": cloud_light_input_key(
                            (sun_alt_deg, sun_az_deg), moon_altaz_phase
                        ),
                        "captured_at_utc": captured_at_utc,
                        "fetched_at_utc": download.fetched_at_utc,
                        "refreshed_at_utc": datetime.now(timezone.utc),
                        "banner": "",
                    }
                )
        except Exception as exc:
            logger.warning("Geo-satellite update failed: %s", exc, exc_info=True)
            with self._lock:
                is_latest = not self._stopping and request_id == self._latest_request_id
            if is_latest:
                self.geo_failed.emit(
                    {
                        "banner": "Geo-sat + unavailable"
                        if historical
                        else "Geo-sat + error",
                        "historical": historical,
                        "source_acquired": download is not None,
                    }
                )
        finally:
            with self._lock:
                if not self._stopping:
                    next_req = self._pending_request
                self._pending_request = None
                self._running = next_req is not None
            if next_req is not None:
                if "download" not in next_req:
                    self.geo_started.emit(
                        {
                            "banner": "Geo-sat + Cache"
                            if bool(next_req.get("historical", False))
                            else "Geo-sat + Downloading",
                            "historical": bool(next_req.get("historical", False)),
                        }
                    )
                self._spawn_worker(next_req)
