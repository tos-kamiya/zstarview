from __future__ import annotations

import logging
import threading
import time
from concurrent.futures import Future
from dataclasses import dataclass, replace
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


@dataclass(frozen=True)
class _GeoSatelliteRequest:
    """One Geo-sat update; ``download`` is set when only projection remains.

    ``reuse_source`` lets dispatch attach the last published source instead of
    fetching again; the window sets it only while that source is still due.
    """

    request_id: int
    observer_lat: float
    observer_lon: float
    alt: float
    az: float
    fov_deg: float
    radius_px: int
    content_fov_deg: float
    sun_alt_deg: float
    sun_az_deg: float
    moon_altaz_phase: tuple[float, float, float] | None
    target_time_utc: datetime | None
    historical: bool
    render_generation: int
    reason: str
    reuse_source: bool = False
    download: GeoSatelliteDownloadResult | None = None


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
        self._pending_request: _GeoSatelliteRequest | None = None
        self._projection_paused = False
        self._deferred_projection: _GeoSatelliteRequest | None = None
        # Last source announced through geo_source_ready, with its mode.
        self._published_source: tuple[bool, GeoSatelliteDownloadResult] | None = None
        self._fetching = False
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

    def is_fetching_source(self) -> bool:
        """Return True while a worker is acquiring a new source image."""
        with self._lock:
            return self._fetching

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
        self._dispatch(request)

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
        reuse_source: bool = False,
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
        with self._lock:
            if self._stopping:
                return False
            self._latest_request_id += 1
            self._deferred_projection = None
            request = _GeoSatelliteRequest(
                request_id=self._latest_request_id,
                observer_lat=float(observer_lat),
                observer_lon=float(observer_lon),
                alt=float(alt),
                az=float(az),
                fov_deg=float(fov_deg),
                radius_px=max(1, int(radius_px)),
                content_fov_deg=float(
                    content_fov_deg if content_fov_deg is not None else fov_deg
                ),
                sun_alt_deg=float(sun_alt_deg),
                sun_az_deg=float(sun_az_deg),
                moon_altaz_phase=moon_altaz_phase,
                target_time_utc=target,
                historical=historical,
                render_generation=int(render_generation),
                reason=str(reason),
                reuse_source=bool(reuse_source),
            )
            if self._running:
                self._pending_request = request
                return False
            self._running = True

        self._dispatch(request)
        return True

    def _dispatch(self, request: _GeoSatelliteRequest) -> None:
        """Attach a reusable source, announce a fetch if needed, and run."""
        with self._lock:
            published = self._published_source
            if (
                request.download is None
                and request.reuse_source
                and published is not None
                and published[0] == request.historical
            ):
                request = replace(request, download=published[1])
        if request.download is None:
            self.geo_started.emit(
                {
                    "banner": "Geo-sat + Cache"
                    if request.historical
                    else "Geo-sat + Downloading",
                    "historical": request.historical,
                }
            )
        self._spawn_worker(request)

    def _spawn_worker(self, request: _GeoSatelliteRequest) -> None:
        worker = self._services.submit(self._run_update, request)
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

    def _is_latest(self, request: _GeoSatelliteRequest) -> bool:
        with self._lock:
            return not self._stopping and request.request_id == self._latest_request_id

    def _publish_source(
        self, request: _GeoSatelliteRequest, download: GeoSatelliteDownloadResult
    ) -> bool:
        """Keep a fetched source unless a queued request needs a different one."""
        with self._lock:
            pending = self._pending_request
            if self._stopping or (
                pending is not None
                and pending.download is None
                and not (pending.reuse_source and pending.historical == request.historical)
            ):
                return False
            self._published_source = (request.historical, download)
            return True

    def _should_skip_projection(
        self, request: _GeoSatelliteRequest, download: GeoSatelliteDownloadResult
    ) -> bool:
        with self._lock:
            if self._stopping or request.request_id != self._latest_request_id:
                return True
            if self._projection_paused:
                self._deferred_projection = replace(request, download=download)
                return True
        return False

    def _run_update(self, request: _GeoSatelliteRequest) -> None:
        download = request.download
        next_req: _GeoSatelliteRequest | None = None
        try:
            if download is None:
                logger.info("Fetching Geo-satellite data (%s)...", request.reason)
                with self._lock:
                    self._fetching = True
                try:
                    download = fetch_geo_satellite_source(
                        target_time_utc=request.target_time_utc,
                        historical=request.historical,
                    )
                finally:
                    with self._lock:
                        self._fetching = False
                if self._publish_source(request, download):
                    self.geo_source_ready.emit(
                        {
                            "source_snapshot": OverlaySource(
                                download,
                                download.captured_at_utc or download.fetched_at_utc,
                                datetime.now(timezone.utc),
                            ),
                            "banner": "Geo-sat + Projecting",
                        }
                    )

            if self._should_skip_projection(request, download):
                return
            with self._services.native_work_lock:
                if self._should_skip_projection(request, download):
                    return
                result = project_geo_satellite_source(
                    download,
                    observer_lat=request.observer_lat,
                    observer_lon=request.observer_lon,
                    alt=request.alt,
                    az=request.az,
                    fov_deg=request.fov_deg,
                )

            if result.voxel_source is None:
                raise RuntimeError("Geo-satellite pipeline returned no voxel source")
            voxel_source = result.voxel_source
            if self._should_skip_projection(request, download):
                return
            cloud_rgba = render_cloud_voxel_image(
                voxel_source,
                lat=request.observer_lat,
                lon=request.observer_lon,
                view_center=(request.alt, request.az),
                edge_fov_deg=request.fov_deg,
                content_fov_deg=request.content_fov_deg,
                radius_px=request.radius_px,
                sun_alt_deg=request.sun_alt_deg,
                sun_az_deg=request.sun_az_deg,
                request_id=request.request_id,
                timeout_s=120.0,
                mark_style=self._cloud_voxel_mark_style,
                moon_altaz_phase=request.moon_altaz_phase,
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
            if self._is_latest(request):
                self.geo_ready.emit(
                    {
                        "image": cloud_rgba,
                        "meta": meta,
                        "alt": request.alt,
                        "az": request.az,
                        "time_utc": captured_at_utc,
                        "altaz_grid": result.altaz_grid,
                        "coverage_ratio": float(voxel_source.valid_mask.mean()),
                        "source_key": None,
                        "request_id": request.request_id,
                        "render_generation": request.render_generation,
                        "lighting_key": cloud_light_input_key(
                            (request.sun_alt_deg, request.sun_az_deg), request.moon_altaz_phase
                        ),
                        "captured_at_utc": captured_at_utc,
                        "fetched_at_utc": download.fetched_at_utc,
                        "refreshed_at_utc": datetime.now(timezone.utc),
                        "banner": "",
                    }
                )
        except Exception as exc:
            logger.warning("Geo-satellite update failed: %s", exc, exc_info=True)
            if self._is_latest(request):
                self.geo_failed.emit(
                    {
                        "banner": "Geo-sat + unavailable"
                        if request.historical
                        else "Geo-sat + error",
                        "historical": request.historical,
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
                self._dispatch(next_req)
