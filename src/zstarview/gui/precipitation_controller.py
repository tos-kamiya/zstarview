from __future__ import annotations

import threading
from concurrent.futures import Future
from datetime import datetime, timezone

from PySide6.QtCore import QObject, Signal

from ..precipitation import (
    PrecipitationSnapshot,
    fetch_open_meteo_precipitation,
    generate_precipitation_request_samples,
    precipitation_cache_key,
    precipitation_snapshot_is_fresh,
    project_precipitation_columns,
)
from ..types import ViewerData
from .application_services import ApplicationServices
from .overlay_source import OverlayProjectionKey, OverlaySource


class PrecipitationController(QObject):
    precipitation_started = Signal(object)
    precipitation_source_ready = Signal(object)
    precipitation_ready = Signal(object)
    precipitation_projection_failed = Signal(object)
    precipitation_failed = Signal(object)

    def __init__(
        self, *, services: ApplicationServices, parent: QObject | None = None
    ) -> None:
        super().__init__(parent)
        self._services = services
        self._future: Future[None] | None = None
        self._stopping = False
        self._cached_source: tuple[tuple[object, ...], OverlaySource[PrecipitationSnapshot]] | None = None

    def shutdown(self) -> None:
        self._stopping = True

    def has_in_flight_update(self) -> bool:
        return self._future is not None and not self._future.done()

    def update(self, *, viewer_data: ViewerData, reason: str = "manual") -> bool:
        if self._stopping or self.has_in_flight_update():
            return False
        samples = generate_precipitation_request_samples(
            viewer_data.lat_deg, viewer_data.lon_deg
        )
        key = precipitation_cache_key(samples)
        now = datetime.now(timezone.utc)
        cached_source = self._cached_source
        if cached_source is not None:
            cached_key, source = cached_source
            snapshot = source.data
            if key == cached_key and precipitation_snapshot_is_fresh(snapshot, now_utc=now):
                if reason == "toggle-on":
                    self.project(snapshot=snapshot, viewer_data=viewer_data)
                return False
        self.precipitation_started.emit({"reason": reason})
        future: Future[None] = Future()
        self._future = future
        thread = threading.Thread(
            target=self._run,
            args=(future, samples, key, now),
            name="precipitation",
            daemon=True,
        )
        future.add_done_callback(self._finished)
        thread.start()
        return True

    def _run(self, future, samples, key, target_time_utc) -> None:
        try:
            snapshot = fetch_open_meteo_precipitation(
                samples, target_time_utc=target_time_utc
            )
        except (OSError, RuntimeError, TypeError, ValueError) as exc:
            future.set_exception(exc)
            return
        observed_at = snapshot.values[0].forecast_time_utc if snapshot.values else None
        source = OverlaySource(snapshot, observed_at, snapshot.fetched_at_utc)
        self._cached_source = (key, source)
        future.set_result(None)
        if not self._stopping:
            self.precipitation_source_ready.emit(source)

    def project_cached(self, *, viewer_data: ViewerData) -> None:
        cached_source = self._cached_source
        if cached_source is not None:
            self.project(snapshot=cached_source[1].data, viewer_data=viewer_data)

    def project(self, *, snapshot: PrecipitationSnapshot, viewer_data: ViewerData) -> None:
        if self._stopping:
            return
        if self.projection_is_current(snapshot, viewer_data, viewer_data):
            self._services.submit(self._project, snapshot, viewer_data)

    def projection_is_current(
        self,
        snapshot: PrecipitationSnapshot,
        projected_viewer: ViewerData,
        current_viewer: ViewerData,
    ) -> bool:
        cached_source = self._cached_source
        if cached_source is None or _projection_key(
            snapshot, projected_viewer
        ) != _projection_key(cached_source[1].data, current_viewer):
            return False
        samples = generate_precipitation_request_samples(
            current_viewer.lat_deg, current_viewer.lon_deg
        )
        return precipitation_cache_key(samples) == cached_source[0]

    def _project(
        self, snapshot: PrecipitationSnapshot, viewer_data: ViewerData
    ) -> None:
        payload = {"snapshot": snapshot, "viewer_data": viewer_data}
        try:
            with self._services.native_work_lock:
                cached_source = self._cached_source
                if self._stopping or cached_source is None or snapshot is not cached_source[1].data:
                    return
                columns = project_precipitation_columns(snapshot, viewer_data)
        except (OSError, RuntimeError, TypeError, ValueError) as exc:
            if not self._stopping:
                self.precipitation_projection_failed.emit({**payload, "error": str(exc)})
            return
        if not self._stopping:
            self.precipitation_ready.emit({**payload, "columns": columns})

    def _finished(self, future: Future[None]) -> None:
        if self._stopping:
            return
        try:
            future.result()
        except (OSError, RuntimeError, TypeError, ValueError) as exc:
            self.precipitation_failed.emit({"error": str(exc)})


def _projection_key(
    snapshot: PrecipitationSnapshot, viewer: ViewerData
) -> OverlayProjectionKey:
    return OverlayProjectionKey(
        id(snapshot),
        (viewer.location, viewer.observer_height_m, viewer.ground_elevation_m),
    )
