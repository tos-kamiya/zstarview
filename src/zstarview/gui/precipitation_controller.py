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
                    # Let the window schedule projection under its usual gating.
                    self.precipitation_source_ready.emit(source)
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
        """Project the cached source when it was fetched for this viewer's area."""
        cached_source = self._cached_source
        if self._stopping or cached_source is None:
            return
        cached_key, source = cached_source
        samples = generate_precipitation_request_samples(
            viewer_data.lat_deg, viewer_data.lon_deg
        )
        if precipitation_cache_key(samples) == cached_key:
            self._services.submit(self._project, source, viewer_data)

    def projection_is_current(
        self, projection_key: OverlayProjectionKey, viewer_data: ViewerData
    ) -> bool:
        cached_source = self._cached_source
        return cached_source is not None and projection_key == _projection_key(
            cached_source[1], viewer_data
        )

    def _project(
        self, source: OverlaySource[PrecipitationSnapshot], viewer_data: ViewerData
    ) -> None:
        projection_key = _projection_key(source, viewer_data)
        try:
            with self._services.native_work_lock:
                cached_source = self._cached_source
                # Drop work for a source replaced while this task was queued.
                if self._stopping or cached_source is None or source is not cached_source[1]:
                    return
                columns = project_precipitation_columns(source.data, viewer_data)
        except (OSError, RuntimeError, TypeError, ValueError) as exc:
            if not self._stopping:
                self.precipitation_projection_failed.emit(
                    {"projection_key": projection_key, "error": str(exc)}
                )
            return
        if not self._stopping:
            self.precipitation_ready.emit(
                {
                    "source_snapshot": source,
                    "projection_key": projection_key,
                    "columns": columns,
                }
            )

    def _finished(self, future: Future[None]) -> None:
        if self._stopping:
            return
        try:
            future.result()
        except (OSError, RuntimeError, TypeError, ValueError) as exc:
            self.precipitation_failed.emit({"error": str(exc)})


def _projection_key(
    source: OverlaySource[PrecipitationSnapshot], viewer: ViewerData
) -> OverlayProjectionKey:
    # OverlaySource compares by identity, so a refetch always changes the key.
    return OverlayProjectionKey(
        source,
        (viewer.location, viewer.observer_height_m, viewer.ground_elevation_m),
    )
