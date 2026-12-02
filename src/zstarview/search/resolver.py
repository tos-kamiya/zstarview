from __future__ import annotations

from collections.abc import Callable, Sequence
from datetime import datetime, timezone

from ..astro import radec_to_altaz
from ..location_resolver import PlaceSearchNetworkError, project_place_targets_to_altaz
from ..offline import is_offline
from .constants import SOLAR_SYSTEM_BODY_QUERIES
from .jpl import project_jpl_target_altaz_from_state_vector, search_jpl_targets
from .models import (
    SearchJumpTarget,
    SearchRequest,
    SearchResolution,
    SearchServiceError,
)
from .places import resolve_place_search
from .query import parse_search_query, search_target_matches_query
from .satellites import search_satellite_targets


def resolve_search_targets(
    query: str,
    local_targets: Sequence[SearchJumpTarget],
    *,
    satellite_search_callback: Callable[[str], Sequence[SearchJumpTarget]] | None = None,
    jpl_search_callback: Callable[[str], Sequence[SearchJumpTarget]] | None = None,
) -> SearchResolution:
    spec = parse_search_query(query)
    if not spec.normalized:
        return SearchResolution(query=spec.raw, candidates=tuple(), status="")
    if spec.normalized in SOLAR_SYSTEM_BODY_QUERIES:
        return SearchResolution(query=spec.raw, candidates=tuple(), status="")

    local_matches = tuple(
        target for target in local_targets if search_target_matches_query(target, spec)
    )
    if local_matches:
        return SearchResolution(
            query=spec.raw,
            candidates=local_matches,
            selected_target=local_matches[0] if len(local_matches) == 1 else None,
            status=f"Found {len(local_matches)} local result(s)",
        )

    if is_offline():
        # Satellite and JPL lookups need the network.
        return SearchResolution(
            query=spec.raw,
            candidates=tuple(),
            status="No local results (online search is off in offline mode)",
            online_search_skipped=True,
        )

    if satellite_search_callback is not None:
        satellite_query = spec.value or spec.raw
        satellite_candidates = tuple(satellite_search_callback(satellite_query))
        if satellite_candidates:
            return SearchResolution(
                query=spec.raw,
                candidates=satellite_candidates,
                selected_target=(
                    satellite_candidates[0] if len(satellite_candidates) == 1 else None
                ),
                status=(
                    f"Found {len(satellite_candidates)} satellite result(s)"
                ),
            )

    if jpl_search_callback is None:
        return SearchResolution(query=spec.raw, candidates=tuple(), status="")

    jpl_query = spec.value or spec.raw
    candidates = tuple(jpl_search_callback(jpl_query))
    return SearchResolution(
        query=spec.raw,
        candidates=candidates,
        selected_target=candidates[0] if len(candidates) == 1 else None,
        status=(
            f"Found {len(candidates)} JPL result(s)"
            if candidates
            else "No JPL results found"
        ),
    )


def resolve_search_request(
    request: SearchRequest,
    local_targets: Sequence[SearchJumpTarget],
    *,
    target_time_utc: datetime,
) -> SearchResolution:
    """Resolve a command-line or startup-profile search.

    Raises SearchServiceError when an online service could not be used, so that
    callers can tell a failed lookup from a search without candidates.
    """
    try:
        if request.kind == "place":
            return resolve_place_search(
                request.query,
                countrycode=request.countrycode,
                language=request.language,
            )
        return resolve_search_targets(
            request.query,
            local_targets,
            satellite_search_callback=lambda query: search_satellite_targets(
                query, target_time_utc=target_time_utc
            ),
            jpl_search_callback=lambda query: search_jpl_targets(
                query, target_time_utc=target_time_utc
            ),
        )
    except (OSError, PlaceSearchNetworkError, SearchServiceError) as exc:
        raise SearchServiceError(
            _ascii_text(f"Search for {request.query!r} could not be completed: {exc}")
        ) from exc


def format_search_failure_message(resolution: SearchResolution) -> str:
    """Describe a resolution without exactly one candidate."""
    count = len(resolution.candidates)
    if count == 0:
        message = f"No search candidates found for {resolution.query!r}"
        if resolution.online_search_skipped:
            message += " (online search is off in offline mode)"
    else:
        message = f"Search query {resolution.query!r} matched {count} candidates"
    return _ascii_text(message)


def _ascii_text(text: str) -> str:
    return text.encode("ascii", "backslashreplace").decode("ascii")


def compute_search_target_altaz(
    target: SearchJumpTarget,
    *,
    observer_lat: float,
    observer_lon: float,
    observer_height_m: float,
    target_time_utc: datetime | None = None,
    satellite_altaz_resolver: Callable[[SearchJumpTarget], tuple[float, float] | None] | None = None,
) -> tuple[float, float] | None:
    if target.kind in {"jpl_small_body", "jpl_body"}:
        if (
            target.horizons_epoch_utc is not None
            and target.horizons_position_km is not None
            and target.horizons_velocity_km_s is not None
        ):
            altaz = project_jpl_target_altaz_from_state_vector(
                target,
                observer_lat=float(observer_lat),
                observer_lon=float(observer_lon),
                observer_height_m=float(observer_height_m),
                time_obj=target_time_utc or datetime.now(timezone.utc),
            )
            if altaz is not None:
                return float(altaz[0]), float(altaz[1]) % 360.0
        return None
    if target.kind == "satellite":
        if target.alt_deg is not None and target.az_deg is not None:
            return float(target.alt_deg), float(target.az_deg) % 360.0
        if satellite_altaz_resolver is not None:
            altaz = satellite_altaz_resolver(target)
            if altaz is not None:
                return float(altaz[0]), float(altaz[1]) % 360.0
        return None
    if target.kind == "place":
        if target.latitude_deg is None or target.longitude_deg is None:
            return None
        projection = project_place_targets_to_altaz(
            observer_latitude_deg=float(observer_lat),
            observer_longitude_deg=float(observer_lon),
            observer_height_m=float(observer_height_m),
            target_latitude_deg=[float(target.latitude_deg)],
            target_longitude_deg=[float(target.longitude_deg)],
            target_height_m=[0.0],
        )[0]
        return float(projection.alt_deg), float(projection.az_deg) % 360.0
    if target_time_utc is None:
        target_time_utc = datetime.now(timezone.utc)
    alt, az = radec_to_altaz(
        float(target.ra_hours),
        float(target.dec_deg),
        float(observer_lat),
        float(observer_lon),
        float(observer_height_m),
        target_time_utc,
    )
    return float(alt), float(az) % 360.0
