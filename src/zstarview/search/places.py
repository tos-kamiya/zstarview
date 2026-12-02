"""Resolve place-search targets for the GUI and command-line tools."""

from collections.abc import Iterable

from ..location_resolver import PlaceSearchCandidate, search_place_candidates
from .models import SearchJumpTarget, SearchResolution


def build_place_search_jump_targets(candidates: Iterable[PlaceSearchCandidate]) -> list[SearchJumpTarget]:
    targets: list[SearchJumpTarget] = []
    for candidate in candidates:
        subtitle_parts = ["Place"]
        category = candidate.category.strip()
        type_name = candidate.type_name.strip()
        if category and category != "unknown":
            subtitle_parts.append(category)
        if type_name and type_name != "unknown":
            subtitle_parts.append(type_name)
        if candidate.cache_fetched_at_utc is not None:
            retrieved = candidate.cache_fetched_at_utc.astimezone().strftime(
                "%Y-%m-%d %H:%M:%S %Z"
            )
            subtitle_parts.append(f"offline cache retrieved {retrieved}")
        targets.append(
            SearchJumpTarget(
                label=candidate.name,
                kind="place",
                sort_key=(-candidate.importance, candidate.name.casefold()),
                subtitle=" / ".join(subtitle_parts),
                object_key=candidate.display_name,
                latitude_deg=candidate.latitude_deg,
                longitude_deg=candidate.longitude_deg,
            )
        )
    targets.sort(key=lambda target: target.sort_key)
    return targets


def search_place_jump_targets(
    query: str, countrycode: str | None = None, language: str = "en"
) -> list[SearchJumpTarget]:
    return build_place_search_jump_targets(
        search_place_candidates(query, countrycode=countrycode, language=language)
    )


def resolve_place_search(
    query: str, *, countrycode: str | None = None, language: str = "en"
) -> SearchResolution:
    candidates = tuple(search_place_jump_targets(query, countrycode, language))
    return SearchResolution(
        query=query,
        candidates=candidates,
        selected_target=candidates[0] if len(candidates) == 1 else None,
    )
