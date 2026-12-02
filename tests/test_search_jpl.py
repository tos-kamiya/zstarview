from __future__ import annotations

from datetime import datetime, timezone
from urllib.error import URLError

import pytest

from zstarview.search.jpl import search_jpl_targets
from zstarview.search.models import SearchServiceError

_TIME = datetime(2026, 12, 2, 0, 0, tzinfo=timezone.utc)


def _lookup(results_by_group: dict[str, object]):
    def lookup(_query: str, *, group: str, **_kwargs) -> dict[str, object]:
        result = results_by_group[group]
        if isinstance(result, Exception):
            raise result
        return {"result": result}

    return lookup


def test_search_jpl_targets_raises_when_every_lookup_fails() -> None:
    error = URLError("timed out")
    with pytest.raises(SearchServiceError, match="JPL Horizons lookup failed"):
        search_jpl_targets(
            "Ceres",
            target_time_utc=_TIME,
            lookup_fetch=_lookup({"sct": error, "mb": error, "sb": error}),
        )


def test_search_jpl_targets_raises_when_a_failed_lookup_leaves_no_results() -> None:
    with pytest.raises(SearchServiceError):
        search_jpl_targets(
            "Ceres",
            target_time_utc=_TIME,
            lookup_fetch=_lookup({"sct": [], "mb": [], "sb": URLError("timed out")}),
        )


def test_search_jpl_targets_keeps_results_when_another_lookup_fails() -> None:
    targets = search_jpl_targets(
        "Ceres",
        target_time_utc=_TIME,
        lookup_fetch=_lookup(
            {
                "sct": URLError("timed out"),
                "mb": [],
                "sb": [{"name": "1 Ceres", "pdes": "1", "spkid": "20000001"}],
            }
        ),
    )

    assert [target.label for target in targets] == ["1 Ceres"]


def test_search_jpl_targets_returns_empty_when_lookups_find_nothing() -> None:
    assert (
        search_jpl_targets(
            "Nothing",
            target_time_utc=_TIME,
            lookup_fetch=_lookup({"sct": [], "mb": [], "sb": []}),
        )
        == []
    )
