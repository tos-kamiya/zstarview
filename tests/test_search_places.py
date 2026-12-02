from zstarview.location_resolver import PlaceSearchCandidate
from zstarview.search import places


def test_place_resolution_uses_filters_and_search_result_order(monkeypatch) -> None:
    candidates = (
        PlaceSearchCandidate("Low", "Low, Japan", 35.0, 139.0, "place", "town", 0.2),
        PlaceSearchCandidate("High", "High, Japan", 36.0, 140.0, "place", "town", 0.9),
    )
    calls = []

    def search(query, **kwargs):
        calls.append((query, kwargs))
        return candidates

    monkeypatch.setattr(places, "search_place_candidates", search)
    result = places.resolve_place_search("town", countrycode="jp", language="ja")
    assert calls == [("town", {"countrycode": "jp", "language": "ja"})]
    assert [target.label for target in result.candidates] == ["High", "Low"]
    assert result.selected_target is None
    assert result.candidates[0].latitude_deg == 36.0
