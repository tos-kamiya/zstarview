from __future__ import annotations

import logging
import threading

import pytest

from zstarview.cli import export_image_layers as layers
from zstarview.water_overlay import OverpassFetchError


def _await_water(error: Exception, *, allow_partial_data: bool) -> list[str]:
    done = threading.Event()
    done.set()
    thread = threading.Thread(target=lambda: None)
    thread.start()
    failures: list[str] = []
    result = layers._await_background_task_result(
        label="water",
        thread=thread,
        done=done,
        state={"error": error},
        deadline=None,
        layer_failures=failures,
        allow_partial_data=allow_partial_data,
        place="Jungfraujoch",
    )
    assert result is None
    return failures


def _error(detail: str = "The read operation timed out") -> OverpassFetchError:
    return OverpassFetchError(
        "timeout",
        endpoint="https://user:secret@example.org/api/interpreter?key=secret",
        bbox=(7.5, 46.25, 8.5, 46.75),
        detail=detail,
    )


def test_overpass_failure_stops_export_with_request_details(
    caplog: pytest.LogCaptureFixture,
) -> None:
    with caplog.at_level(logging.INFO), pytest.raises(SystemExit) as info:
        _await_water(_error(), allow_partial_data=False)

    assert info.value.code == 1
    assert [record.getMessage() for record in caplog.records] == [
        "Could not fetch data required for image export.\n"
        "  Place: Jungfraujoch\n"
        "  API URL: https://example.org/api/interpreter\n"
        "  Data type: Inland water polygons (OpenStreetMap)\n"
        "  Query area (S, W, N, E): 46.25000000, 7.50000000, 46.75000000, 8.50000000\n"
        "  Error: The read operation timed out\n"
        "Image export stopped."
    ]


def test_overpass_failure_hides_url_secrets_in_error_text() -> None:
    message = layers._format_overpass_failure(
        _error("failed\nhttps://user:secret@example.org/a?key=secret \u2019"),
        place=None,
    )

    assert "secret" not in message
    assert "  Error: failed https://example.org/a \\u2019\n" in message
    assert "Place:" not in message


def test_overpass_failure_with_partial_data_has_no_stop_message(
    caplog: pytest.LogCaptureFixture,
) -> None:
    with caplog.at_level(logging.INFO):
        assert _await_water(_error(), allow_partial_data=True) == ["water"]

    assert "Image export stopped." not in caplog.text


def test_other_water_failure_does_not_show_overpass_details(
    caplog: pytest.LogCaptureFixture,
) -> None:
    with caplog.at_level(logging.INFO), pytest.raises(SystemExit):
        _await_water(RuntimeError("mask is broken"), allow_partial_data=False)

    assert "mask is broken" in caplog.text
    assert "API URL" not in caplog.text
