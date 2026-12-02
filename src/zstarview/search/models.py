from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime
from enum import Enum
from typing import Literal


class SearchViewCenterMode(Enum):
    """How a jump to a search result chooses the view center."""

    TARGET = "target"
    """Point the view at the target."""
    CLI_AXES = "cli_axes"
    """Keep the axes given with -A/-Z and point the others at the target."""
    CURRENT = "current"
    """Keep the current view center."""


class SearchServiceError(RuntimeError):
    """An online search service could not be used, so the result is unknown."""


@dataclass(frozen=True)
class SearchJumpTarget:
    label: str
    kind: str
    sort_key: tuple[float, str]
    ra_hours: float = 0.0
    dec_deg: float = 0.0
    subtitle: str = ""
    object_key: str = ""
    latitude_deg: float | None = None
    longitude_deg: float | None = None
    command: str = ""
    alt_deg: float | None = None
    az_deg: float | None = None
    horizons_epoch_utc: datetime | None = None
    horizons_position_km: tuple[float, float, float] | None = None
    horizons_velocity_km_s: tuple[float, float, float] | None = None
    target_time_utc: datetime | None = None
    jpl_group: str = ""
    view_center_mode: SearchViewCenterMode = SearchViewCenterMode.TARGET


@dataclass(frozen=True)
class SearchRequest:
    """A search given on the command line or in the startup profile."""

    query: str
    kind: Literal["object", "place"] = "object"
    countrycode: str | None = None
    language: str = "en"


@dataclass(frozen=True)
class SearchResolution:
    query: str
    candidates: tuple[SearchJumpTarget, ...]
    selected_target: SearchJumpTarget | None = None
    status: str = ""
    online_search_skipped: bool = False
