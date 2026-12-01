"""Shared source metadata and projection identity for dynamic overlays."""

from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime
from typing import Generic, TypeVar

_T = TypeVar("_T", covariant=True)


@dataclass(frozen=True, eq=False)
class OverlaySource(Generic[_T]):
    """One acquired source revision, independent of any rendered image."""

    data: _T
    observed_at_utc: datetime | None
    refreshed_at_utc: datetime | None


@dataclass(frozen=True)
class OverlayProjectionKey:
    """Source revision and the layer-specific inputs that produced an image."""

    source_revision: object
    display_inputs: tuple[object, ...]
