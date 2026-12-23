from __future__ import annotations

from types import SimpleNamespace

import numpy as np

from zstarview.data.urban_outline_common import (
    make_local_transformer,
    project_ring_xy,
    project_rings_xy,
)


def test_batched_ring_projection_matches_single_rings_with_one_transform() -> None:
    transformer = make_local_transformer(
        SimpleNamespace(latitude_deg=35.47, longitude_deg=133.05)
    )
    rings = [
        ((133.05, 35.47), (133.051, 35.47), (133.051, 35.471), (133.05, 35.47)),
        (),
        ((133.06, 35.48), (133.061, 35.481)),
    ]
    calls: list[int] = []

    class _CountingTransformer:
        def transform(self, lon, lat):
            calls.append(len(lon))
            return transformer.transform(lon, lat)

    batched = project_rings_xy(rings, _CountingTransformer())  # type: ignore[arg-type]

    assert calls == [6]
    assert [ring.shape for ring in batched] == [(4, 2), (0, 2), (2, 2)]
    for ring, ring_xy in zip(rings, batched):
        if ring:
            np.testing.assert_array_equal(ring_xy, project_ring_xy(ring, transformer))


def test_batched_ring_projection_accepts_no_rings() -> None:
    assert project_rings_xy([], None) == []  # type: ignore[arg-type]
