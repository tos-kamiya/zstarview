from __future__ import annotations

import pytest

from zstarview.astro import MOON_RADIUS_KM, _angular_radius_rad
from zstarview.render import solar_system
from zstarview.types import PlanetBody, ScreenGeometry


def _moon(angular_radius_deg: float | None) -> PlanetBody:
    return PlanetBody(
        name="moon",
        alt=45.0,
        az=180.0,
        symbol="moon",
        is_visible=True,
        angular_radius_deg=angular_radius_deg,
    )


def _radius_px(angular_radius_deg: float | None, screen_radius: int) -> float:
    geometry = ScreenGeometry(center=(0, 0), radius=screen_radius)
    return solar_system._base_moon_radius_px(_moon(angular_radius_deg), geometry, 90.0)


def test_large_screen_shows_moon_distance_variation() -> None:
    assert _radius_px(0.245, 1800) == pytest.approx(4.9)
    assert _radius_px(0.28, 1800) == pytest.approx(5.6)


def test_small_screen_keeps_minimum_moon_radius() -> None:
    assert _radius_px(0.245, 500) == 2.5
    assert _radius_px(0.28, 500) == 2.5


def test_missing_apparent_size_uses_default_radius() -> None:
    assert _radius_px(None, 1800) == pytest.approx(5.0)


def test_calculate_planets_sets_moon_size_from_observer_distance(monkeypatch) -> None:
    from types import SimpleNamespace

    from astropy.time import Time

    from zstarview import astro

    distance_km = 360000.0

    class _Position:
        def at(self, _t):
            return self

        def observe(self, _target):
            return self

        def apparent(self):
            return self

        def altaz(self):
            return (
                SimpleNamespace(degrees=45.0),
                SimpleNamespace(degrees=180.0),
                SimpleNamespace(km=distance_km),
            )

        def __add__(self, _other):
            return self

    class _Ephemeris:
        def __getitem__(self, _key):
            return _Position()

    monkeypatch.setattr(astro, "planetary_magnitude", lambda _pos: 1.0)
    monkeypatch.setattr(astro, "calculate_moon_phase_angle", lambda *_a: 0.0)
    monkeypatch.setattr(astro, "calculate_lunar_eclipse_data", lambda *_a: None)
    monkeypatch.setattr(astro, "calculate_solar_eclipse_data", lambda *_a: None)

    bodies = astro.calculate_planets(
        35.0, 139.0, 0.0, Time("2026-12-24T00:00:00"), (45.0, 180.0), _Ephemeris()
    )
    sizes = {body.name: body.angular_radius_deg for body in bodies}

    expected = _angular_radius_rad(MOON_RADIUS_KM, distance_km) * 180.0 / 3.141592653589793
    assert sizes.pop("moon") == pytest.approx(expected)
    assert set(sizes.values()) == {None}
