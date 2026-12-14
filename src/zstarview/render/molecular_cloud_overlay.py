"""Runtime renderer for the temporary Gaia/AKARI diffuse sky layer."""

from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import astropy.units as u
import numpy as np
from PIL import Image
from astropy.coordinates import EarthLocation, Galactic, SkyCoord
from astropy.time import Time
from PySide6.QtCore import Qt

from ..astro import build_icrs_to_altaz_matrix
from ..paths import CACHE_PATH
from ..types import ScreenGeometry, ViewProjection
from .molecular_cloud_constants import (
    MOLECULAR_CLOUD_GAMMA,
    MOLECULAR_CLOUD_RENDER_SCALE,
    MOLECULAR_CLOUD_VALUE_KNEE,
)
from .qt_image import np_rgba_to_qimage, qimage_to_np_rgba
from .sky_disc import _inverse_project_disc, _smoothstep

AKARI_MOLECULAR_CLOUD_CACHE = (
    Path(CACHE_PATH)
    / "molecular-cloud"
    / "akari-far-infrared-all-sky"
    / "release-1"
    / "schema-1"
    / "akari-galactic-display.npz"
)
GAIA_MOLECULAR_CLOUD_CACHE = (
    Path(__file__).resolve().parents[1]
    / "data"
    / "gaia-dr4"
    / "gaia-dr4-colour-2048x1024.png"
)
DEFAULT_MOLECULAR_CLOUD_SOURCE = "gaia"


def molecular_cloud_cache_path(source: str) -> Path:
    """Return the display asset path for an explicit diffuse-sky source."""
    normalized = str(source).strip().lower()
    if normalized not in {"akari", "gaia"}:
        raise ValueError(f"unsupported diffuse sky source: {source!r}")
    return (
        GAIA_MOLECULAR_CLOUD_CACHE
        if normalized == "gaia"
        else AKARI_MOLECULAR_CLOUD_CACHE
    )
MOLECULAR_CLOUD_MAX_SUN_ALT_DEG = -4.0
MOLECULAR_CLOUD_FULL_SUN_ALT_DEG = -12.0
# Backward-compatible name for callers that refer to the renderer default.
# Gaia's integrated optical map is visually subtler than the AKARI infrared
# layer, so the temporary substitution uses a stronger default opacity.
MOLECULAR_CLOUD_OPACITY = 0.15
# Available values: "akari", "akari-four-band", "akari-two-band",
# "akari-two-band-color-adjusted", "jwst", and "creative-hubble".
MOLECULAR_CLOUD_PALETTE = "akari-two-band-color-adjusted"
_AKARI_TWO_BAND_COLOR_SCALE = np.array((0.7, 0.8, 1.0), dtype=np.float32)
_JWST_BLUE = (0.25, 0.35, 1.00)
_JWST_GREEN = (0.65, 0.75, 0.20)
_JWST_RED = (1.00, 0.30, 0.10)

_ICRS_BASIS = SkyCoord(
    ra=np.array([0.0, 90.0, 0.0]) * u.deg,
    dec=np.array([0.0, 0.0, 90.0]) * u.deg,
    frame="icrs",
)
_ICRS_TO_GALACTIC = _ICRS_BASIS.transform_to(Galactic).cartesian.xyz.to_value(u.one)


def is_molecular_cloud_cache_available(
    source: str = DEFAULT_MOLECULAR_CLOUD_SOURCE,
) -> bool:
    return molecular_cloud_cache_path(source).is_file()


def _apply_molecular_cloud_value_knee(rgb: np.ndarray) -> np.ndarray:
    """Compress HSV value and restore the result to the full display range."""
    clipped = np.clip(rgb, 0.0, 1.0)
    value = np.max(clipped, axis=1, keepdims=True)
    mapped_value = value / (1.0 + MOLECULAR_CLOUD_VALUE_KNEE * value)
    scale = np.divide(mapped_value, value, out=np.zeros_like(value), where=value > 0.0)
    return clipped * scale


def _apply_creative_hubble_mapping(rgb: np.ndarray) -> np.ndarray:
    """Apply the article's creative Hubble-style channel mixing formula."""
    red, _green, blue = np.moveaxis(np.clip(rgb, 0.0, 1.0), 1, 0)
    return np.column_stack((red, 0.5 * red + 0.5 * blue, blue))


def _apply_akari_four_band_mapping(
    bands: dict[int, np.ndarray],
    fallback: np.ndarray,
) -> np.ndarray:
    """Map 65/90/140/160 um into blue/green/red display channels."""
    blue = bands.get(65, fallback)
    green = bands.get(90, fallback)
    red_140 = bands.get(140, fallback)
    red_160 = bands.get(160, red_140)
    red = 0.5 * red_140 + 0.5 * red_160
    return np.column_stack((red, green, blue))


def _apply_akari_two_band_mapping(
    bands: dict[int, np.ndarray],
    fallback: np.ndarray,
) -> np.ndarray:
    """Map 90/140 um into blue/red with a blended green channel."""
    blue = bands.get(90, fallback)
    red = bands.get(140, fallback)
    green = 0.5 * red + 0.5 * blue
    return np.column_stack((red, green, blue))


@lru_cache(maxsize=1)
def _load_display_asset(path: str, mtime_ns: int) -> tuple[np.ndarray, tuple[int, ...]] | None:
    del mtime_ns
    try:
        if path.lower().endswith(".png"):
            with Image.open(path) as image:
                data = np.asarray(image.convert("RGB"), dtype=np.float32) / 255.0
            return data, ()
        with np.load(path) as archive:
            data = np.asarray(archive["data"], dtype=np.float32) / 65535.0
            bands = tuple(int(value) for value in np.asarray(archive["bands"]).tolist())
    except (FileNotFoundError, OSError, KeyError, ValueError):
        return None
    if data.ndim != 3 or data.shape[0] != len(bands):
        return None
    return data, bands


def load_diffuse_sky_asset(source: str) -> tuple[np.ndarray, tuple[int, ...]] | None:
    """Load and cache the display asset for the selected diffuse-sky source."""
    cache_path = molecular_cloud_cache_path(source)
    if not cache_path.is_file():
        return None
    try:
        stat = cache_path.stat()
    except OSError:
        return None
    return _load_display_asset(str(cache_path), int(stat.st_mtime_ns))


def sample_diffuse_sky_rgb_from_matrix(
    data: np.ndarray,
    bands: tuple[int, ...],
    *,
    altaz_vectors: np.ndarray,
    icrs_to_altaz: np.ndarray,
) -> np.ndarray:
    """Sample raw diffuse-sky RGB values from precomputed alt/az vectors and rotation matrix."""
    icrs_vectors = altaz_vectors @ icrs_to_altaz
    galactic_vectors = icrs_vectors @ _ICRS_TO_GALACTIC.T
    gal_lon = np.degrees(np.arctan2(galactic_vectors[:, 1], galactic_vectors[:, 0])) % 360.0
    gal_lat = np.degrees(np.arcsin(np.clip(galactic_vectors[:, 2], -1.0, 1.0)))
    if not bands:
        height, width = data.shape[:2]
        # The Gaia texture is centred on Galactic longitude 0 and longitude
        # increases to the left, as in the ESA all-sky map.
        x = np.floor(((180.0 - gal_lon) % 360.0) / 360.0 * width).astype(np.int64)
        y = np.clip(
            np.rint((90.0 - gal_lat) / 180.0 * (height - 1)), 0, height - 1
        ).astype(np.int64)
        return data[y, x]

    width = data.shape[2]
    height = data.shape[1]
    x = np.floor(gal_lon / 360.0 * width).astype(np.int64) % width
    y = np.clip(np.rint((90.0 - gal_lat) / 180.0 * (height - 1)), 0, height - 1).astype(np.int64)

    channels = {band: data[index, y, x] for index, band in enumerate(bands)}
    red = channels.get(160, np.zeros_like(gal_lon, dtype=np.float32))
    green = channels.get(140, red)
    blue = channels.get(90, green)
    if MOLECULAR_CLOUD_PALETTE == "akari-four-band":
        result = _apply_akari_four_band_mapping(channels, np.zeros_like(gal_lon, dtype=np.float32))
    elif MOLECULAR_CLOUD_PALETTE == "akari-two-band":
        result = _apply_akari_two_band_mapping(channels, np.zeros_like(gal_lon, dtype=np.float32))
    elif MOLECULAR_CLOUD_PALETTE == "akari-two-band-color-adjusted":
        result = _apply_akari_two_band_mapping(channels, np.zeros_like(gal_lon, dtype=np.float32))
    elif MOLECULAR_CLOUD_PALETTE == "creative-hubble":
        result = _apply_creative_hubble_mapping(
            np.column_stack((red, green, blue))
        )
    elif MOLECULAR_CLOUD_PALETTE == "jwst":
        result = np.column_stack(
            (
                _JWST_BLUE[0] * blue + _JWST_GREEN[0] * green + _JWST_RED[0] * red,
                _JWST_BLUE[1] * blue + _JWST_GREEN[1] * green + _JWST_RED[1] * red,
                _JWST_BLUE[2] * blue + _JWST_GREEN[2] * green + _JWST_RED[2] * red,
            )
        )
    else:
        result = np.column_stack((red, green, blue))
    return result


def apply_diffuse_sky_tone_mapping(
    rgb: np.ndarray,
    bands: tuple[int, ...],
) -> np.ndarray:
    """Apply gamma, value knee, and AKARI palette scale to sampled diffuse-sky RGB."""
    mapped = np.power(
        np.clip(rgb, 0.0, 1.0),
        1.0 if not bands else MOLECULAR_CLOUD_GAMMA,
    )
    mapped = _apply_molecular_cloud_value_knee(mapped)
    if bands and MOLECULAR_CLOUD_PALETTE == "akari-two-band-color-adjusted":
        mapped = mapped * _AKARI_TWO_BAND_COLOR_SCALE
    return mapped


def _sample_galactic_asset(
    data: np.ndarray,
    bands: tuple[int, ...],
    *,
    alt_deg: np.ndarray,
    az_deg: np.ndarray,
    time_obj: Time,
    observer_lat_deg: float,
    observer_lon_deg: float,
) -> np.ndarray:
    location = EarthLocation(
        lat=float(observer_lat_deg) * u.deg,
        lon=float(observer_lon_deg) * u.deg,
    )
    alt_rad = np.radians(alt_deg)
    az_rad = np.radians(az_deg)
    altaz_vectors = np.column_stack(
        (
            np.cos(alt_rad) * np.cos(az_rad),
            np.cos(alt_rad) * np.sin(az_rad),
            np.sin(alt_rad),
        )
    )
    icrs_to_altaz = build_icrs_to_altaz_matrix(time_obj, location)
    return sample_diffuse_sky_rgb_from_matrix(
        data,
        bands,
        altaz_vectors=altaz_vectors,
        icrs_to_altaz=icrs_to_altaz,
    )


def _upscale_molecular_cloud_overlay(
    overlay: np.ndarray,
    *,
    width: int,
    height: int,
) -> np.ndarray:
    """Smoothly upscale the reduced overlay to the final compositor size."""
    target_width = max(1, int(width))
    target_height = max(1, int(height))
    if overlay.shape[:2] == (target_height, target_width):
        return overlay
    image = np_rgba_to_qimage(overlay)
    scaled = image.scaled(
        target_width,
        target_height,
        Qt.AspectRatioMode.IgnoreAspectRatio,
        Qt.TransformationMode.SmoothTransformation,
    )
    return qimage_to_np_rgba(scaled)


def render_molecular_cloud_overlay(
    *,
    width: int,
    height: int,
    geometry: ScreenGeometry,
    projection: ViewProjection,
    sun_alt_deg: float | None,
    time_obj: Time | None,
    observer_lat_deg: float | None,
    observer_lon_deg: float | None,
    source: str = DEFAULT_MOLECULAR_CLOUD_SOURCE,
    opacity: float = MOLECULAR_CLOUD_OPACITY,
) -> np.ndarray | None:
    """Return an additive RGB overlay sampled from the selected asset."""
    full_width = max(1, int(width))
    full_height = max(1, int(height))
    cache_path = molecular_cloud_cache_path(source)
    if (
        float(opacity) <= 0.0
        or not cache_path.is_file()
        or sun_alt_deg is None
        or time_obj is None
        or observer_lat_deg is None
        or observer_lon_deg is None
        or float(sun_alt_deg) > MOLECULAR_CLOUD_MAX_SUN_ALT_DEG
    ):
        return None
    try:
        stat = cache_path.stat()
    except OSError:
        return None
    asset = _load_display_asset(str(cache_path), int(stat.st_mtime_ns))
    if asset is None:
        return None
    data, bands = asset
    render_scale = max(0.01, min(1.0, float(MOLECULAR_CLOUD_RENDER_SCALE)))
    render_width = max(2, int(np.ceil(full_width * render_scale)))
    render_height = max(2, int(np.ceil(full_height * render_scale)))
    render_geometry = ScreenGeometry(
        center=(
            int(round(float(geometry.center[0]) * render_scale)),
            int(round(float(geometry.center[1]) * render_scale)),
        ),
        radius=max(1, int(np.ceil(float(geometry.radius) * render_scale))),
    )
    alt, az, inside = _inverse_project_disc(
        render_width,
        render_height,
        render_geometry,
        projection,
    )
    overlay = np.zeros((render_height, render_width, 4), dtype=np.uint8)
    if alt.size == 0:
        return np.zeros((full_height, full_width, 4), dtype=np.uint8)
    rgb = _sample_galactic_asset(
        data,
        bands,
        alt_deg=alt,
        az_deg=az,
        time_obj=time_obj,
        observer_lat_deg=float(observer_lat_deg),
        observer_lon_deg=float(observer_lon_deg),
    )
    rgb = apply_diffuse_sky_tone_mapping(rgb, bands)
    night_amount = 1.0 - _smoothstep(
        MOLECULAR_CLOUD_FULL_SUN_ALT_DEG,
        MOLECULAR_CLOUD_MAX_SUN_ALT_DEG,
        float(sun_alt_deg),
    )
    alpha = float(np.clip(opacity, 0.0, 1.0)) * night_amount
    overlay[..., :3][inside] = np.clip(np.round(rgb * alpha * 255.0), 0, 255).astype(np.uint8)
    overlay[..., 3][inside] = 255
    overlay = _upscale_molecular_cloud_overlay(
        overlay,
        width=full_width,
        height=full_height,
    )
    return overlay
