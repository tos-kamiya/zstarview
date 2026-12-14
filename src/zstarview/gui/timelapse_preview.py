"""Pure-logic session state, fast star rotation, and planet trail interpolation for timelapse preview."""

from __future__ import annotations

import math
from collections import deque
from dataclasses import dataclass, replace
from datetime import timedelta

import astropy.time
import numpy as np

from ..astro import (
    StarCatalogArrays,
    build_icrs_to_altaz_matrix,
    is_in_fov,
)
from ..types import PlanetBody, StarsTable

# Astronomical & time-scale constants
SIDEREAL_DAY_SECONDS = 86164.0905
SIDEREAL_ANGULAR_SPEED_RAD_PER_S = math.tau / SIDEREAL_DAY_SECONDS
SECONDS_PER_MINUTE = 60.0
SECONDS_PER_HOUR = 3600.0
SECONDS_PER_DAY = 24.0 * SECONDS_PER_HOUR

# Default timelapse preview configuration values (centralized to avoid magic numbers)
DEFAULT_TIMELAPSE_TIME_SCALE = 500.0
DEFAULT_TIMELAPSE_TRAIL_WINDOW_SECONDS = SECONDS_PER_DAY
DEFAULT_TIMELAPSE_STAR_BODY_VMAG_LIMIT = 6.0
DEFAULT_TIMELAPSE_STAR_TRAIL_VMAG_LIMIT = 4.0
DEFAULT_TIMELAPSE_STAR_UNDERLAY_VMAG_LIMIT = 4.0
DEFAULT_TIMELAPSE_TICK_INTERVAL_MS = 33
DEFAULT_TIMELAPSE_STAR_SAMPLE_STEP_SECONDS = 20.0 * SECONDS_PER_MINUTE
DEFAULT_TIMELAPSE_PLANET_SAMPLE_STEP_SECONDS = 15.0 * SECONDS_PER_MINUTE
DEFAULT_TIMELAPSE_PLANET_PREFETCH_HORIZON_SECONDS = 2.0 * SECONDS_PER_HOUR
DEFAULT_TIMELAPSE_PLANET_PREFETCH_REFILL_SECONDS = 1.0 * SECONDS_PER_HOUR

# Adaptive background / foreground rendering defaults
DEFAULT_TIMELAPSE_SKY_DISC_MAX_DIM_PX = 24
DEFAULT_TIMELAPSE_SKY_DISC_MIN_DIM_PX = 16
DEFAULT_TIMELAPSE_SKY_DISC_SUN_ALT_STEP_DEG = 1.5
DEFAULT_TIMELAPSE_SKY_DISC_SUN_AZ_STEP_DEG = 3.0
DEFAULT_TIMELAPSE_SKY_DISC_DEEP_NIGHT_SUN_ALT_DEG = -18.0
DEFAULT_TIMELAPSE_SKY_DISC_BUDGET_MS = 40.0
DEFAULT_TIMELAPSE_SKY_DISC_SLOW_STRIKES_LIMIT = 2

DEFAULT_TIMELAPSE_DIFFUSE_SKY_MAX_DIM_PX = 160
DEFAULT_TIMELAPSE_DIFFUSE_SKY_MIN_DIM_PX = 48

DEFAULT_TIMELAPSE_GROUND_SUN_ALT_STEP_DEG = 1.0
DEFAULT_TIMELAPSE_GROUND_ACTIVITY_STEP = 0.05
DEFAULT_TIMELAPSE_GROUND_BUDGET_MS = 22.0
DEFAULT_TIMELAPSE_GROUND_SLOW_STRIKES_LIMIT = 2

# Trail visual defaults
DEFAULT_TIMELAPSE_TRAIL_GRADIENT_EXPONENT = 1.6
DEFAULT_TIMELAPSE_TRAIL_MIN_ALPHA_FACTOR = 0.08
DEFAULT_TIMELAPSE_TRAIL_GRADIENT_BUCKETS = 8
DEFAULT_TIMELAPSE_STAR_TRAIL_BASE_ALPHA = 0.72
DEFAULT_TIMELAPSE_STAR_TRAIL_MIN_BRIGHTNESS_FACTOR = 0.28
DEFAULT_TIMELAPSE_STAR_TRAIL_BRIGHT_VMAG_SPLIT = 2.0
DEFAULT_TIMELAPSE_STAR_TRAIL_MIN_WIDTH_PX = 1.0
DEFAULT_TIMELAPSE_STAR_TRAIL_MAX_WIDTH_PX = 2.0
DEFAULT_TIMELAPSE_STAR_TRAIL_CACHE_STEP_SECONDS = 120.0
DEFAULT_TIMELAPSE_PLANET_TRAIL_BASE_ALPHA = 0.90
DEFAULT_TIMELAPSE_PLANET_TRAIL_WIDTH_PX = 2.0
DEFAULT_TIMELAPSE_SUN_MOON_TRAIL_WIDTH_PX = 2.6
DEFAULT_TIMELAPSE_MAX_SCREEN_JUMP_RADIUS_RATIO = 0.35

_UNIT_VECTOR_NORM_EPSILON = 1.0e-12


@dataclass(frozen=True)
class TimelapsePreviewConfig:
    """Centralized configuration for timelapse preview behavior and budgets."""

    time_scale: float = DEFAULT_TIMELAPSE_TIME_SCALE
    trail_window_seconds: float = DEFAULT_TIMELAPSE_TRAIL_WINDOW_SECONDS
    star_body_vmag_limit: float = DEFAULT_TIMELAPSE_STAR_BODY_VMAG_LIMIT
    star_trail_vmag_limit: float = DEFAULT_TIMELAPSE_STAR_TRAIL_VMAG_LIMIT
    star_underlay_vmag_limit: float = DEFAULT_TIMELAPSE_STAR_UNDERLAY_VMAG_LIMIT
    tick_interval_ms: int = DEFAULT_TIMELAPSE_TICK_INTERVAL_MS
    star_sample_step_seconds: float = DEFAULT_TIMELAPSE_STAR_SAMPLE_STEP_SECONDS
    planet_sample_step_seconds: float = DEFAULT_TIMELAPSE_PLANET_SAMPLE_STEP_SECONDS
    planet_prefetch_horizon_seconds: float = (
        DEFAULT_TIMELAPSE_PLANET_PREFETCH_HORIZON_SECONDS
    )
    planet_prefetch_refill_seconds: float = (
        DEFAULT_TIMELAPSE_PLANET_PREFETCH_REFILL_SECONDS
    )
    sky_disc_max_dim_px: int = DEFAULT_TIMELAPSE_SKY_DISC_MAX_DIM_PX
    sky_disc_min_dim_px: int = DEFAULT_TIMELAPSE_SKY_DISC_MIN_DIM_PX
    sky_disc_sun_alt_step_deg: float = DEFAULT_TIMELAPSE_SKY_DISC_SUN_ALT_STEP_DEG
    sky_disc_sun_az_step_deg: float = DEFAULT_TIMELAPSE_SKY_DISC_SUN_AZ_STEP_DEG
    sky_disc_deep_night_sun_alt_deg: float = (
        DEFAULT_TIMELAPSE_SKY_DISC_DEEP_NIGHT_SUN_ALT_DEG
    )
    sky_disc_budget_ms: float = DEFAULT_TIMELAPSE_SKY_DISC_BUDGET_MS
    sky_disc_slow_strikes_limit: int = DEFAULT_TIMELAPSE_SKY_DISC_SLOW_STRIKES_LIMIT
    diffuse_sky_max_dim_px: int = DEFAULT_TIMELAPSE_DIFFUSE_SKY_MAX_DIM_PX
    diffuse_sky_min_dim_px: int = DEFAULT_TIMELAPSE_DIFFUSE_SKY_MIN_DIM_PX
    ground_sun_alt_step_deg: float = DEFAULT_TIMELAPSE_GROUND_SUN_ALT_STEP_DEG
    ground_activity_step: float = DEFAULT_TIMELAPSE_GROUND_ACTIVITY_STEP
    ground_budget_ms: float = DEFAULT_TIMELAPSE_GROUND_BUDGET_MS
    ground_slow_strikes_limit: int = DEFAULT_TIMELAPSE_GROUND_SLOW_STRIKES_LIMIT
    trail_gradient_exponent: float = DEFAULT_TIMELAPSE_TRAIL_GRADIENT_EXPONENT
    trail_min_alpha_factor: float = DEFAULT_TIMELAPSE_TRAIL_MIN_ALPHA_FACTOR
    trail_gradient_buckets: int = DEFAULT_TIMELAPSE_TRAIL_GRADIENT_BUCKETS
    star_trail_base_alpha: float = DEFAULT_TIMELAPSE_STAR_TRAIL_BASE_ALPHA
    star_trail_min_brightness_factor: float = (
        DEFAULT_TIMELAPSE_STAR_TRAIL_MIN_BRIGHTNESS_FACTOR
    )
    star_trail_bright_vmag_split: float = (
        DEFAULT_TIMELAPSE_STAR_TRAIL_BRIGHT_VMAG_SPLIT
    )
    star_trail_min_width_px: float = DEFAULT_TIMELAPSE_STAR_TRAIL_MIN_WIDTH_PX
    star_trail_max_width_px: float = DEFAULT_TIMELAPSE_STAR_TRAIL_MAX_WIDTH_PX
    star_trail_cache_step_seconds: float = (
        DEFAULT_TIMELAPSE_STAR_TRAIL_CACHE_STEP_SECONDS
    )
    planet_trail_base_alpha: float = DEFAULT_TIMELAPSE_PLANET_TRAIL_BASE_ALPHA
    planet_trail_width_px: float = DEFAULT_TIMELAPSE_PLANET_TRAIL_WIDTH_PX
    sun_moon_trail_width_px: float = DEFAULT_TIMELAPSE_SUN_MOON_TRAIL_WIDTH_PX
    max_screen_jump_radius_ratio: float = DEFAULT_TIMELAPSE_MAX_SCREEN_JUMP_RADIUS_RATIO


DEFAULT_TIMELAPSE_CONFIG = TimelapsePreviewConfig()


@dataclass(frozen=True)
class StarTrailSample:
    """One timestamped snapshot of bright-star Alt/Az coordinates."""

    elapsed_seconds: float
    alt_deg: np.ndarray
    az_deg: np.ndarray


@dataclass(frozen=True)
class PlanetTrailSample:
    """One timestamped snapshot of solar-system body states."""

    elapsed_seconds: float
    bodies_by_name: dict[str, PlanetBody]


def altaz_deg_to_neu_vector(alt_deg: float, az_deg: float) -> np.ndarray:
    """Convert (alt_deg, az_deg) to a (north, east, up) unit vector."""
    alt_rad = math.radians(float(alt_deg))
    az_rad = math.radians(float(az_deg))
    cos_alt = math.cos(alt_rad)
    return np.array(
        [
            cos_alt * math.cos(az_rad),
            cos_alt * math.sin(az_rad),
            math.sin(alt_rad),
        ],
        dtype=np.float64,
    )


def neu_vector_to_altaz_deg(vec: np.ndarray) -> tuple[float, float]:
    """Convert a (north, east, up) vector to (alt_deg, az_deg)."""
    norm = float(np.linalg.norm(vec))
    if norm <= _UNIT_VECTOR_NORM_EPSILON:
        return 0.0, 0.0
    north = float(vec[0]) / norm
    east = float(vec[1]) / norm
    up = max(-1.0, min(1.0, float(vec[2]) / norm))
    alt_deg = math.degrees(math.asin(up))
    az_deg = math.degrees(math.atan2(east, north)) % 360.0
    return alt_deg, az_deg


def neu_vectors_to_altaz_deg(vectors: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Convert an (N, 3) array of (north, east, up) unit vectors to (alt_deg, az_deg)."""
    north = vectors[:, 0]
    east = vectors[:, 1]
    up = np.clip(vectors[:, 2], -1.0, 1.0)
    alt_deg = np.degrees(np.arcsin(up))
    az_deg = np.degrees(np.mod(np.arctan2(east, north), math.tau))
    return alt_deg, az_deg


def build_diurnal_rotation_matrix(
    lat_deg: float,
    delta_seconds: float,
) -> np.ndarray:
    """Return a 3x3 rotation matrix advancing (north, east, up) vectors by diurnal motion.

    In the (North, East, Up) coordinate frame used by ``astro.apply_icrs_to_altaz_matrix``,
    the north celestial pole direction is ``k = (cos(lat), 0, sin(lat))``.
    Applying the standard Rodrigues formula around ``k`` with angle
    ``+SIDEREAL_ANGULAR_SPEED_RAD_PER_S * delta_seconds`` rotates stars east-to-west
    accurately across both hemispheres.
    """
    theta = SIDEREAL_ANGULAR_SPEED_RAD_PER_S * float(delta_seconds)
    lat_rad = math.radians(float(lat_deg))
    kx = math.cos(lat_rad)
    ky = 0.0
    kz = math.sin(lat_rad)
    cos_t = math.cos(theta)
    sin_t = math.sin(theta)
    one_minus_cos = 1.0 - cos_t
    return np.array(
        [
            [
                cos_t + kx * kx * one_minus_cos,
                kx * ky * one_minus_cos - kz * sin_t,
                kx * kz * one_minus_cos + ky * sin_t,
            ],
            [
                ky * kx * one_minus_cos + kz * sin_t,
                cos_t + ky * ky * one_minus_cos,
                ky * kz * one_minus_cos - kx * sin_t,
            ],
            [
                kz * kx * one_minus_cos - ky * sin_t,
                kz * ky * one_minus_cos + kx * sin_t,
                cos_t + kz * kz * one_minus_cos,
            ],
        ],
        dtype=np.float64,
    )


def rotate_neu_vectors_diurnal(
    base_neu_vectors: np.ndarray,
    lat_deg: float,
    delta_seconds: float,
) -> np.ndarray:
    """Rotate an (N, 3) array of (north, east, up) vectors forward by ``delta_seconds``."""
    if base_neu_vectors.size == 0:
        return base_neu_vectors
    rot = build_diurnal_rotation_matrix(lat_deg, delta_seconds)
    return base_neu_vectors @ rot.T


def interpolate_planet_body(
    body_a: PlanetBody,
    body_b: PlanetBody,
    fraction: float,
    *,
    view_center: tuple[float, float],
    content_fov_deg: float,
) -> PlanetBody:
    """Interpolate a PlanetBody between two samples using 3D unit-vector slerp/nlerp."""
    t = max(0.0, min(1.0, float(fraction)))
    vec_a = altaz_deg_to_neu_vector(body_a.alt, body_a.az)
    vec_b = altaz_deg_to_neu_vector(body_b.alt, body_b.az)
    blended = (1.0 - t) * vec_a + t * vec_b
    alt_deg, az_deg = neu_vector_to_altaz_deg(blended)
    phase_angle = body_a.phase_angle
    if body_a.phase_angle is not None and body_b.phase_angle is not None:
        phase_angle = (1.0 - t) * float(body_a.phase_angle) + t * float(
            body_b.phase_angle
        )
    vmag = body_a.vmag
    if body_a.vmag is not None and body_b.vmag is not None:
        vmag = (1.0 - t) * float(body_a.vmag) + t * float(body_b.vmag)
    nearest = body_b if t >= 0.5 else body_a
    visible = is_in_fov(alt_deg, az_deg, view_center, fov_deg=content_fov_deg)
    return replace(
        nearest,
        alt=alt_deg,
        az=az_deg,
        is_visible=visible,
        vmag=vmag,
        phase_angle=phase_angle,
    )


def extrapolate_planet_body_diurnal(
    body: PlanetBody,
    *,
    lat_deg: float,
    delta_seconds: float,
    view_center: tuple[float, float],
    content_fov_deg: float,
) -> PlanetBody:
    """Fallback diurnal rotation when async ephemeris prefetch lags behind."""
    vec = altaz_deg_to_neu_vector(body.alt, body.az)
    rotated = build_diurnal_rotation_matrix(lat_deg, delta_seconds) @ vec
    alt_deg, az_deg = neu_vector_to_altaz_deg(rotated)
    visible = is_in_fov(alt_deg, az_deg, view_center, fov_deg=content_fov_deg)
    return replace(body, alt=alt_deg, az=az_deg, is_visible=visible)


def format_timelapse_elapsed(
    elapsed_seconds: float,
    *,
    time_scale: float = DEFAULT_TIMELAPSE_TIME_SCALE,
) -> str:
    """Format virtual elapsed time and scale as a compact ASCII HUD suffix."""
    clamped_seconds = max(0.0, float(elapsed_seconds))
    total_minutes = int(clamped_seconds // SECONDS_PER_MINUTE)
    days, rem_minutes = divmod(total_minutes, 24 * 60)
    hours, minutes = divmod(rem_minutes, 60)
    scale_label = (
        f"x{int(round(time_scale))}"
        if abs(time_scale - round(time_scale)) < 1.0e-6
        else f"x{time_scale:g}"
    )
    if days > 0:
        return f"+{days}d {hours:02d}h {minutes:02d}m ({scale_label})"
    return f"+{hours:02d}h {minutes:02d}m ({scale_label})"


class TimelapsePreviewSession:
    """State and pure-logic engine for one F-key hold timelapse preview."""

    def __init__(
        self,
        *,
        start_time: astropy.time.Time,
        start_monotonic_s: float,
        lat_deg: float,
        lon_deg: float,
        observer_height_m: float,
        base_icrs_to_altaz: np.ndarray,
        star_index: np.ndarray,
        base_star_neu: np.ndarray,
        star_vmag: np.ndarray,
        star_bv: np.ndarray,
        star_size_factor: np.ndarray,
        star_color_factor_base: np.ndarray,
        initial_planets: list[PlanetBody],
        config: TimelapsePreviewConfig = DEFAULT_TIMELAPSE_CONFIG,
    ) -> None:
        self.config = config
        self.start_time = start_time
        self.start_monotonic_s = float(start_monotonic_s)
        self.lat_deg = float(lat_deg)
        self.lon_deg = float(lon_deg)
        self.observer_height_m = float(observer_height_m)
        self.base_icrs_to_altaz = np.asarray(base_icrs_to_altaz, dtype=np.float64)

        self.star_index = np.asarray(star_index, dtype=np.int32)
        self.base_star_neu = np.asarray(base_star_neu, dtype=np.float64)
        self.star_vmag = np.asarray(star_vmag, dtype=np.float64)
        self.star_bv = np.asarray(star_bv, dtype=np.float64)
        self.star_size_factor = np.asarray(star_size_factor, dtype=np.float64)
        self.star_color_factor_base = np.asarray(
            star_color_factor_base, dtype=np.float64
        )

        # Subset of stars that draw motion trails (brighter stars only for clarity & speed)
        trail_mask = self.star_vmag <= float(config.star_trail_vmag_limit)
        self.trail_star_local_indices = np.nonzero(trail_mask)[0].astype(np.int32)
        self.trail_base_star_neu = self.base_star_neu[self.trail_star_local_indices]
        self.trail_star_vmag = self.star_vmag[self.trail_star_local_indices]
        self.trail_star_bv = self.star_bv[self.trail_star_local_indices]

        self.elapsed_virtual_seconds: float = 0.0
        self._star_samples: deque[StarTrailSample] = deque()
        self._planet_samples: deque[PlanetTrailSample] = deque()
        self._planet_order: tuple[str, ...] = tuple(
            body.name for body in initial_planets
        )
        self._planet_prefetch_in_flight: bool = False
        self._planet_prefetch_target_seconds: float = 0.0

        # Seed t=0 star body positions and trail samples
        alt0, az0 = (
            neu_vectors_to_altaz_deg(self.base_star_neu)
            if self.base_star_neu.size > 0
            else (np.array([], dtype=np.float64), np.array([], dtype=np.float64))
        )
        trail_alt0 = alt0[self.trail_star_local_indices]
        trail_az0 = az0[self.trail_star_local_indices]
        self._star_samples.append(
            StarTrailSample(
                elapsed_seconds=0.0, alt_deg=trail_alt0, az_deg=trail_az0
            )
        )
        self._planet_samples.append(
            PlanetTrailSample(
                elapsed_seconds=0.0,
                bodies_by_name={body.name: body for body in initial_planets},
            )
        )

        self._current_stars: StarsTable = self._build_stars_table(alt0, az0)

    @classmethod
    def start(
        cls,
        *,
        start_time: astropy.time.Time,
        start_monotonic_s: float,
        lat_deg: float,
        lon_deg: float,
        observer_height_m: float,
        star_catalog_np: StarCatalogArrays,
        initial_planets: list[PlanetBody],
        subset_indices: np.ndarray | None = None,
        base_icrs_to_altaz: np.ndarray | None = None,
        config: TimelapsePreviewConfig = DEFAULT_TIMELAPSE_CONFIG,
    ) -> "TimelapsePreviewSession":
        """Create a new timelapse session anchored at ``start_time``."""
        if base_icrs_to_altaz is None:
            from astropy import units as u
            from astropy.coordinates import EarthLocation

            location = EarthLocation(
                lat=float(lat_deg) * u.deg,
                lon=float(lon_deg) * u.deg,
                height=float(observer_height_m) * u.m,
            )
            base_matrix = build_icrs_to_altaz_matrix(start_time, location)
        else:
            base_matrix = np.asarray(base_icrs_to_altaz, dtype=np.float64)

        catalog_index = star_catalog_np["catalog_index"]
        unit_vectors = star_catalog_np["unit_vectors"]
        vmag = star_catalog_np["vmag"]
        bv = star_catalog_np["bv"]
        size_scale = star_catalog_np["size_scale"]
        color_base = star_catalog_np["color_base"]

        if subset_indices is not None:
            idx = np.asarray(subset_indices, dtype=np.int32)
            catalog_index = catalog_index[idx]
            unit_vectors = unit_vectors[idx]
            vmag = vmag[idx]
            bv = bv[idx]
            size_scale = size_scale[idx]
            color_base = color_base[idx]

        mag_mask = vmag <= float(config.star_body_vmag_limit)
        catalog_index = catalog_index[mag_mask]
        unit_vectors = unit_vectors[mag_mask]
        vmag = vmag[mag_mask]
        bv = bv[mag_mask]
        size_scale = size_scale[mag_mask]
        color_base = color_base[mag_mask]

        if unit_vectors.size > 0:
            base_star_neu = (base_matrix @ unit_vectors.T).T
        else:
            base_star_neu = np.zeros((0, 3), dtype=np.float64)

        return cls(
            start_time=start_time,
            start_monotonic_s=start_monotonic_s,
            lat_deg=lat_deg,
            lon_deg=lon_deg,
            observer_height_m=observer_height_m,
            base_icrs_to_altaz=base_matrix,
            star_index=catalog_index,
            base_star_neu=base_star_neu,
            star_vmag=vmag,
            star_bv=bv,
            star_size_factor=size_scale,
            star_color_factor_base=color_base,
            initial_planets=initial_planets,
            config=config,
        )

    def _build_stars_table(
        self, alt_deg: np.ndarray, az_deg: np.ndarray
    ) -> StarsTable:
        table: StarsTable = {
            "star_index": self.star_index,
            "alt": alt_deg,
            "az": az_deg,
            "vmag": self.star_vmag,
            "bv": self.star_bv,
            "size_factor": self.star_size_factor,
            "color_factor_base": self.star_color_factor_base,
        }
        return table

    def time_at_elapsed(self, elapsed_virtual_seconds: float) -> astropy.time.Time:
        """Return the Astropy Time at ``start_time + elapsed_virtual_seconds``."""
        dt = self.start_time.to_datetime() + timedelta(
            seconds=float(elapsed_virtual_seconds)
        )
        return astropy.time.Time(dt, scale=self.start_time.scale)

    @property
    def current_time(self) -> astropy.time.Time:
        return self.time_at_elapsed(self.elapsed_virtual_seconds)

    @property
    def trail_start_elapsed_seconds(self) -> float:
        return max(
            0.0,
            self.elapsed_virtual_seconds - float(self.config.trail_window_seconds),
        )

    @property
    def current_stars(self) -> StarsTable:
        return self._current_stars

    @property
    def current_trail_star_altaz(self) -> tuple[np.ndarray, np.ndarray]:
        idx = self.trail_star_local_indices
        return self._current_stars["alt"][idx], self._current_stars["az"][idx]

    @property
    def star_trail_samples(self) -> tuple[StarTrailSample, ...]:
        return tuple(self._star_samples)

    @property
    def planet_trail_samples(self) -> tuple[PlanetTrailSample, ...]:
        return tuple(self._planet_samples)

    @property
    def current_icrs_to_altaz(self) -> np.ndarray:
        """Return the current 3x3 ICRS -> (North, East, Up) rotation matrix."""
        rot = build_diurnal_rotation_matrix(self.lat_deg, self.elapsed_virtual_seconds)
        return rot @ self.base_icrs_to_altaz

    def advance_to_monotonic(self, now_monotonic_s: float) -> float:
        """Advance virtual time from a monotonic wall-clock timestamp."""
        real_elapsed = max(0.0, float(now_monotonic_s) - self.start_monotonic_s)
        return self.advance_to_elapsed(real_elapsed * float(self.config.time_scale))

    def advance_to_elapsed(self, elapsed_virtual_seconds: float) -> float:
        """Advance virtual time directly (monotonic non-decreasing)."""
        target = max(self.elapsed_virtual_seconds, float(elapsed_virtual_seconds))
        self.elapsed_virtual_seconds = target

        step = max(1.0, float(self.config.star_sample_step_seconds))
        last_sample_t = self._star_samples[-1].elapsed_seconds
        next_t = last_sample_t + step
        while next_t <= target:
            rotated = rotate_neu_vectors_diurnal(
                self.trail_base_star_neu, self.lat_deg, next_t
            )
            alt_deg, az_deg = (
                neu_vectors_to_altaz_deg(rotated)
                if rotated.size > 0
                else (np.array([], dtype=np.float64), np.array([], dtype=np.float64))
            )
            self._star_samples.append(
                StarTrailSample(
                    elapsed_seconds=next_t,
                    alt_deg=alt_deg,
                    az_deg=az_deg,
                )
            )
            next_t += step

        # Current exact star positions at t_now
        current_rotated = rotate_neu_vectors_diurnal(
            self.base_star_neu, self.lat_deg, target
        )
        cur_alt, cur_az = (
            neu_vectors_to_altaz_deg(current_rotated)
            if current_rotated.size > 0
            else (np.array([], dtype=np.float64), np.array([], dtype=np.float64))
        )
        self._current_stars = self._build_stars_table(cur_alt, cur_az)

        self._prune_expired_samples()
        return target

    def _prune_expired_samples(self) -> None:
        cutoff = self.trail_start_elapsed_seconds
        # Keep one sample at or before cutoff so the tail anchors cleanly at t_tail.
        while (
            len(self._star_samples) >= 2
            and self._star_samples[1].elapsed_seconds <= cutoff
        ):
            self._star_samples.popleft()
        while (
            len(self._planet_samples) >= 2
            and self._planet_samples[1].elapsed_seconds <= cutoff
        ):
            self._planet_samples.popleft()

    def build_star_trail_series(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Return (elapsed_times[M], alt_deg[M, K], az_deg[M, K]) for trail stars in the active window."""
        n_trail = self.trail_star_local_indices.size
        if n_trail == 0:
            empty_t = np.array([], dtype=np.float64)
            empty_2d = np.zeros((0, 0), dtype=np.float64)
            return empty_t, empty_2d, empty_2d

        cutoff = self.trail_start_elapsed_seconds
        now_t = self.elapsed_virtual_seconds
        times: list[float] = []
        alts: list[np.ndarray] = []
        azs: list[np.ndarray] = []

        # Exact tail start sample if window has started sliding past t=0
        if cutoff > 0.0:
            tail_rot = rotate_neu_vectors_diurnal(
                self.trail_base_star_neu, self.lat_deg, cutoff
            )
            t_alt, t_az = neu_vectors_to_altaz_deg(tail_rot)
            times.append(cutoff)
            alts.append(t_alt)
            azs.append(t_az)

        for sample in self._star_samples:
            if sample.elapsed_seconds < cutoff:
                continue
            if times and abs(sample.elapsed_seconds - times[-1]) < 1.0e-6:
                continue
            if sample.elapsed_seconds > now_t:
                break
            times.append(sample.elapsed_seconds)
            alts.append(sample.alt_deg)
            azs.append(sample.az_deg)

        cur_trail_alt, cur_trail_az = self.current_trail_star_altaz
        if not times or abs(now_t - times[-1]) > 1.0e-6:
            times.append(now_t)
            alts.append(cur_trail_alt)
            azs.append(cur_trail_az)

        return (
            np.asarray(times, dtype=np.float64),
            np.stack(alts, axis=0),
            np.stack(azs, axis=0),
        )

    # --- Planet sample prefetch & interpolation ---

    def next_planet_prefetch_times(self) -> list[float]:
        """Return elapsed_seconds offsets that should be prefetched next, or empty."""
        if self._planet_prefetch_in_flight:
            return []
        latest_t = self._planet_samples[-1].elapsed_seconds
        remaining = latest_t - self.elapsed_virtual_seconds
        if remaining >= float(self.config.planet_prefetch_refill_seconds):
            return []
        step = max(1.0, float(self.config.planet_sample_step_seconds))
        horizon = max(step, float(self.config.planet_prefetch_horizon_seconds))
        target_end = self.elapsed_virtual_seconds + horizon
        next_t = latest_t + step
        offsets: list[float] = []
        while next_t <= target_end + 1.0e-6:
            offsets.append(next_t)
            next_t += step
        if offsets:
            self._planet_prefetch_in_flight = True
            self._planet_prefetch_target_seconds = offsets[-1]
        return offsets

    def add_planet_samples(
        self,
        samples: list[tuple[float, list[PlanetBody]]],
    ) -> None:
        """Append newly calculated solar-system samples in ascending elapsed order."""
        self._planet_prefetch_in_flight = False
        if not samples:
            return
        last_t = self._planet_samples[-1].elapsed_seconds
        for elapsed_s, bodies in sorted(samples, key=lambda item: item[0]):
            if elapsed_s <= last_t + 1.0e-6:
                continue
            self._planet_samples.append(
                PlanetTrailSample(
                    elapsed_seconds=float(elapsed_s),
                    bodies_by_name={body.name: body for body in bodies},
                )
            )
            last_t = float(elapsed_s)
        self._prune_expired_samples()

    def mark_planet_prefetch_failed(self) -> None:
        """Release the in-flight flag so a later tick may retry safely."""
        self._planet_prefetch_in_flight = False

    def planets_at_elapsed(
        self,
        elapsed_seconds: float,
        *,
        view_center: tuple[float, float],
        content_fov_deg: float,
    ) -> list[PlanetBody]:
        """Return interpolated (or diurnally extrapolated) planet states at ``elapsed_seconds``."""
        target_t = max(0.0, float(elapsed_seconds))
        samples = self._planet_samples
        if not samples:
            return []

        if target_t <= samples[0].elapsed_seconds:
            return [
                replace(
                    body,
                    is_visible=is_in_fov(
                        body.alt, body.az, view_center, fov_deg=content_fov_deg
                    ),
                )
                for name in self._planet_order
                if (body := samples[0].bodies_by_name.get(name)) is not None
            ]

        if target_t >= samples[-1].elapsed_seconds:
            extra_s = target_t - samples[-1].elapsed_seconds
            return [
                extrapolate_planet_body_diurnal(
                    body,
                    lat_deg=self.lat_deg,
                    delta_seconds=extra_s,
                    view_center=view_center,
                    content_fov_deg=content_fov_deg,
                )
                for name in self._planet_order
                if (body := samples[-1].bodies_by_name.get(name)) is not None
            ]

        # Locate bracketing samples [s_a, s_b]
        sample_a = samples[0]
        sample_b = samples[-1]
        for idx in range(len(samples) - 1):
            if (
                samples[idx].elapsed_seconds
                <= target_t
                <= samples[idx + 1].elapsed_seconds
            ):
                sample_a = samples[idx]
                sample_b = samples[idx + 1]
                break

        span = sample_b.elapsed_seconds - sample_a.elapsed_seconds
        frac = (
            (target_t - sample_a.elapsed_seconds) / span if span > 1.0e-9 else 0.0
        )
        result: list[PlanetBody] = []
        for name in self._planet_order:
            body_a = sample_a.bodies_by_name.get(name)
            body_b = sample_b.bodies_by_name.get(name)
            if body_a is None and body_b is None:
                continue
            if body_a is None:
                assert body_b is not None
                result.append(body_b)
            elif body_b is None:
                result.append(body_a)
            else:
                result.append(
                    interpolate_planet_body(
                        body_a,
                        body_b,
                        frac,
                        view_center=view_center,
                        content_fov_deg=content_fov_deg,
                    )
                )
        return result

    def current_planets(
        self,
        *,
        view_center: tuple[float, float],
        content_fov_deg: float,
    ) -> list[PlanetBody]:
        return self.planets_at_elapsed(
            self.elapsed_virtual_seconds,
            view_center=view_center,
            content_fov_deg=content_fov_deg,
        )

    def build_planet_trail_series(
        self,
        *,
        view_center: tuple[float, float],
        content_fov_deg: float,
    ) -> dict[str, list[tuple[float, float, float]]]:
        """Return ``{body_name: [(elapsed_s, alt_deg, az_deg), ...]}`` for the active window."""
        cutoff = self.trail_start_elapsed_seconds
        now_t = self.elapsed_virtual_seconds
        trails: dict[str, list[tuple[float, float, float]]] = {
            name: [] for name in self._planet_order
        }

        if cutoff > 0.0:
            tail_bodies = self.planets_at_elapsed(
                cutoff, view_center=view_center, content_fov_deg=content_fov_deg
            )
            for body in tail_bodies:
                trails[body.name].append((cutoff, body.alt, body.az))

        for sample in self._planet_samples:
            if sample.elapsed_seconds < cutoff:
                continue
            if sample.elapsed_seconds > now_t:
                break
            for name in self._planet_order:
                sample_body = sample.bodies_by_name.get(name)
                if sample_body is None:
                    continue
                pts = trails[name]
                if pts and abs(sample.elapsed_seconds - pts[-1][0]) < 1.0e-6:
                    continue
                pts.append((sample.elapsed_seconds, sample_body.alt, sample_body.az))

        cur_bodies = self.current_planets(
            view_center=view_center, content_fov_deg=content_fov_deg
        )
        for body in cur_bodies:
            pts = trails[body.name]
            if not pts or abs(now_t - pts[-1][0]) > 1.0e-6:
                pts.append((now_t, body.alt, body.az))

        return trails

    def format_elapsed_badge(self) -> str:
        return format_timelapse_elapsed(
            self.elapsed_virtual_seconds,
            time_scale=self.config.time_scale,
        )
