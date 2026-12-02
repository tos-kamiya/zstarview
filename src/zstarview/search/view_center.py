"""View-center selection for search targets."""

import math

from ..paths import OBSERVER_MAX_ALT_DEG, OBSERVER_MIN_ALT_DEG


def search_view_center_for_target(
    *,
    base_view_center: tuple[float, float],
    target_alt_deg: float,
    target_az_deg: float,
    fixed_alt: bool,
    fixed_az: bool,
) -> tuple[float, float]:
    if fixed_az and not fixed_alt:
        target_alt_rad = math.radians(target_alt_deg)
        delta_az_rad = math.radians(target_az_deg - base_view_center[1])
        target_alt_deg = math.degrees(
            math.atan2(
                math.sin(target_alt_rad),
                math.cos(target_alt_rad) * math.cos(delta_az_rad),
            )
        )
    alt = (
        float(base_view_center[0])
        if fixed_alt
        else max(OBSERVER_MIN_ALT_DEG, min(OBSERVER_MAX_ALT_DEG, target_alt_deg))
    )
    az = float(base_view_center[1]) if fixed_az else float(target_az_deg) % 360.0
    return alt, az
