"""Pure-logic wireframe dinosaur Easter egg session, geometry, and destruction."""

from __future__ import annotations

import hashlib
import math
import random
from dataclasses import dataclass, field

from ..types import UrbanOutlinePolyline

PHASE_WALKING = "walking"
PHASE_AFTERGLOW = "afterglow"

DINO_HEIGHT_M = 60.0
DINO_STRIDE_LENGTH_M = 34.0
DINO_AFTERGLOW_DURATION_S = 3.0
DINO_HIT_MARGIN_DEG = 1.5
DINO_MIN_SAFE_DISTANCE_M = 90.0
DINO_MAX_ENDPOINT_DISTANCE_M = 380.0
DINO_MIN_COLLAPSE_DURATION_S = 1.5
DINO_MAX_COLLAPSE_DURATION_S = 6.5

Point3D = tuple[float, float, float]
Segment3D = tuple[Point3D, Point3D]


def signed_azimuth_diff_deg(target_az_deg: float, base_az_deg: float) -> float:
    """Return shortest signed angle (target - base) in (-180, 180]."""
    diff = (float(target_az_deg) - float(base_az_deg) + 180.0) % 360.0 - 180.0
    if diff <= -180.0:
        return 180.0
    return diff


def enu_to_altaz_deg(east_m: float, north_m: float, up_m: float) -> tuple[float, float]:
    """Convert observer-centered local ENU meters to (alt_deg, az_deg)."""
    horiz = math.hypot(east_m, north_m)
    alt_deg = math.degrees(math.atan2(up_m, max(horiz, 1.0e-3)))
    az_deg = math.degrees(math.atan2(east_m, north_m)) % 360.0
    return alt_deg, az_deg


def collapse_duration_seconds(height_m: float) -> float:
    """Compute collapse duration from building height (slower for taller buildings)."""
    clamped_h = max(0.0, float(height_m))
    raw = 0.8 + 0.35 * math.sqrt(clamped_h)
    return max(DINO_MIN_COLLAPSE_DURATION_S, min(DINO_MAX_COLLAPSE_DURATION_S, raw))


@dataclass(frozen=True)
class DinosaurRoute:
    """Straight-line horizontal walking path in observer-centered ENU meters."""

    start_en: tuple[float, float]
    end_en: tuple[float, float]
    heading_en: tuple[float, float]
    total_distance_m: float
    walk_duration_s: float
    direction_sign: int
    pass_az_deg: float
    closest_dist_m: float
    heading_skew_deg: float

    def position_en(self, progress: float) -> tuple[float, float]:
        u = max(0.0, min(1.0, float(progress)))
        return (
            self.start_en[0] + (self.end_en[0] - self.start_en[0]) * u,
            self.start_en[1] + (self.end_en[1] - self.start_en[1]) * u,
        )

    def azimuth_deg(self, progress: float) -> float:
        east_m, north_m = self.position_en(progress)
        return math.degrees(math.atan2(east_m, north_m)) % 360.0


def _solve_route_half_span(
    pass_en: tuple[float, float],
    heading_en: tuple[float, float],
    pass_az_deg: float,
    exit_half_az_deg: float,
    sign: float,
) -> float:
    """Find distance along heading (in `sign` direction) until outside target azimuth.

    Caps the endpoint distance so the dinosaur never starts or ends as a
    sub-pixel speck far away on diagonal routes.
    """
    min_span = 180.0
    max_span = 420.0
    step = 10.0
    span = min_span
    while span < max_span:
        east = pass_en[0] + sign * span * heading_en[0]
        north = pass_en[1] + sign * span * heading_en[1]
        if math.hypot(east, north) >= DINO_MAX_ENDPOINT_DISTANCE_M:
            return span
        az = math.degrees(math.atan2(east, north)) % 360.0
        if abs(signed_azimuth_diff_deg(az, pass_az_deg)) >= exit_half_az_deg:
            return span
        span += step
    return max_span


def _segment_min_distance_to_origin(
    start_en: tuple[float, float],
    end_en: tuple[float, float],
) -> float:
    dx = end_en[0] - start_en[0]
    dy = end_en[1] - start_en[1]
    denom = dx * dx + dy * dy
    if denom <= 1.0e-9:
        return math.hypot(start_en[0], start_en[1])
    t = max(0.0, min(1.0, -(start_en[0] * dx + start_en[1] * dy) / denom))
    cx = start_en[0] + t * dx
    cy = start_en[1] + t * dy
    return math.hypot(cx, cy)


def build_random_dinosaur_route(
    view_az_deg: float,
    *,
    edge_fov_deg: float = 90.0,
    rng: random.Random | None = None,
) -> DinosaurRoute:
    """Generate a randomized straight-line ground path crossing in front of view_az."""
    gen = rng if rng is not None else random.Random()
    direction_sign = int(gen.choice((-1, 1)))
    pass_az_deg = (float(view_az_deg) + gen.uniform(-15.0, 15.0)) % 360.0
    closest_dist_m = gen.uniform(120.0, 200.0)
    heading_skew_deg = gen.uniform(-24.0, 24.0)
    walk_duration_s = gen.uniform(16.0, 22.0)
    exit_half_az_deg = min(75.0, max(50.0, float(edge_fov_deg) * 0.62))

    psi = math.radians(pass_az_deg)
    radial = (math.sin(psi), math.cos(psi))
    tangent_right = (math.cos(psi), -math.sin(psi))
    pass_en = (closest_dist_m * radial[0], closest_dist_m * radial[1])

    # Shrink skew if the diagonal path would pass too close to the observer.
    skew_deg = heading_skew_deg
    start_en = pass_en
    end_en = pass_en
    heading_en = tangent_right
    for _ in range(8):
        alpha = math.radians(skew_deg)
        hx = direction_sign * (
            math.cos(alpha) * tangent_right[0] + math.sin(alpha) * radial[0]
        )
        hy = direction_sign * (
            math.cos(alpha) * tangent_right[1] + math.sin(alpha) * radial[1]
        )
        h_len = math.hypot(hx, hy)
        heading_en = (hx / h_len, hy / h_len)
        span_before = _solve_route_half_span(
            pass_en, heading_en, pass_az_deg, exit_half_az_deg, -1.0
        )
        span_after = _solve_route_half_span(
            pass_en, heading_en, pass_az_deg, exit_half_az_deg, 1.0
        )
        start_en = (
            pass_en[0] - span_before * heading_en[0],
            pass_en[1] - span_before * heading_en[1],
        )
        end_en = (
            pass_en[0] + span_after * heading_en[0],
            pass_en[1] + span_after * heading_en[1],
        )
        min_dist = _segment_min_distance_to_origin(start_en, end_en)
        if min_dist >= DINO_MIN_SAFE_DISTANCE_M:
            break
        skew_deg *= 0.6

    total_distance_m = math.hypot(end_en[0] - start_en[0], end_en[1] - start_en[1])
    return DinosaurRoute(
        start_en=start_en,
        end_en=end_en,
        heading_en=heading_en,
        total_distance_m=max(1.0, total_distance_m),
        walk_duration_s=walk_duration_s,
        direction_sign=direction_sign,
        pass_az_deg=pass_az_deg,
        closest_dist_m=closest_dist_m,
        heading_skew_deg=skew_deg,
    )


def _solve_2link_knee_xz(
    hip_xz: tuple[float, float],
    ankle_xz: tuple[float, float],
    thigh_len: float,
    shin_len: float,
) -> tuple[float, float]:
    """Solve 2D 2-link IK in the X-Z plane with the knee bending forward (+X)."""
    hx, hz = hip_xz
    ax, az = ankle_xz
    dx = ax - hx
    dz = az - hz
    dist = math.hypot(dx, dz)
    max_reach = thigh_len + shin_len - 1.0e-3
    min_reach = abs(thigh_len - shin_len) + 1.0e-3
    clamped = max(min_reach, min(max_reach, dist))
    if dist <= 1.0e-6:
        return (hx + thigh_len, hz)
    ux = dx / dist
    uz = dz / dist
    # Perpendicular vector pointing toward +X / +Z (forward knee).
    px = -uz
    pz = ux
    if px < 0.0:
        px, pz = -px, -pz
    cos_a = (thigh_len * thigh_len + clamped * clamped - shin_len * shin_len) / (
        2.0 * thigh_len * clamped
    )
    cos_a = max(-1.0, min(1.0, cos_a))
    sin_a = math.sqrt(max(0.0, 1.0 - cos_a * cos_a))
    kx = hx + thigh_len * (cos_a * ux + sin_a * px)
    kz = hz + thigh_len * (cos_a * uz + sin_a * pz)
    return (kx, kz)


def _rect_ring(
    x: float,
    y_center: float,
    z_top: float,
    z_bot: float,
    half_width: float,
    *,
    top_width_scale: float = 0.85,
) -> tuple[Point3D, Point3D, Point3D, Point3D]:
    """Build a 4-vertex cross-section ring (top-left, top-right, bot-right, bot-left)."""
    tw = half_width * top_width_scale
    bw = half_width
    return (
        (x, y_center + tw, z_top),
        (x, y_center - tw, z_top),
        (x, y_center - bw, z_bot),
        (x, y_center + bw, z_bot),
    )


def _add_ring_edges(
    segments: list[Segment3D],
    ring: tuple[Point3D, Point3D, Point3D, Point3D],
) -> None:
    p0, p1, p2, p3 = ring
    segments.append((p0, p1))
    segments.append((p1, p2))
    segments.append((p2, p3))
    segments.append((p3, p0))


def _connect_rings(
    segments: list[Segment3D],
    ring_a: tuple[Point3D, Point3D, Point3D, Point3D],
    ring_b: tuple[Point3D, Point3D, Point3D, Point3D],
) -> None:
    for pa, pb in zip(ring_a, ring_b, strict=True):
        segments.append((pa, pb))


def _limb_joint_ring(
    center: Point3D,
    tangent_xz: tuple[float, float],
    radius_lat: float,
    radius_dep: float,
) -> tuple[Point3D, Point3D, Point3D, Point3D]:
    """Build a 4-vertex cross-section ring around a leg joint in the X-Z plane.

    ``tangent_xz`` is the limb axis direction at the joint (e.g. bisector of
    adjacent bones so thigh, shin, and metatarsus join cleanly with no spikes).
    """
    tx, tz = tangent_xz
    t_len = math.hypot(tx, tz)
    if t_len <= 1.0e-5:
        nx, nz = 1.0, 0.0
    else:
        # Normal perpendicular to tangent in X-Z plane, oriented toward +X (front).
        nx, nz = -tz / t_len, tx / t_len
        if nx < 0.0:
            nx, nz = -nx, -nz
    cx, cy, cz = center
    return (
        (cx + radius_dep * nx, cy, cz + radius_dep * nz),  # Front
        (cx, cy + radius_lat, cz),                          # Left
        (cx - radius_dep * nx, cy, cz - radius_dep * nz),  # Back
        (cx, cy - radius_lat, cz),                          # Right
    )


def _unit_xz(a: Point3D, b: Point3D) -> tuple[float, float]:
    dx = b[0] - a[0]
    dz = b[2] - a[2]
    length = math.hypot(dx, dz)
    if length <= 1.0e-5:
        return (0.0, -1.0)
    return (dx / length, dz / length)


def _bisector_xz(u1: tuple[float, float], u2: tuple[float, float]) -> tuple[float, float]:
    bx = u1[0] + u2[0]
    bz = u1[1] + u2[1]
    length = math.hypot(bx, bz)
    if length <= 1.0e-5:
        return u1
    return (bx / length, bz / length)


def build_dinosaur_local_segments(walk_phase_rad: float) -> list[Segment3D]:
    """Build low-poly 3D wireframe dinosaur line segments in local meters.

    Local axes:
      +X: forward, +Y: left, +Z: up (ground at Z=0).
    Nominal height is fixed at DINO_HEIGHT_M (~58 m).
    """
    phase = float(walk_phase_rad)
    # Two steps per full gait cycle -> bounce twice per cycle.
    bounce_z = 2.0 * abs(math.sin(phase))
    body_pitch_rad = 0.035 * math.sin(2.0 * phase)
    body_sway_y = 1.2 * math.sin(phase)

    def body_pt(pt: Point3D) -> Point3D:
        x, y, z = pt
        # Pitch slightly around the hip pivot (0, 0, 31).
        rx = x
        rz = z - 31.0
        cp = math.cos(body_pitch_rad)
        sp = math.sin(body_pitch_rad)
        px = rx * cp + rz * sp
        pz = -rx * sp + rz * cp + 31.0 + bounce_z
        return (px, y + body_sway_y, pz)

    def transform_ring(
        ring: tuple[Point3D, Point3D, Point3D, Point3D],
    ) -> tuple[Point3D, Point3D, Point3D, Point3D]:
        return (
            body_pt(ring[0]),
            body_pt(ring[1]),
            body_pt(ring[2]),
            body_pt(ring[3]),
        )

    segments: list[Segment3D] = []

    # --- Spine / Torso / Neck / Skull loft rings (upright, threatening posture) ---
    # Tail sweeps lower to counterbalance the raised chest and head.
    tail_specs = [
        (-48.0, 17.5, 14.5, 1.5, 1.8, 5.8),
        (-35.0, 21.8, 16.0, 2.8, 1.25, 3.8),
        (-22.0, 27.2, 18.6, 4.4, 0.75, 2.2),
        (-10.0, 33.8, 21.2, 6.4, 0.35, 1.0),
    ]
    tail_tip_y = 7.8 * math.sin(phase - 2.35)
    tail_tip_z = 14.2 + 1.2 * math.cos(phase - 2.0)
    tail_tip = body_pt((-62.0, tail_tip_y, tail_tip_z))

    spine_rings: list[tuple[Point3D, Point3D, Point3D, Point3D]] = []
    for x, z_top, z_bot, hw, lag, amp in tail_specs:
        yc = amp * math.sin(phase - lag)
        spine_rings.append(
            transform_ring(_rect_ring(x, yc, z_top, z_bot, hw, top_width_scale=0.75))
        )

    # Raised torso, puffed chest, upright S-curved neck, and proud skull.
    torso_head_specs = [
        # (x, z_top, z_bot, half_width, top_width_scale)
        (0.0, 39.2, 23.2, 8.2, 0.80),    # Pelvis / hip
        (8.8, 45.2, 26.8, 8.6, 0.82),    # Mid-torso (pitched upward)
        (17.2, 49.4, 33.2, 7.4, 0.82),   # Raised chest
        (22.2, 53.6, 41.2, 5.1, 0.82),   # Neck base
        (25.8, 57.6, 47.6, 4.6, 0.85),   # Neck top
        (28.5, 60.4, 50.0, 5.9, 0.88),   # Skull back
        (35.5, 60.4, 51.2, 5.1, 0.82),   # Brow / mid-skull
        (46.2, 57.2, 51.4, 2.9, 0.75),   # Snout tip (slightly raised)
    ]
    for x, z_top, z_bot, hw, tws in torso_head_specs:
        spine_rings.append(
            transform_ring(_rect_ring(x, 0.0, z_top, z_bot, hw, top_width_scale=tws))
        )

    # Connect tail tip to first tail ring.
    first_tail = spine_rings[0]
    for pt in first_tail:
        segments.append((tail_tip, pt))

    for i, ring in enumerate(spine_rings):
        # Draw selected cross-section rings to keep wireframe crisp, not cluttered.
        if i in (0, 2, 4, 6, 8, 9, 10, 11):
            _add_ring_edges(segments, ring)
        if i + 1 < len(spine_rings):
            _connect_rings(segments, ring, spine_rings[i + 1])

    # Subtle dorsal ridge along tail -> back -> head for unmistakable silhouette.
    dorsal_pts: list[Point3D] = [tail_tip]
    for idx, ring in enumerate(spine_rings[:10]):
        mid_top = (
            0.5 * (ring[0][0] + ring[1][0]),
            0.5 * (ring[0][1] + ring[1][1]),
            0.5 * (ring[0][2] + ring[1][2]) + (1.4 if 3 <= idx <= 7 else 0.7),
        )
        dorsal_pts.append(mid_top)
    for pa, pb in zip(dorsal_pts[:-1], dorsal_pts[1:], strict=True):
        segments.append((pa, pb))

    # --- Articulated lower jaw (wider roaring / threatening gape) ---
    jaw_open_deg = 14.0 + 18.0 * (0.5 - 0.5 * math.cos(phase + 0.5))
    jaw_rad = math.radians(jaw_open_deg)
    hinge_x, hinge_z = 30.2, 50.6

    def jaw_pt(lx: float, ly: float, lz: float) -> Point3D:
        dx = lx - hinge_x
        dz = lz - hinge_z
        cj = math.cos(jaw_rad)
        sj = math.sin(jaw_rad)
        # Rotate downward (positive angle pitches nose of jaw down in -Z).
        rx = hinge_x + dx * cj + dz * sj
        rz = hinge_z - dx * sj + dz * cj
        return body_pt((rx, ly, rz))

    jaw_top_back_l = jaw_pt(30.2, 4.5, 50.6)
    jaw_top_back_r = jaw_pt(30.2, -4.5, 50.6)
    jaw_bot_back_l = jaw_pt(30.8, 3.9, 48.2)
    jaw_bot_back_r = jaw_pt(30.8, -3.9, 48.2)
    jaw_top_tip_l = jaw_pt(45.0, 2.3, 50.2)
    jaw_top_tip_r = jaw_pt(45.0, -2.3, 50.2)
    jaw_bot_tip_l = jaw_pt(44.2, 1.9, 48.2)
    jaw_bot_tip_r = jaw_pt(44.2, -1.9, 48.2)
    segments.extend(
        [
            # Upper rim of lower jaw
            (jaw_top_back_l, jaw_top_tip_l),
            (jaw_top_back_r, jaw_top_tip_r),
            (jaw_top_tip_l, jaw_top_tip_r),
            # Lower rim of lower jaw
            (jaw_bot_back_l, jaw_bot_tip_l),
            (jaw_bot_back_r, jaw_bot_tip_r),
            (jaw_bot_tip_l, jaw_bot_tip_r),
            # Chin & hinge verticals
            (jaw_top_tip_l, jaw_bot_tip_l),
            (jaw_top_tip_r, jaw_bot_tip_r),
            (jaw_top_back_l, jaw_bot_back_l),
            (jaw_top_back_r, jaw_bot_back_r),
        ]
    )

    # --- Raised T-Rex forelimbs (claws held forward in a threatening pose) ---
    for side in (1.0, -1.0):
        arm_swing = 1.8 * math.sin(phase + (0.0 if side > 0 else math.pi))
        shoulder = body_pt((19.0, side * 7.2, 37.8))
        elbow = body_pt((21.8 + 0.5 * arm_swing, side * 7.6, 33.0))
        wrist = body_pt((27.8 + arm_swing, side * 6.8, 36.2 + 0.4 * arm_swing))
        claw_a = body_pt((30.8 + arm_swing, side * 7.5, 35.0 + 0.4 * arm_swing))
        claw_b = body_pt((30.4 + arm_swing, side * 5.8, 33.8 + 0.4 * arm_swing))
        segments.extend(
            [
                (shoulder, elbow),
                (elbow, wrist),
                (wrist, claw_a),
                (wrist, claw_b),
            ]
        )

    # --- Digitigrade hind legs with 2-link IK (hip -> knee -> ankle -> 3-toed foot) ---
    stride_half_x = 11.0
    stride_center_x = -0.5
    step_lift_z = 6.2
    thigh_len = 16.0
    shin_len = 15.2

    for side in (1.0, -1.0):
        leg_phase = (phase + (0.0 if side > 0 else math.pi)) % (2.0 * math.pi)
        hip_local = body_pt((1.0, side * 8.2, 31.6))
        hip_y = hip_local[1]

        # Stance phase: [0, pi) foot moves back smoothly on ground Z=0.
        # Swing phase: [pi, 2*pi) foot lifts moderately and swings forward.
        foot_x = stride_center_x + stride_half_x * math.cos(leg_phase)
        if leg_phase < math.pi:
            foot_z = 0.0
            swing_ratio = 0.0
        else:
            swing_ratio = math.sin(leg_phase - math.pi)
            foot_z = step_lift_z * swing_ratio

        # Digitigrade elevated ankle: trails behind toes, relaxes forward during swing.
        ankle_x = foot_x - 4.6 + 2.4 * swing_ratio
        ankle_z = foot_z + 8.4 + 0.6 * swing_ratio
        knee_x, knee_z = _solve_2link_knee_xz(
            (hip_local[0], hip_local[2]),
            (ankle_x, ankle_z),
            thigh_len,
            shin_len,
        )

        knee_pt = (knee_x, hip_y * 1.06, knee_z)
        ankle_pt = (ankle_x, hip_y * 0.98, ankle_z)
        foot_pt = (foot_x, hip_y * 0.96, foot_z + 1.8)

        # Continuous lofted wireframe leg (hip -> knee -> ankle -> foot) with
        # mitered joint rings so muscular segments meet cleanly without spikes.
        u_thigh = _unit_xz(hip_local, knee_pt)
        u_shin = _unit_xz(knee_pt, ankle_pt)
        u_meta = _unit_xz(ankle_pt, foot_pt)

        ring_hip = _limb_joint_ring(hip_local, u_thigh, radius_lat=4.6, radius_dep=7.4)
        ring_knee = _limb_joint_ring(
            knee_pt, _bisector_xz(u_thigh, u_shin), radius_lat=3.3, radius_dep=4.8
        )
        ring_ankle = _limb_joint_ring(
            ankle_pt, _bisector_xz(u_shin, u_meta), radius_lat=2.3, radius_dep=3.0
        )
        ring_foot = _limb_joint_ring(foot_pt, u_meta, radius_lat=2.4, radius_dep=2.8)

        leg_rings = (ring_hip, ring_knee, ring_ankle, ring_foot)
        for ring in leg_rings[1:]:
            _add_ring_edges(segments, ring)
        for ra, rb in zip(leg_rings[:-1], leg_rings[1:], strict=True):
            _connect_rings(segments, ra, rb)

        toe_z = foot_z
        toe_drop = -0.8 * swing_ratio
        foot_base_z = max(0.0, toe_z + toe_drop)
        foot_pad_back = (foot_x - 3.8, foot_pt[1], foot_base_z + 0.5)
        toe_mid = (foot_x + 9.2, foot_pt[1], foot_base_z)
        toe_outer = (
            foot_x + 7.4,
            foot_pt[1] + side * 4.4,
            foot_base_z,
        )
        toe_inner = (
            foot_x + 7.4,
            foot_pt[1] - side * 3.8,
            foot_base_z,
        )
        foot_front = ring_foot[0]
        foot_left = ring_foot[1]
        foot_back = ring_foot[2]
        foot_right = ring_foot[3]
        foot_outer_top = foot_left if side > 0 else foot_right
        foot_inner_top = foot_right if side > 0 else foot_left
        segments.extend(
            [
                (foot_front, toe_mid),
                (foot_outer_top, toe_outer),
                (foot_inner_top, toe_inner),
                (foot_back, foot_pad_back),
                (foot_pad_back, toe_outer),
                (foot_pad_back, toe_inner),
                (toe_outer, toe_mid),
                (toe_mid, toe_inner),
            ]
        )

    return segments


def transform_dinosaur_segments_to_altaz(
    local_segments: list[Segment3D],
    *,
    pos_en: tuple[float, float],
    heading_en: tuple[float, float],
    ground_up_m: float,
) -> list[tuple[tuple[float, float], tuple[float, float]]]:
    """Transform local 3D dinosaur segments into observer-centered (alt, az) pairs."""
    pos_e, pos_n = pos_en
    fx, fn = heading_en
    # Left vector in ENU is (-fn, fx).
    left_e, left_n = -fn, fx

    def to_altaz(pt: Point3D) -> tuple[float, float]:
        lx, ly, lz = pt
        east = pos_e + lx * fx + ly * left_e
        north = pos_n + lx * fn + ly * left_n
        up = ground_up_m + lz
        return enu_to_altaz_deg(east, north, up)

    return [(to_altaz(p0), to_altaz(p1)) for p0, p1 in local_segments]


@dataclass(frozen=True)
class BuildingDestructionGroup:
    """Polylines belonging to one logical building for simultaneous collapse."""

    key: str
    polylines: tuple[UrbanOutlinePolyline, ...]
    representative_az_deg: float
    height_m: float
    base_alt_deg: float
    shake_phase_rad: float


@dataclass
class CollapsingBuildingState:
    """Active collapse animation state for one building group."""

    group: BuildingDestructionGroup
    duration_s: float
    elapsed_s: float = 0.0

    @property
    def progress(self) -> float:
        if self.duration_s <= 0.0:
            return 1.0
        return max(0.0, min(1.0, self.elapsed_s / self.duration_s))


def _stable_phase_from_key(key: str) -> float:
    digest = hashlib.sha256(key.encode("utf-8")).digest()
    raw = int.from_bytes(digest[:4], "big")
    return (raw / float(0xFFFFFFFF)) * 2.0 * math.pi


def _outline_group_key(entry: UrbanOutlinePolyline, index: int) -> str:
    building_id = entry.building_id
    if building_id is not None and str(building_id).strip():
        return f"id:{building_id}"
    return f"poly:{index}"


def group_urban_outlines_for_destruction(
    urban_outlines: list[UrbanOutlinePolyline] | None,
) -> list[BuildingDestructionGroup]:
    """Group urban outline roof and wall polylines by building identity."""
    if not urban_outlines:
        return []
    buckets: dict[str, list[UrbanOutlinePolyline]] = {}
    order: list[str] = []
    for idx, entry in enumerate(urban_outlines):
        if not entry.points:
            continue
        key = _outline_group_key(entry, idx)
        if key not in buckets:
            buckets[key] = []
            order.append(key)
        buckets[key].append(entry)

    groups: list[BuildingDestructionGroup] = []
    for key in order:
        entries = tuple(buckets[key])
        sin_sum = 0.0
        cos_sum = 0.0
        min_alt = float("inf")
        min_wall_alt = float("inf")
        max_height_m = 0.0
        min_distance_km = float("inf")
        for entry in entries:
            h = float(entry.height_m)
            if math.isfinite(h) and h > max_height_m:
                max_height_m = h
            d = float(entry.distance_km)
            if math.isfinite(d) and d > 0.0 and d < min_distance_km:
                min_distance_km = d
            is_wall = entry.source == "nearby_wall"
            for alt, az in entry.points:
                alt_f = float(alt)
                az_rad = math.radians(float(az))
                sin_sum += math.sin(az_rad)
                cos_sum += math.cos(az_rad)
                if alt_f < min_alt:
                    min_alt = alt_f
                if is_wall and alt_f < min_wall_alt:
                    min_wall_alt = alt_f
        if not math.isfinite(min_alt):
            continue
        rep_az_deg = math.degrees(math.atan2(sin_sum, cos_sum)) % 360.0
        if math.isfinite(min_wall_alt):
            base_alt_deg = min_wall_alt
        else:
            dist_m = (
                min_distance_km * 1000.0 if math.isfinite(min_distance_km) else 250.0
            )
            angular_height = math.degrees(
                math.atan2(max(max_height_m, 3.0), max(dist_m, 10.0))
            )
            base_alt_deg = min_alt - max(0.6, angular_height)
        groups.append(
            BuildingDestructionGroup(
                key=key,
                polylines=entries,
                representative_az_deg=rep_az_deg,
                height_m=max_height_m,
                base_alt_deg=base_alt_deg,
                shake_phase_rad=_stable_phase_from_key(key),
            )
        )
    return groups


def _azimuth_in_sweep(
    target_az_deg: float,
    prev_az_deg: float,
    curr_az_deg: float,
    *,
    margin_deg: float = DINO_HIT_MARGIN_DEG,
) -> bool:
    """Return True if target_az lies within the swept interval prev -> curr."""
    delta = signed_azimuth_diff_deg(curr_az_deg, prev_az_deg)
    rel = signed_azimuth_diff_deg(target_az_deg, prev_az_deg)
    if delta >= 0.0:
        return -margin_deg <= rel <= delta + margin_deg
    return delta - margin_deg <= rel <= margin_deg


@dataclass
class DinosaurEasterEggSession:
    """Mutable runtime state machine for one wireframe dinosaur run."""

    route: DinosaurRoute
    observer_height_m: float
    afterglow_duration_s: float = DINO_AFTERGLOW_DURATION_S
    phase: str = PHASE_WALKING
    elapsed_walk_s: float = 0.0
    elapsed_afterglow_s: float = 0.0
    finished: bool = False
    intact_revision: int = 0
    _groups_by_key: dict[str, BuildingDestructionGroup] = field(default_factory=dict)
    _group_order: list[str] = field(default_factory=list)
    _source_outlines: list[UrbanOutlinePolyline] = field(default_factory=list)
    _intact_outlines: list[UrbanOutlinePolyline] = field(default_factory=list)
    _collapsing: dict[str, CollapsingBuildingState] = field(default_factory=dict)
    _destroyed_keys: set[str] = field(default_factory=set)
    _prev_az_deg: float | None = None

    @classmethod
    def start(
        cls,
        *,
        view_az_deg: float,
        edge_fov_deg: float,
        observer_height_m: float,
        urban_outlines: list[UrbanOutlinePolyline] | None,
        rng: random.Random | None = None,
    ) -> "DinosaurEasterEggSession":
        route = build_random_dinosaur_route(
            view_az_deg,
            edge_fov_deg=edge_fov_deg,
            rng=rng,
        )
        session = cls(
            route=route,
            observer_height_m=float(observer_height_m),
        )
        session._prev_az_deg = route.azimuth_deg(0.0)
        session.sync_outlines(urban_outlines)
        return session

    def sync_outlines(self, urban_outlines: list[UrbanOutlinePolyline] | None) -> None:
        """Synchronize building groups when urban_outlines loads or changes."""
        self._source_outlines = list(urban_outlines) if urban_outlines else []
        groups = group_urban_outlines_for_destruction(self._source_outlines)
        self._groups_by_key = {group.key: group for group in groups}
        self._group_order = [group.key for group in groups]
        # Keep existing collapsing timers when the same key remains present.
        updated_collapsing: dict[str, CollapsingBuildingState] = {}
        for key, state in self._collapsing.items():
            if key in self._groups_by_key:
                updated_collapsing[key] = CollapsingBuildingState(
                    group=self._groups_by_key[key],
                    duration_s=state.duration_s,
                    elapsed_s=state.elapsed_s,
                )
        self._collapsing = updated_collapsing
        self._rebuild_intact_outlines()

    def _rebuild_intact_outlines(self) -> None:
        excluded = set(self._destroyed_keys) | set(self._collapsing.keys())
        intact: list[UrbanOutlinePolyline] = []
        for key in self._group_order:
            if key in excluded:
                continue
            intact.extend(self._groups_by_key[key].polylines)
        self._intact_outlines = intact
        self.intact_revision += 1

    @property
    def intact_outlines(self) -> list[UrbanOutlinePolyline]:
        return self._intact_outlines

    @property
    def collapsing_buildings(self) -> tuple[CollapsingBuildingState, ...]:
        return tuple(self._collapsing.values())

    @property
    def destroyed_count(self) -> int:
        return len(self._destroyed_keys)

    @property
    def walk_progress(self) -> float:
        if self.route.walk_duration_s <= 0.0:
            return 1.0
        return max(0.0, min(1.0, self.elapsed_walk_s / self.route.walk_duration_s))

    @property
    def dinosaur_visible(self) -> bool:
        return not self.finished and self.phase == PHASE_WALKING

    def current_dinosaur_position_en(self) -> tuple[float, float]:
        return self.route.position_en(self.walk_progress)

    def current_dinosaur_distance_m(self) -> float:
        east_m, north_m = self.current_dinosaur_position_en()
        return math.hypot(east_m, north_m)

    def current_walk_phase_rad(self) -> float:
        walked_m = self.route.total_distance_m * self.walk_progress
        return 2.0 * math.pi * (walked_m / DINO_STRIDE_LENGTH_M)

    def current_dinosaur_altaz_segments(
        self,
    ) -> list[tuple[tuple[float, float], tuple[float, float]]]:
        if not self.dinosaur_visible:
            return []
        local_segments = build_dinosaur_local_segments(self.current_walk_phase_rad())
        return transform_dinosaur_segments_to_altaz(
            local_segments,
            pos_en=self.current_dinosaur_position_en(),
            heading_en=self.route.heading_en,
            ground_up_m=-self.observer_height_m,
        )

    def advance(self, dt_s: float) -> bool:
        """Advance simulation by dt_s seconds. Returns True when finished."""
        if self.finished:
            return True
        dt = max(0.0, float(dt_s))
        if dt <= 0.0:
            return False

        # 1. Advance currently collapsing buildings.
        finished_keys: list[str] = []
        for key, state in self._collapsing.items():
            state.elapsed_s += dt
            if state.elapsed_s >= state.duration_s:
                finished_keys.append(key)
        for key in finished_keys:
            self._collapsing.pop(key, None)
            self._destroyed_keys.add(key)

        # 2. Advance walking or afterglow phase.
        if self.phase == PHASE_WALKING:
            prev_az = (
                self._prev_az_deg
                if self._prev_az_deg is not None
                else self.route.azimuth_deg(self.walk_progress)
            )
            self.elapsed_walk_s += dt
            curr_progress = self.walk_progress
            curr_az = self.route.azimuth_deg(curr_progress)
            self._prev_az_deg = curr_az

            # Trigger collapse for any intact building swept by the dinosaur's azimuth.
            newly_hit = False
            for key in self._group_order:
                if key in self._destroyed_keys or key in self._collapsing:
                    continue
                group = self._groups_by_key[key]
                if _azimuth_in_sweep(group.representative_az_deg, prev_az, curr_az):
                    self._collapsing[key] = CollapsingBuildingState(
                        group=group,
                        duration_s=collapse_duration_seconds(group.height_m),
                    )
                    newly_hit = True
            if newly_hit:
                self._rebuild_intact_outlines()

            if self.elapsed_walk_s >= self.route.walk_duration_s:
                overflow = self.elapsed_walk_s - self.route.walk_duration_s
                self.phase = PHASE_AFTERGLOW
                self.elapsed_afterglow_s = overflow
                if self.elapsed_afterglow_s >= self.afterglow_duration_s:
                    self.finished = True
                    return True
        elif self.phase == PHASE_AFTERGLOW:
            self.elapsed_afterglow_s += dt
            if self.elapsed_afterglow_s >= self.afterglow_duration_s:
                self.finished = True
                return True

        return self.finished
