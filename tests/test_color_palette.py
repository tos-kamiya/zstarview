from zstarview.aircraft_constants import AIRCRAFT_OVERLAY_LINE_COLOR_RGB
from zstarview.paths import (
    CELESTIAL_EQUATOR_COLOR,
    HORIZON_LINE_COLOR,
    PALETTE_AIRCRAFT_AND_SATELLITE_RGB,
    PALETTE_AIRCRAFT_LABEL_RGB,
    PALETTE_ASTERISM_LABEL_RGB,
    PALETTE_ASTERISM_RGB,
    PALETTE_EARTH_GUIDE_RGB,
    PALETTE_HORIZON_AND_LABEL_RGB,
    PALETTE_NEVER_RISES_GUIDE_RGB,
    PALETTE_NEVER_RISES_RGB,
    PALETTE_TERRAIN_HORIZON_RGB,
    TERRAIN_HORIZON_LINE_COLOR,
    THEME_STYLES_BY_PRESET,
)
from zstarview.render.deep_sky_objects import DSO_LABEL_TEXT_RGB
from zstarview.satellite_constants import SATELLITE_OVERLAY_MARKER_COLOR_RGB


def test_overlay_colors_follow_the_palette_swatches() -> None:
    assert PALETTE_EARTH_GUIDE_RGB == (146, 129, 116)
    assert PALETTE_NEVER_RISES_RGB == (192, 192, 192)
    assert PALETTE_NEVER_RISES_GUIDE_RGB == PALETTE_NEVER_RISES_RGB
    assert PALETTE_TERRAIN_HORIZON_RGB == (216, 206, 192)
    assert TERRAIN_HORIZON_LINE_COLOR == PALETTE_TERRAIN_HORIZON_RGB
    assert CELESTIAL_EQUATOR_COLOR == PALETTE_NEVER_RISES_RGB
    assert PALETTE_HORIZON_AND_LABEL_RGB == (194, 220, 148)
    assert HORIZON_LINE_COLOR == PALETTE_HORIZON_AND_LABEL_RGB
    assert PALETTE_AIRCRAFT_AND_SATELLITE_RGB == (232, 132, 178)
    assert PALETTE_AIRCRAFT_LABEL_RGB == (238, 148, 188)
    assert AIRCRAFT_OVERLAY_LINE_COLOR_RGB == PALETTE_AIRCRAFT_AND_SATELLITE_RGB
    assert SATELLITE_OVERLAY_MARKER_COLOR_RGB == PALETTE_AIRCRAFT_AND_SATELLITE_RGB
    assert PALETTE_ASTERISM_RGB == (122, 226, 240)
    assert PALETTE_ASTERISM_LABEL_RGB == (111, 207, 219)
    assert DSO_LABEL_TEXT_RGB == (111, 158, 219)


def test_default_overlay_styles_preserve_existing_palette_swatches() -> None:
    overlays = THEME_STYLES_BY_PRESET["night"].overlays

    assert overlays.aircraft.rgb == PALETTE_AIRCRAFT_AND_SATELLITE_RGB
    assert overlays.aircraft.label_rgb == PALETTE_AIRCRAFT_LABEL_RGB
    assert overlays.satellite.rgb == PALETTE_AIRCRAFT_AND_SATELLITE_RGB
    assert overlays.satellite.label_rgb == PALETTE_AIRCRAFT_AND_SATELLITE_RGB
    assert overlays.satellite.label_outline_rgba == (0, 0, 0, 76)
    assert overlays.terrain_horizon.rgb == PALETTE_TERRAIN_HORIZON_RGB
    assert overlays.urban_outline.rgb == (230, 237, 244)
    assert overlays.urban_outline.night_rgb == (216, 231, 248)
    assert overlays.water.rgb == (122, 218, 240)
    assert overlays.earth_guide.rgb == PALETTE_EARTH_GUIDE_RGB


def test_default_guide_style_uses_full_reference_lines() -> None:
    guide_style = THEME_STYLES_BY_PRESET["night"].guide_style

    assert guide_style.simple_reference_lines is False
    assert guide_style.reference_rgb == (194, 220, 148)
    assert guide_style.equator_rgb == (192, 192, 192)
    assert guide_style.ecliptic_rgb == (224, 178, 72)
