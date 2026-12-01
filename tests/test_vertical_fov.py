import pytest

from zstarview.cli.args import parse_args
from zstarview.render.geometry import get_screen_geometry


def test_vertical_fov_positions_the_top_at_the_requested_angle():
    geometry = get_screen_geometry(
        1800, 600, 5.0, edge_fov_deg=90.0, vertical_fov_deg=60.0
    )
    assert geometry.center[0] == 900
    assert 90 * geometry.center[1] / geometry.radius == pytest.approx(60, abs=0.2)


def test_vertical_fov_preserves_the_projection_at_the_aspect_boundary():
    def geometry(width):
        return get_screen_geometry(
            width, 800, 90.0, edge_fov_deg=90.0, vertical_fov_deg=60.0
        )

    below, boundary, above = (geometry(width) for width in (1199, 1200, 1201))
    assert below.center[1] == boundary.center[1] == above.center[1] == 400
    assert boundary.radius == above.radius == 600
    assert abs(below.radius - boundary.radius) <= 1


def test_auto_fov_and_overscan_default():
    args = parse_args(["--edge-fov-deg", "135", "--vertical-fov-deg", "auto"])
    assert args.vertical_fov_deg is None
    assert args.content_fov_deg == 160


@pytest.mark.parametrize(
    "options",
    [
        ["--edge-fov-deg", "29"],
        ["--vertical-fov-deg", "29"],
        ["--edge-fov-deg", "60", "--vertical-fov-deg", "61"],
        ["--edge-fov-deg", "60", "--content-fov-deg", "59"],
    ],
)
def test_invalid_fov_arguments(options):
    with pytest.raises(SystemExit):
        parse_args(options)
