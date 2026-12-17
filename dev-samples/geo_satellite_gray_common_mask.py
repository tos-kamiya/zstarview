#!/usr/bin/env python3
"""Build a static overlay mask for MET Norway Geo-satellite Europe IR frames."""

from __future__ import annotations

import argparse
from pathlib import Path

from PIL import Image

from zstarview.geosatellite.mask import (
    DEFAULT_FLAT_TOLERANCE,
    DEFAULT_MIN_PALETTE_COUNT,
    DEFAULT_OFF_PALETTE_RATIO,
    DEFAULT_TIMESTAMP_LEFT_PAD_PX,
    build_palette_overlay_mask,
)


def build_argument_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Build a static overlay mask (coastlines, borders, out-of-view band, "
            "logo, and timestamp bar) from multiple Geo-satellite frames using "
            "flat-region IR palette extraction."
        ),
    )
    parser.add_argument(
        "inputs",
        nargs="+",
        type=Path,
        metavar="INPUT",
        help="Input image paths. Use at least 2 images.",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=None,
        help="Output mask path. Defaults to <first input>_gray_common_mask.png.",
    )
    parser.add_argument(
        "--flat-tolerance",
        type=int,
        default=DEFAULT_FLAT_TOLERANCE,
        metavar="TOL",
        help=(
            "Maximum 4-neighbor RGB channel difference for a pixel to count as "
            f"spatially flat when extracting the IR palette (default: {DEFAULT_FLAT_TOLERANCE})."
        ),
    )
    parser.add_argument(
        "--min-palette-count",
        type=int,
        default=DEFAULT_MIN_PALETTE_COUNT,
        metavar="COUNT",
        help=(
            "Minimum occurrence count in flat regions to accept a color into the "
            f"clean IR palette (default: {DEFAULT_MIN_PALETTE_COUNT})."
        ),
    )
    parser.add_argument(
        "--off-palette-ratio",
        type=float,
        default=DEFAULT_OFF_PALETTE_RATIO,
        metavar="RATIO",
        help=(
            "Minimum fraction of frames in which a pixel must fall outside the "
            f"clean IR palette to be masked (default: {DEFAULT_OFF_PALETTE_RATIO:.2f})."
        ),
    )
    parser.add_argument(
        "--timestamp-left-pad-px",
        type=int,
        default=DEFAULT_TIMESTAMP_LEFT_PAD_PX,
        metavar="PX",
        help=(
            "Extra pixels added to the left of the detected bottom-right timestamp "
            f"bar to absorb weekday-length changes (default: {DEFAULT_TIMESTAMP_LEFT_PAD_PX})."
        ),
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_argument_parser()
    args = parser.parse_args(argv)

    if len(args.inputs) < 2:
        parser.error("Provide at least 2 input images.")

    input_paths = [path.expanduser() for path in args.inputs]
    for path in input_paths:
        if not path.exists():
            parser.error(f"Input file does not exist: {path}")

    output_path = (
        args.output.expanduser()
        if args.output is not None
        else input_paths[0].with_name(f"{input_paths[0].stem}_gray_common_mask.png")
    )

    images = [Image.open(path) for path in input_paths]
    try:
        mask = build_palette_overlay_mask(
            images,
            flat_tolerance=int(args.flat_tolerance),
            min_palette_count=int(args.min_palette_count),
            off_palette_ratio=float(args.off_palette_ratio),
            timestamp_left_pad_px=int(args.timestamp_left_pad_px),
        )
    finally:
        for image in images:
            image.close()

    output_path.parent.mkdir(parents=True, exist_ok=True)
    mask.save(output_path)
    print(f"Wrote: {output_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
