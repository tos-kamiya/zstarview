# Geo-satellite Traceability

This directory collects the Europe Geo-satellite investigation assets used for
the static overlay mask workflow and its supporting projection files.

The source Europe infrared frames were obtained from MET Norway Geo-Satellite
API:

`https://api.met.no/weatherapi/geosatellite/1.4/?area=europe&type=infrared`

## Mask generation

The overlay mask (`Europe-IR-gray-common-mask.png`, kept under both this
directory and `src/zstarview/data/geosatellite/`) is built from the seven
captured frames using flat-region IR palette extraction
(`zstarview.geosatellite.mask.build_palette_overlay_mask`):

1. Extract the discrete sea/land/cloud IR palette from spatially flat interior
   pixels (4-neighbor max channel diff <= 8, excluding frame-invariant pixels
   and near-black pixels, frequency >= 50).
2. Mark pixels that fall outside the extracted palette in at least 70% of
   frames as static coastlines/borders (so thick clouds in some frames do not
   break the lines).
3. Add explicit static UI/footprint masks: border-connected pure-white
   out-of-view pixels, the top-left logo bounding box, and the bottom-right
   timestamp black bar with a 24 px left margin for weekday-length variation.

Regenerate and sync to the packaged asset with:

```bash
uv run -p .venv/bin/python dev-samples/geo_satellite_gray_common_mask.py \
  raw-data/geosatellite/Europe-IR-20260525130000.png \
  raw-data/geosatellite/Europe-IR-20260526020000.png \
  raw-data/geosatellite/Europe-IR-20260526110000.png \
  raw-data/geosatellite/Europe-IR-20260526201500.png \
  raw-data/geosatellite/Europe-IR-20260527120000.png \
  raw-data/geosatellite/Europe-IR-20260528114500.png \
  raw-data/geosatellite/Europe-IR-20260604141500.png \
  -o raw-data/geosatellite/Europe-IR-gray-common-mask.png
cp raw-data/geosatellite/Europe-IR-gray-common-mask.png \
  src/zstarview/data/geosatellite/Europe-IR-gray-common-mask.png
```

## Files in this directory

- `Europe-IR-20260525130000.png`
- `Europe-IR-20260526020000.png`
- `Europe-IR-20260526110000.png`
- `Europe-IR-20260526201500.png`
- `Europe-IR-20260527120000.png`
- `Europe-IR-20260528114500.png`
- `Europe-IR-20260604141500.png`
- `Europe-IR-gray-common-mask.png`
- `Europe-IR.png`
- `eqdc_grid.png`
- `eqdc_lonlat.npz`
- `latlonmap.txt`

## Notes

- `Europe-IR-gray-common-mask.png` is the generated output from the command
  above (filename retained for compatibility with packaged runtime paths).
- `Europe-IR.png`, `eqdc_lonlat.npz`, `eqdc_grid.png`, and `latlonmap.txt`
  are the companion assets for the projection and grid-fitting workflow.
- The source frames in this directory were downloaded from the MET Norway
  Geo-Satellite API URL above.
