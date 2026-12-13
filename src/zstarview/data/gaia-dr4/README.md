# Gaia DR4 colour background

This directory contains the 2048x1024 display texture used as the bundled
integrated stellar background. It is an equirectangular (Cartesian) all-sky map
in Galactic coordinates, not a point-source catalog.

The source image is the Gaia DR4 full-colour Milky Way map from ESA/Gaia/DPAC
(acknowledgements: Sandro Moreira, Andre Moitinho, Faculty of Sciences of the
University of Lisbon, and Gaia Archive Visualisation Service (GAVS)). The image
is used under the CC BY-SA 3.0 IGO or ESA Standard Licence. See
`gaia-dr4-colour-manifest.json` for the source and derived-asset metadata.

`prepare_gaia_background.py` can regenerate the packaged-size texture from the
downloaded source image:

```text
.venv/bin/python src/zstarview/data/gaia-dr4/prepare_gaia_background.py \
  gaia-dr4-rgb-cartesian-8000x4000.png
```
