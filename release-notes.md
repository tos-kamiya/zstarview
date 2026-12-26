# zstarview Release Notes

## 2.7.7

- Restore aircraft and satellite markers to rose pink `(255, 105, 180)`
  (labels `(255, 120, 190)`) so they stay clearly visible against
  daytime and twilight skies, and align the surrounding guide palette
  around it: restore the horizon and compass labels to `(206, 240, 122)`
  to match the other guide layers and refine the ecliptic to a clear
  champagne gold `(240, 197, 98)`.

## 2.7.6

- Differentiate cardinal (`N/E/S/W`) and intercardinal (`NE/SE/SW/NW`)
  compass labels by size, weight, and opacity, center each label cleanly
  below its horizon tick mark, and add a subtle dark halo for legibility.
- Render meteor trail age labels in the bundled application font and
  route them through label collision avoidance so dense meteor clusters
  remain legible without overlapping tags.
- Give the zenith/nadir markers (open orthogonal reticle), celestial
  pole markers (ring with diagonal ticks), and object hover highlights
  (broken-arc reticle) distinct, unified instrument shapes, and thin the
  30°/60° altitude rings to 1px hairlines.
- Gently rebalance the saturation of the horizon, ecliptic, and
  aircraft/satellite accent colors while preserving their hue roles.

## 2.7.5

- Refine the observation HUD with typographic hierarchy (emphasized
  location title and slightly quieter metadata lines) and a soft,
  edge-less dark vignette behind the text for readability over twilight
  skies and city lights.
- Render the bottom status bar with uniform monochrome vector icons,
  dot separators, and calm state-aware coloring for active updates,
  hidden layers, and failures.
- Unify the frameless corner chrome and sky-disc edge: reshape the
  time-of-day marker into a curved corner-arc indicator with a fine rim,
  add a subtle hairline bezel around the sky disc, and align the menu
  button and dual-line resize grip styling.
- Style the display-mode indicator as a dark-glass capsule pill, and
  apply a dark instrument theme to the popup menus and standard window
  menu bar with color-coded check badges for layers.

## 2.7.4

- Prepare the water surface layer faster by listing water mask tiles once
  per distance band and skipping distant coastlines before projection.
  The displayed water lines are unchanged.
- Prepare building outlines and nearby walls faster while other layers are
  loading, by converting building coordinates in batches. The displayed
  outlines are unchanged.

## 2.7.3

- Make clouds more transparent by lowering the default
  `--cloud-opacity` from `0.20` to `0.15`. Stars behind clouds are also
  dimmed less. Use `--cloud-opacity 0.20` to restore the previous look.
- Draw the Moon larger or smaller according to its distance from the
  observer. The change shows on large windows or narrow fields of view;
  small windows keep the minimum size so the Moon stays visible.
- Show the place, API URL, data type, query area, and error when
  `zstarview-export-image` stops because inland water data cannot be
  fetched from OpenStreetMap.
- Shorten log lines in the terminal and the startup log window by
  omitting the leading `zstarview.` from logger names. The log file
  keeps the full names.

## 2.7.2

- Improve the bundled Europe Geo-satellite overlay mask
  (`--geo-satellite true`) by extracting coastlines, borders, the
  top-left logo, the out-of-view band, and the bottom-right timestamp
  bar via flat-region IR palette detection, reducing map-line ghosts
  and false cloud noise.
- Remove duplicate links from `README_pypi.md`.

## 2.7.1

- Reduce per-frame rendering overhead during the F-key time-lapse
  preview by precomputing per-star body and trail styles once per
  session instead of recalculating them on every frame.
- Consolidate shared projection, star-styling, diffuse-sky sampling,
  adaptive frame-budget, and F-key input handling between the time-lapse
  preview and the main viewer.

## 2.7.0

- Add an F-key hold time-lapse preview to the GUI viewer (separate from
  `Ctrl+F` Search Objects). Holding `F` advances time forward at 500x
  and shows fading afterimage trails for stars (up to `Vmag <= 6.0`,
  capped by `--vmag-limit`), the Sun, the Moon, and planets (centerlines
  only for solar-system bodies) along with moving labels and an elapsed
  time HUD indicator. Releasing `F` immediately restores the normal view
  and live layers without refetching.
- While the time-lapse preview is active, real-time layers (clouds,
  aircraft, satellites, forecast precipitation, tropical cyclones, and
  meteor trails), asterisms, DSO, and hover overlays are temporarily
  hidden, while sky color, diffuse sky, and ground lighting adapt to the
  advancing solar altitude when performance allows.

## 2.6.0

- Update the bundled Gaia diffuse sky texture from EDR3 to Gaia Data
  Release 4 (DR4) for a cleaner all-sky Milky Way map with less grain
  and a smaller package asset.
- Increase the default diffuse sky opacity from 0.20 to 0.40 to match
  the Gaia DR4 map's brightness.
- Add a Release notes project URL to package metadata.

## 2.5.3

- Clouds are drawn in front of stars, planets, and asterism lines and
  dim them, so cloudy skies stand out at night. While the mouse cursor
  is inside the viewer window, stars and planets are drawn in front of
  the clouds as before. Direction labels, object labels, and overlays
  stay in front of the clouds.
- `zstarview-export-image` and `zstarview-export-replay` draw clouds in
  front by default; add `--stars-over-clouds true` to draw stars and
  planets in front instead.
- Clouds are more opaque at night, up to 1.5 times the cloud opacity
  after the Sun is 9 degrees below the horizon. Stars behind thick
  cloud keep about 70% of their brightness with the default settings.
- Decrease the default sky-color disc opacity from 0.30 to 0.27.

## 2.5.2

- Increase the default opacity of urban outlines from 0.2 to 0.3.
- Increase the default cloud opacity from 0.175 to 0.20 and enlarge
  the cutouts in the cloud voxel display.

## 2.5.1

- Startup and image-export search errors tell a search with no match
  apart from one that could not reach Nominatim or JPL Horizons.
- JPL search results are no longer refreshed hourly; like other
  results, their marker stays where it was found.

## 2.5.0

- Search results in the viewer display a marker and label for three
  minutes. Clear Search Result removes the current result, and each
  search dialog can keep the current viewing direction.
- Add a Search tab to the GUI startup dialog and `--search-place` to
  search for a place to view without changing the observing location.
  `--search-object` is an alias for `--search`. Viewer startup selects
  the first match; image export reports multiple matches and supports
  `--list` for both search types. Remove `--search-keep-marker`.
- Search respects explicitly specified view-center axes in the viewer
  and image export, adjusting the other axis toward the target.
- Adjust nearby building wall fill with solar altitude, keeping walls
  more visible in daylight and after dark.
- Extend Earth guide land and ocean fill to within 350 km of the
  observer, while retaining the more distant fade for outlines.
- Leave a small screen-space gap between asterism lines and stars.

## 2.4.1

- Save power while the viewer is not visible: when the window is
  minimized or hidden, or the window system reports that it is not
  exposed (for example fully covered, depending on the platform), stop
  redrawing the sky and projecting clouds and precipitation. Data
  downloads continue, and the view catches up with the latest data
  when the window is shown again.
- While dragging or zooming the view, also skip clouds, Geo-satellite
  images, artificial satellites, aircraft, tropical cyclones, and
  meteors, in addition to star twinkling and precipitation. Enabled
  layers return when the view settles.
- Changing the view no longer downloads the Geo-satellite image again;
  the image already received is redrawn for the new view until its
  next scheduled refresh.
- Turning clouds back on after the data has gone stale downloads fresh
  cloud data first, instead of showing old clouds until the next
  refresh. This applies to Himawari, GOES, and Geo-satellite clouds.
- After resizing the window, Geo-satellite clouds are redrawn for the
  new size even when a drawing for the old size finishes late.

## 2.4.0

- Set the vertical viewing angle with `-v` / `--vertical-fov-deg` in the
  viewer, image export, and replay, or use Vertical FOV in the GUI
  startup dialog. The default, `auto`, follows `--edge-fov-deg`.
- Without a specified or restored window size, a smaller vertical angle
  starts the viewer with a shorter window. Restore Aspect Ratio returns
  the resized window to the proportions set by the two viewing angles.
- The viewer, image export, and replay default the content field of view
  to 25 degrees beyond the edge angle. The minimum for both the edge
  and vertical viewing angles is now 30 degrees.

## 2.3.1

- At night, draw building roof outlines and roof fills in a pale
  icy blue `(216, 231, 248)` so they stand apart from the warm road
  lights. The colour shifts gradually from the daytime white
  `(230, 237, 244)` while the Sun goes from -4 to -9 degrees, in step
  with the road and city lights. Building walls keep the daytime white.

## 2.3.0

- Refresh star positions every 15 seconds between the regular sky
  updates (default 60 seconds), so stars no longer jump several pixels
  at once on large windows. During twilight, the star refresh and the
  15-second sky-colour refresh happen together in a single redraw.
  With `--sky-update-interval` of 15 seconds or less, the regular sky
  updates already cover this.
- Reduce the pause on sky-colour and cloud updates: terrain, water,
  road lights, precipitation, and buildings are no longer redrawn
  when only the sky colour or clouds change, and the night-light glow
  is computed much faster. At 4K, a sky-colour update now takes about
  one sixth of the previous time.
- Draw stars 2-5 times faster with the same appearance, which helps
  most with many faint stars (for example `-V 10.5`). The first launch
  prepares the star renderer in the background while the splash screen
  is shown.

## 2.2.10

- Draw aircraft and satellites in rose pink `(255, 105, 180)` instead of
  purple. The brighter pink stays visible against the daytime sky, and
  small aircraft and satellite markers remain distinct from orange stars.
- Use `-a 0.5` in the README aircraft examples. The default stays at
  `0.0` (aircraft off).

## 2.2.9

- Draw building outlines and walls in a near-neutral white `(230, 237, 244)`
  instead of blue-white, matching zstarview-vr and balancing the sunlit
  Earth below the horizon.
- Draw each roof outline as a single crisp line. Nearby buildings no longer
  get the faint glow lines, and tall buildings no longer get thicker
  outlines. The thin roof fill and nearby walls are unchanged.
- Link to the zstarview-vr WebXR preview from the READMEs, and use
  cloud-free Mt. Fuji and Jungfraujoch views in the screenshot galleries.

## 2.2.8

- Cap the water-surface search radius at 64 km in the viewer and image exports.
- Refresh the screenshot galleries with new exports, including Atlanta and
  Maunakea, and remove Wizard Island.

## 2.2.7

- Keep building wall opacity consistent across the wall display radius
  (500 m by default). Walls still peak at 75% of the main outline opacity
  and fade during daylight.

## 2.2.6

- Fade nearby building walls with solar altitude in the viewer and image
  exports. Daytime walls use 5% of their peak nighttime opacity.

## 2.2.5

- Restore the maximum nearby wall opacity to 75% of the urban outline base
  opacity.

## 2.2.4 - 2026-12-03

- Inverted City omits nearby wall fills and shows inverted roof fills and
  outlines.
- Reduce the maximum nearby wall opacity from 75% to 50% of the urban outline
  base opacity.

## 2.2.3 - 2026-11-27

- The default `--urban-outline-wall-radius-km` is now 0.5 km (previously
  0.2 km). Explicit options and saved profile values still apply.
- Nearby walls are drawn only for buildings retained by the urban outline
  candidate limit, and farther walls use coarser patches.
- Wall drawing is faster when the view direction or window size changes.
  Walls are rasterized once in altitude/azimuth space and resampled for each
  view at a lower resolution, then smoothly enlarged.
- Building wall generation is much faster at dense sites (for example,
  about 38 s to 19 s for the urban layer at Tokyo Tower with a 500 m wall
  radius).

## 2.2.2 - 2026-11-25

- Cap nearby wall opacity at 75% of the urban outline base opacity.
- Keep roof outlines visible and omit the roof fill for buildings whose walls
  are drawn.

## 2.2.1 - 2026-11-25

- Draw stepped walls for nearby PLATEAU buildings with LOD2 roof surfaces,
  following the footprint of each roof level.
- Keep nearby building walls faintly visible at the outer display radius.
  The distance-based opacity falls from 100% at 10 m to 10% at that radius
  before applying the urban outline opacity.
- Export still images without clouds at locations outside supported
  satellite coverage. No extra command-line option is required.

## 2.2.0 - 2026-11-25

- **Breaking:** `zstarview-download-plateau-buildings` now uses subcommands:
  `prepare CITY_CODE...`, `list`, and `remove`. The `--city-code`, `--list`,
  `--year`, `--overwrite`, `--api-url`, `--catalog-url`, and
  `--min-building-height-m` options were removed. Replace
  `--city-code 32201` with `prepare 32201` and `--list` with `list`.
- PLATEAU caches are now kept as one directory per municipality,
  `plateau_buildings/<city-code>/`. Only one cache per municipality is read,
  so retired copies and other years are no longer drawn twice.
- A new PLATEAU cache replaces the existing one only after it has been built
  and verified; a failed or interrupted preparation keeps the previous cache.
  Older layouts and leftovers of the same municipality (such as
  `*.outdated-*` directories) are removed afterwards, after one confirmation
  that lists them. Backups are no longer created.
- Fix unnecessary re-downloads of up-to-date PLATEAU caches caused by
  comparing the catalog with retired cache metadata.
- `--input-zip` reconverts without confirmation when the ZIP matches the
  checksum recorded for the current cache, and `--keep-zip` now also keeps a
  ZIP given with `--input-zip`.
- `list` shows each directory as `current`, `legacy`, or `removable`;
  `remove --unused` deletes the directories that are not read.
- Migration: caches prepared with earlier versions (`<city-code>_<year>/`)
  keep working. Run `prepare` for a municipality to move an up-to-date cache
  to the new layout without downloading, and `remove --unused` to free
  space used by old `*.outdated-*` directories.

## 2.1.0 - 2026-11-25

- Draw translucent walls for nearby PLATEAU and Overture Maps buildings in
  the viewer and still-image exports. The default wall radius is 0.2 km;
  adjust it with `--urban-outline-wall-radius-km` or the startup dialog,
  and use `0` to disable walls.
- Align terrain and building rendering to the same observer ground elevation,
  avoiding shifts caused by differences in DEM sampling ranges.

## 2.0.3 - 2026-11-24

- Avoid drawing identical buildings multiple times when overlapping building
  caches or tiles contain the same records.

## 2.0.2 - 2026-11-23

- Limit `zstarview-export-image` starts to at least 60 seconds apart to reduce
  repeated external requests. Concurrent exports are unsupported; a warning
  is issued when an overlapping start is detected. For debugging,
  `--debug-ignore-export-cooldown` bypasses this check and warning.

## 2.0.1 - 2026-11-23

- The `zstarview-gui` startup dialog adds `Current location` and
  `Last location` to `Location source`, matching the command-line default
  (`auto`, then the last location, then `Tokyo`) and `last`. New profiles
  start with `Current location`.
- Fix a 2.0.0 regression where a place chosen with `Search results` in the
  startup dialog could be replaced by the IP-detected location at launch.
- Profiles saved before 2.0 no longer keep the old default
  `View center alt` of 90; they use the new default of 5. A removed theme
  name in an old profile falls back to the default theme. Older profiles
  keep their previous location source.
- Widen the startup dialog to fit its contents, so the tabs no longer need a
  horizontal scroll bar with larger desktop fonts.

## 2.0.0 - 2026-11-23

zstarview is now framed as standing on a glass Earth: the default view looks
toward the horizon, and the far side of the Earth shows through the ground.
This release changes several defaults and removes old options, so existing
command lines may need updating.

### Breaking changes

- The default view altitude (`-A`) is now 5 instead of 90 (zenith), so the
  viewer looks toward the sky near the horizon. Use `-A 90` for the previous
  zenith view.
- When the location argument is omitted, the current location is detected
  from the IP address (`auto`) instead of reusing the previous location. If
  detection fails, the previous location is used, then `Tokyo`. Use the new
  `last` location value to reuse the previous location explicitly. An
  explicit `auto` that fails is still an error.
- The `day`, `white`, and `black` themes are removed. `--theme` now accepts
  only `night` (the default), `transparent`, and `transparent-10` through
  `transparent-90`.
- Deprecated and compatibility options are removed and are now CLI errors:
  - `--urban-outline-feature-type` and `-b` /
    `--urban-outline-min-building-height-m` (already ignored).
  - `--sky-disc-style` (only `smooth` existed); the startup dialog no longer
    shows the field.
  - `--inverted-city`: use `--initial-display-mode inverted-city`.
  - Theme `translucent`: use `transparent`.
  - `--observer-height-m`: use `--height-add-m`.
  - `--akari-ir-bands-opacity`: use
    `--diffuse-sky-source akari --diffuse-sky-opacity VALUE`.
  - `-m` / `--enlarge-moon`: use `--moon-style sphere --moon-scale 5`.

### New features

- Add `--offline` to `zstarview` and `zstarview-export-image`, and an
  `Offline` checkbox to the startup dialog. Offline mode never touches the
  network:
  - Cached long-lived data (terrain, urban outlines, night lights, road
    lights, and water) is used when present, even past its refresh period,
    and skipped otherwise. Water is still drawn from the local sea mask, and
    missing terrain is treated as flat ground. `-B` uses cached building
    data only.
  - Aircraft, satellites, forecast precipitation, satellite clouds, tropical
    cyclones, meteor trails, and Moon/Sun hover images are turned off.
  - An omitted location uses the previous location, then `Tokyo`;
    `--place` uses only the place search cache, and object search uses only
    local catalogs.
  - Missing cached data is reported as information, not as warnings, and
    the status line shows `not cached`. `zstarview-export-image` saves the
    image without the missing layers.
  - The ephemeris file must already be cached; run once online first.

### Documentation

- Reframe the README around standing on a glass Earth, with a new hero
  image, and focus the PyPI README on installation.
- The screenshot gallery now shows the grid of location images directly;
  the older captioned screenshots were retired.

## 1.64.5 - 2026-11-22

- Brighten the Earth guide's daytime land and ocean colors for better visibility.

## 1.64.4 - 2026-11-22

- Reduce the time spent drawing diagonal cloud cutout marks while preserving
  their appearance.
- Reduce repeated solar altitude calculations when drawing the Earth guide;
  its appearance remains unchanged.

## 1.64.3 - 2026-11-22

- Make the daytime sky a calmer, slightly greener blue.
- Make the faint base color of the sky-color disc slightly greener and
  less blue. The sky no longer turns strongly blue when `--sky-opacity`
  is lowered, and the deep-night sky looks calmer.

## 1.64.2 - 2026-11-22

- Mark clouds with small clear holes instead of diagonal lines by default,
  so moderately thin clouds no longer look like clear sky. The 126 holes
  sit at fixed altitudes and azimuths: one at the zenith and the rest on
  seven rings around it, each ring rotated by the golden angle. They move
  with the sky when the view moves and keep their size on screen when the
  field of view changes. `--cloud-stripe` now accepts `holes[,RADIUS]`
  (default `holes,2`); the previous lines remain available as
  `cutout[,COUNT]`. A startup profile that already stores `cutout,16`
  keeps using the lines.
- Lower the default `--cloud-opacity` from 0.3 to 0.175.
- Brighten clouds at night by giving the light from the ground beneath
  them a minimum level, including where night-light data is dark or
  unavailable.

## 1.64.1 - 2026-11-22

- Show city lights on the night side of the Earth guide using bundled 2025
  VIIRS night-light data. The lights follow the Earth guide opacity and fade
  in through twilight; they are omitted in the simplified view while moving.
  Night-side coastlines now appear earlier through the same twilight range.

## 1.64.0 - 2026-11-22

- Redesign the below-horizon Earth guide. It now shows the far side of the
  Earth seen through the ground: the sunlit side is filled with land and
  ocean colors that brighten with the local solar altitude, the fill fades
  out through twilight to -18 degrees, and the night side shows thin white
  coastlines that appear from -12 degrees. Land within 500 km of the
  observer is not drawn, because it is squeezed against the horizon. While
  the view is moving or the window is being resized, only the coastlines
  are drawn.
- `--earth-guide-opacity` now sets the peak opacity of the sunlit fill
  directly; night-side coastlines use 0.8 times this value. The default
  changes from 0.028 to 0.25. A value saved in a `zstarview-gui` startup
  profile keeps its number, so an old 0.028 now draws an almost invisible
  guide; set it again in the startup dialog.
- Stop at launch with a message when urban outlines are enabled (the
  default, `-u 0.2`) and the `overturemaps` CLI cannot be found. Install
  `overturemaps`, or start with `-u 0` to run without urban outlines.
  `zstarview-gui` also shows the message in an error dialog.
- Fix a gap between the sky disc and the horizon after rotating the view
  with short arrow-key taps or from the context menu. The previous sky disc
  is no longer drawn under the new horizon while the sky for the new
  direction is being computed.
- Fix Geo-satellite clouds appearing shifted for a few seconds after
  rotating the view. They are hidden until they are redrawn for the new
  direction; if the redraw fails, the previous clouds are shown again.

## 1.63.0 - 2026-11-21

- Require Python 3.11 or later; Python 3.10 is no longer supported.
- Require Pillow 13 and filelock 4.2.1 or later, which fix security
  vulnerabilities reported against Pillow 12.x and filelock 4.2.0 and
  earlier.
- Draw clouds only with the voxel renderer. Remove the older shell cloud
  renderer together with `--cloud-mode` and `--cloud-missing-tint-opacity`;
  specifying either option is now an error. `--cloud-stripe` accepts only
  `cutout[,COUNT]`. Settings for the removed options in a saved startup
  profile are ignored.
- Stop downloading the Himawari B16 / GOES C16 companion band, which only the
  removed shell renderer used. Preparing clouds takes about 4 seconds less
  with cached satellite tiles, and the data passed to each cloud render is
  half as large.

## 1.62.15 - 2026-11-21

- Rotate the view by one step per drawn frame while an arrow key is held.
  Key repeats that arrive before the previous step is drawn are ignored, so
  the view turns smoothly in 5-degree steps instead of jumping several steps
  at once. The rotation speed now follows the frame rate.
- Fix `zstarview-export-image --hud time-of-day` placing the time-of-day
  marker at the bottom left; it is drawn at the top left again by default.
- Fix `zstarview-export-image --search ... --list`, which always failed
  instead of printing the matching candidates.
- Fix `--cloud-stripe width`, which failed with an error instead of drawing
  the clouds.

## 1.62.14 - 2026-11-20

- Speed up dark-sky star rendering. Regenerating the star layer after a view
  change is about 3-4 times faster (for example, about 216 ms to 54 ms at
  2560x1440 with the default magnitude limit), and redrawing unchanged stars
  takes about 1 ms. The rendered pixels are unchanged.
- Fix reuse of a stale star image after the field of view, viewport size, or
  star colors changed while the star positions stayed the same.
- Add minute-stepped PNG sequence export to `zstarview-export-replay` using cached native
  clouds, aircraft, ISS, and Horizons data. Recompute celestial rendering for each UTC minute,
  write a manifest and per-frame digest sidecars, and support preflight, partial output, selected
  HUD fields, and guarded resume. Use the normal CLI defaults for terrain, building outlines,
  Night Lights, and ridge glow from local caches. Geo-satellite clouds and several other overlays
  remain unsupported.
- Make replay place lookup match the normal GUI: search online first and
  use saved Nominatim results on transport failure. Successful searches
  replace the saved result for the same query, including changed coordinates.
- Match replay cloud and aircraft scopes by their cache-key precision so
  harmless differences below that precision do not discard a record.
- Match replay satellite display history to the GUI: use successful acquisition
  times to switch element sets and do not expire a displayed set by its TLE epoch.
- Report ISS and Horizons time ranges per object, including acquisition source
  and partial Horizons groups.
- Show common replay ranges relative to the report time in text output while
  keeping JSON ranges absolute.
- Reuse voxel preparation across consecutive replay frames that select the
  same cloud record. Render up to two cloud-record chunks in worker subprocesses
  by default; configure the bounded concurrency with `--jobs` (1-8).

## 1.62.13 - 2026-10-16

- Reduce the default diffuse sky opacity from 0.30 to 0.20 for Gaia and AKARI.

- Add `zstarview-export-replay --list-cache-ranges` to inspect retained
  cloud, aircraft, and satellite histories for an observing location. Report
  source/fetch timestamps, candidate minute ranges, gaps, and enabled-layer
  overlap in text or JSON using metadata only, without loading or validating
  large source payloads. Image sequence
  generation is not available yet.
- Keep replay cloud candidates from each acquisition until the next successful
  acquisition, avoiding gaps caused by source publication delays. Bound the
  final record to 30 minutes for native clouds or 60 minutes for Geo-satellite
  after acquisition.
- Retry live cloud acquisition after 5 minutes when a newly received
  observation is at least 30 minutes old. Return to the normal 10-minute
  interval when the same source timestamp repeats. Apply this to native
  clouds and Geo-satellite, preserving the normal retry interval on failures.

## 1.62.12 - 2026-10-14

- Fix "Invalid cloud stripe value" in the GUI startup dialog when using
  default voxel cloud settings or resetting to defaults.

## 1.62.11 - 2026-10-13

- Add a saved cache-history retention setting with a 24-hour default and a
  range of 1 hour to 30 days. Apply it to cloud, aircraft, satellite,
  Geo-satellite, and `--place` launch history.
- Keep current cloud, aircraft, and satellite data updating while viewing past
  sky times within the configured retention period; disable these live layers
  for older times.
- Add `--set-cache-retention-hours HOURS` to save the setting and exit. Report
  configuration read or save failures with an error and a nonzero exit code.
- Add `--initial-display-mode MODE` for all five GUI display modes, with short
  aliases. Preserve Landscape and simplified views when toggling Urban Outline;
  only Inverted City returns to normal when outlines are disabled.
- Limit observer-centered Himawari render tile selection to a 200 km radius
  to reduce cloud data downloads.

## 1.62.10 - 2026-10-10

- Add moonlight and directly upward ground-light illumination to voxel clouds,
  with solar and lunar horizon visibility adjusted for cloud-layer altitude.
- Isolate voxel cloud rendering in a worker process and keep cyclic garbage
  collection on the GUI thread to improve runtime stability.
- Link the timelapse preview directly to its GitHub attachment.

## 1.62.9 - 2026-10-08

- Show a timelapse preview image linked to the current GitHub video file.

## 1.62.8 - 2026-10-08

- Improve voxel cloud rendering performance and keep cloud styling consistent
  across the GUI, Geo-satellite, and image export paths.
- Refresh README screenshots and timelapse links; correct the documented cloud
  status and meteor trail settings.

## 1.62.7 - 2026-10-07

- Split every displayed Geo-satellite cloud cell into a 3-by-3 grid, interpolate cloud amounts from valid source pixels, and trace viewing and sunlight rays through the smaller cells using their actual path lengths.

## 1.62.6 - 2026-10-06

- Restore clouds after changing the view direction when sky calculations are
  busy or return a result for an earlier view.

## 1.62.5 - 2026-10-06

- Brighten the time-of-day marker with near-horizon sky colors and set its
  opacity to 0.7.
- Increase voxel cloud ambient lighting and subtract 0.09 from estimated cloud
  amounts before distributing them across cloud layers.
- Make Himawari cache cleanup handle concurrent file changes and expire old
  observations across timestamp directories.
- Replace the radial background gradient with opaque black beneath the sky and
  ground disc and black at 0.8 opacity outside it; preserve PNG alpha in
  `zstarview-export-image`.

## 1.62.4 - 2026-10-06

- Stagger sampled water surface rings radially by 5 cm within 200 m of the
  observer.

## 1.62.3 - 2026-10-06

- Increase the default number of voxel cloud cutout lines from 10 to 16.
- Replace Gaussian cloud-cell falloff with solid discs and apply mild local
  alpha softening across the eight neighboring raster pixels.

## 1.62.2 - 2026-10-05

- Improve aircraft and tropical cyclone label contrast with outlined text.
- Show satellite names only on hover, with matching text contrast in normal
  and fast rendering modes.

## 1.62.1 - 2026-10-05

- Support voxel rendering for the MET Norway Geo-satellite cloud source using
  estimated cloud allocation across fixed horizontal grids at 1–9 km.
- Update cloud and Geo-satellite documentation to match current behavior.

## 1.62.0 - 2026-10-05

- Improve voxel cloud lighting and night shading, and keep all stars above
  clouds. Add `--cloud-mode voxel|shell`, with cutout stripes for voxel clouds
  and halftone stripes for shell clouds.
- Reduce the twilight higher-order scattering contribution to 1.8 times its
  initial calibration.

## 1.61.4 - 2026-10-05

- Make cloud voxel rendering the default and retain stripe rendering as an
  explicit option. Use height-dependent satellite grids for each cloud layer,
  remove the cloud voxel threshold option, and set cloud and sky opacity
  defaults to 0.3.
- Cache cloud voxel rendering kernels across processes to reduce repeated
  rendering startup time.

## 1.61.3 - 2026-10-04

- Remove the extra width multiplier for sampled water surface rings so they use
  the same distance-based line width as water boundaries.
- Attenuate water surface waves more strongly so only nearby rings show
  noticeable vertical movement.

## 1.61.2 - 2026-10-04

- Refine water line styling with gradual distance-based width scaling and an
  opacity ramp from 20% at the nearest water line toward the configured value;
  add subtle, distance-faded waves to nearby surface rings in normal rendering.

## 1.61.1 - 2026-10-04

- Replace water surface dots with connected water lines that preserve sampled
  surface heights, and fade them from near to far using the terrain distance
  curve. Keep polygon outlines at their existing style; make sampled rings
  wider and more transparent, and omit polygon outlines in fast-mode.
- Set the default GMN meteor-trail candidate radius to 300 km and fade trails
  with distance: full through 100 km, then linearly down to half at 300 km.

## 1.60.0 - 2026-10-02

- Show Landscape view guides and solar-system labels when entering, then fade
  them while the pointer is outside, at an edge, or idle; moving it back into
  view restores them immediately.
- Keep the hamburger menu responsive by opening it without blocking the UI.

## 1.59.3 - 2026-10-02

- Speed up live cloud-cell rendering with Numba.

## 1.59.2 - 2026-09-23

- Fix missing Overture building outlines when the STAC catalog returns no
  matching features by retrying the download without STAC.
- Preserve populated building caches when a refresh returns no usable
  buildings, and retry empty caches after 30 days.
- Document how to remove individual damaged cache directories in the English
  and Japanese READMEs.

## 1.59.1 - 2026-09-22

- Fix terrain distance-band selection so secondary horizon ridges render at
  their own sampled positions.
- Fix incompatible mypy types across rendering and search paths.

## 1.59.0 - 2026-09-22

- No user-facing behavior changes; publish the next minor release version.

## 1.58.1 - 2026-09-13

- Clarify that the `Landscape view` display mode was previously named
  `visible objects only`.
- Improve export-image compatibility when optional meteor-trail settings are
  not present.

## 1.58.0 - 2026-09-12

- Add reverse cycling with `Shift+Space` for display modes.
- Add a **`Landscape view`** display mode that keeps scene layers such as
  terrain, water, buildings, and Earth guide while hiding labels and guide
  overlays.
- Document the new display mode in the English and Japanese READMEs.
- Tune sky and meteor overlay rendering.

## 1.57.7 - 2026-09-11

- Refresh documentation screenshots.

## 1.57.6 - 2026-09-07

- Run the normal `zstarview-export-image` cloud acquisition and alt/az-grid
  preparation in the existing cloud worker subprocess, starting it before the
  initial sky calculation to overlap the two workloads.

## 1.57.5 - 2026-09-07

- Fix `zstarview-export-image` meteor-trail rendering and expose its GMN trail
  options in the headless CLI.
- Centralize dynamic overlay rendering so satellites, aircraft, meteors, and
  tropical cyclones are drawn once without duplicate base-scene overlays.

## 1.57.4 - 2026-09-06

- Isolate tropical-cyclone data acquisition and polygon normalization in a
  supervised subprocess with stale-result validation, bounded artifacts, and
  limited retry after worker timeout or abnormal exit.
- Add runtime diagnostics for Python, GIL state, OS, process identity, app
  revision, and dependency versions, including the
  `zstarview-diagnose-runtime` command.

## 1.57.3 - 2026-09-05

- Serialize concurrent native astronomy work in the GUI to prevent crashes
  when GMN meteor processing overlaps with Skyfield planetary calculations.

## 1.57.2 - 2026-09-05

- Fix Python 3.10 compatibility in the cloud shell composite test.

## 1.57.1 - 2026-09-05

- Add Numba acceleration for night-light strength accumulation and cloud-grid
  scatter processing.

## 1.57.0 - 2026-09-05

- Remove the retired Atlas screenshot asset.
- Route GUI background work through window-owned application services and
  remove the process-global GUI worker-pool and native-lock dependencies.
- Group sky and cloud worker inputs into immutable, typed request objects so
  asynchronous tasks use stable snapshots and request metadata is promoted
  atomically.
- Consolidate mutable GUI display settings into `SkyWindowDisplaySettings`,
  and propagate canonical frame viewer data explicitly through rendering
  helpers and compositor boundaries.
- Remove disabled stellar-position interpolation and its obsolete cache and
  rendering paths.
- Move full-size normal-frame rendering off the GUI thread, with generation,
  request-key, and image-dimension validation to reject stale or incomplete
  frames during resize and view changes.

## 1.56.6 - 2026-08-29

- Tune night-light and ridge-glow colors toward the NASA Black Marble 2012
  palette, using warm white for city light and blue for ridge glow.
- Raise the default `--ridge-glow-opacity` from `0.04` to `0.08` to preserve
  ridge-glow visibility with the new tint.
- Raise the default `zstarview-export-image` external-layer timeout from
  `90` to `180` seconds to accommodate multi-band Himawari and GOES cloud
  acquisition, and cancel the cloud fetch when its export wait expires.
- Raise the default `zstarview-export-image` external-layer timeout from
  `90` to `180` seconds to accommodate multi-band Himawari and GOES cloud
  acquisition, and cancel the cloud fetch when its export wait expires.

## 1.56.5 - 2026-08-29

- Use the nearest current-time-centered 15-minute Open-Meteo precipitation
  forecast interval for the optional precipitation overlay.
- Keep precipitation mark endpoints aligned while allowing controlled horizontal
  overhang beyond the tile reference area.
- Orient precipitation marks toward the local screen-up direction, including
  radial orientation when viewing the zenith.

## 1.56.4 - 2026-08-28

- Add four bundled Earth guide geometry LODs selected by circular viewport
  radius at 350, 700, and 1050 px boundaries.
- Keep `fast_mode` on the lowest-resolution Earth guide data for responsive
  view changes and window resizing.

## 1.56.3 - 2026-08-27

- Lower the default cloud opacity from `0.11` to `0.07` after making
  cloud-shell compositing translucent.
- Composite cloud-shell opacity before shell compositing so overlapping shells
  remain translucent instead of opaque-overwriting one another.
- Use same-observation B16/C16 data as a bounded hint for cloud-shell
  redistribution while preserving the existing B13/C13 cloud amount.
- Clip the rendering difference to `0..30 K`, cap redistribution strength at
  `30%`, and fall back to B13-only when the companion band is unavailable.

## 1.56.2 - 2026-08-27

- Clip the diffuse sky, sky-colour disc, and cloud composite to the terrain
  horizon after full-resolution upscaling, with a soft boundary.
- Hide cloud overlays in simplified display modes while retaining stars and
  the other supported simplified-view elements.
- Remove the obsolete ground-tint option and its associated GUI, render, and
  Atlas configuration paths.
- Keep stars inside the sky disc during direct and cached/interpolated draws,
  and improve Earth guide line visibility.

## 1.56.1 - 2026-08-26

- Raise the default cloud opacity for `-c` / `--cloud-opacity` from `0.09`
  to `0.11`.

## 1.56.0 - 2026-08-26

- Render cloud altitude shells separately with phase-shifted halftone grids,
  per-shell tinting, and shell-aware compositing to reduce dot overlap and
  preserve cloud shading.
- Use uniform cloud dots whose quantized diameter represents cloud amount,
  and darken the underlying sky without restoring that darkness through the
  additive white-cloud pass.
- Raise the default cloud opacity from `0.05` to `0.18` for clearer cloud
  visibility.

## 1.55.4 - 2026-08-25

- Rename the user-facing infrared sky layer to Diffuse Sky and preserve more
  coordinate precision in HUD and location labels.
- Add an absolute asterism opacity option while retaining visibility-boost
  scaling for supporting overlays.
- Stabilize stars and asterisms during view changes by keeping the full star
  set and disabling celestial-position interpolation between snapshots.
- Coalesce high-frequency mouse-hover repaints to improve responsiveness in
  large windows.
- Raise the shared Gaia and AKARI diffuse-sky default opacity to `0.30`, and
  attenuate it when visible artificial-light layers are strongest.
- Treat sky opacity as overall display intensity, favoring luminance over
  proportional saturation growth at high values.
- Strengthen the upper-sky blue-hour multiple-scattering approximation,
  preserve more chroma at high sky intensity, and remove the independent
  empirical scattering RGB balance.

## 1.55.3 - 2026-08-23

- Improve precipitation marker visibility and distance-based sizing, and
  anchor each marker to the projected ground level.

## 1.55.2 - 2026-08-23

- Clarify shared diffuse-sky opacity and solar-fade symbol names so they no
  longer imply that Gaia uses AKARI-only logic.

## 1.55.1 - 2026-08-23

- Set the default Gaia and AKARI diffuse-sky opacity to a shared `0.15`.
- Remove unused local-clock opacity helpers that were not connected to the
  active rendering path.

## 1.55.0 - 2026-08-23

- Add a bundled Gaia EDR3 diffuse sky texture as the default all-sky
  background, with selectable AKARI fallback support.
- Add `--diffuse-sky-source` and `--diffuse-sky-opacity` to `zstarview` and
  `zstarview-export-image`, including the same source selection in the GUI
  startup dialog.
- Keep `--akari-ir-bands-opacity` as an AKARI compatibility shortcut and
  reject ambiguous combinations with the new diffuse-sky options.

## 1.54.10 - 2026-08-23

- Render precipitation as schematic tiles using nearby sunflower samples for
  a more coherent sky-wide precipitation pattern.
- Expand the faint-star interpolation mesh to improve coverage near the
  screen edges and reduce edge artifacts.

## 1.54.9 - 2026-08-17

- Apply the shared Rayleigh, aerosol, and ozone direct-light atmospheric
  transmission to NASA Dial-A-Moon hover images, warming low-altitude Moon
  imagery while preserving its source colour and eclipse appearance.
- Keep the mesh-warped faint-star surface at its internal render resolution
  until the final composition, reducing maximized-window interaction cost.
- Fix the faint-star mesh affine transform so stars rotate around the projected
  celestial pole instead of losing each triangle's translation component.
- Add a flat, phase-readable fallback for Dial-A-Moon rendering and apply the
  same atmospheric colour used by downloaded imagery.
- Add independent `--moon-style {marker,sphere,image}` and 1x-8x
  `--moon-scale` controls, while keeping `--enlarge-moon` as the sphere 5x
  compatibility shortcut and separating Moon rendering from `--bright-bodies`.
- Make the M key temporarily enable sphere 5x for the default Moon settings,
  or toggle a non-default configured Moon option off and back on. Ignore the
  removed `enlarge_moon` value in saved GUI launch profiles.

## 1.54.8 - 2026-08-17

- Tightened the VIIRS night-light glow equally in altitude and azimuth, and
  raised its default opacity from `0.14` to `0.22` for a more concentrated
  appearance. Its effective strength now follows the illuminated-roof activity
  curve with the five-percent daytime floor removed, leaving 95% of the
  configured opacity at full night strength and zero in daylight.

## 1.54.7 - 2026-08-17

- Smoothed star motion between sky-data updates with a local mesh transform,
  keeping bright stars, asterisms, labels, and twinkle effects aligned.
- Softened the outer edges of default halftone cloud dots with an
  approximately 2px alpha fade, without adding a separate outline.

## 1.54.6 - 2026-08-15

- Stopped artificial-satellite fetch work promptly when the application shuts
  down, including cancellation of in-progress Horizons sequences.

## 1.54.5 - 2026-08-15

- Removed Nominatim search terms, place names, and exact coordinates from
  operational logs while preserving them in the cache and saved location data.

## 1.54.4 - 2026-08-15

- Reported Overture Maps catalog and download failures as concise application
  warnings without exposing the subprocess traceback.
- Added a preflight check for PLATEAU temporary-filesystem space and simplified
  PLATEAU cache listing to use `--list` with external text filtering.

## 1.54.3 - 2026-08-15

- Kept Moon and Sun hover images in front of their cross markers for
  consistent hover rendering.

## 1.54.2 - 2026-08-15

- Keep the Sun hover image visible with a subdued solar-marker color when
  below-horizon atmospheric transmission would otherwise make it black.

## 1.54.1 - 2026-08-15

- Replaced the Sun hover image with time-addressable SDO/HMI Continuum
  imagery so historical display times show sunspots.

## 1.54.0 - 2026-08-15

- **Added asynchronous SDO/AIA 193 EUV imagery to the 5x Sun hover display,
  including observation-time labeling, caching, and stale-cache fallback.**
- Aligned the north-up solar imagery with the projected solar north direction
  for the observer and active screen center.
- Made the black background outside the solar disc transparent while retaining
  faint coronal emission, with a smooth transition across the solar limb.

## 1.53.0 - 2026-08-15

- **Added asynchronous NASA Dial-A-Moon imagery to the 5x Moon hover display,
  with disk masking, caching, and the existing rendered phase as a fallback.**
- Aligned NASA North Up Moon images with celestial north for the observer and
  active screen center.
- Refined the enlarged rendered Moon outline so its illuminated and dark limbs
  remain distinguishable across lunar phases.
- Fixed startup rendering getting stuck when the window was resized while the
  startup log overlay was visible; the resize is now applied after initial
  data loading completes.

## 1.52.6 - 2026-08-15

- Swapped the `A` and `P` GUI shortcuts so `A` toggles Aircraft, matching the
  CLI `-a` option, and `P` toggles Asterisms.

## 1.52.5 - 2026-08-15

- Synchronized dynamic-layer redraws to even calendar seconds, eliminating
  extra repaint bursts from independently updated planets, aircraft,
  satellites, and twinkle.
- Precomputed planet positions for the next display tick and stopped applying
  the fixed-star interpolation transform to directly calculated planets.
- Aligned the regular scheduler to one-second calendar boundaries and changed
  fast-mode recovery to an independent 1000 ms idle timer.

## 1.52.4 - 2026-08-15

- Added a session-only `Twinkle` item to the Layers menu, allowing star
  twinkle to be stopped and restarted without changing the startup candidate
  count; the item is unavailable when the configured count is `0`.
- Aligned the Layers menu, startup settings dialog, CLI help groups, and
  English/Japanese reference documentation around the Celestial, Atmosphere,
  Ground, and General categories.

## 1.52.3 - 2026-08-15

- Kept star-surface caches reusable across twinkle updates and batched twinkle
  target lookup, reducing representative 30-target lookup time from about
  `20.6 ms` to `0.8 ms` while keeping twinkle out of fast-mode rendering.
- Hid model-forecast precipitation lines during fast-mode viewport rendering.
- Lowered the default GMN meteor trail opacity from `0.7` to `0.5` and reduced
  the maximum trail body half-width from `2.0 px` to `1.75 px`.

## 1.52.2 - 2026-08-15

- Raised the default star twinkle candidate count from `10` to `30` and
  renamed the option to `--twinkle-count`.
- Renamed the internal twinkle implementation and aligned the CLI option
  groups and README reference files with the startup settings dialog.

## 1.52.1 - 2026-08-15

- **Added display-only star scintillation to the normal GUI, with configurable
  per-update candidate count via `--twinkle-count` (default: 10).**
- Kept scintillation disabled for Atlas and `zstarview-export-image`.
- Restyled GMN meteor trails as single tapered diamond-shaped marks with matching
  body and age-label colors; Atlas uses a near-black gray body for its white
  background.
- Raised the default GMN meteor trail opacity from `0.4` to `0.7` and increased
  the trail body width for better visibility.
- Restyled precipitation marks as dark-blue solid lines with thinner,
  light-blue square-ended dashes for better visibility across display sizes.

## 1.51.5 - 2026-08-14

- Added meteor-trail screenshots and descriptions to the English, Japanese, and
  PyPI README files, including context about the Perseid meteor shower.

## 1.51.4 - 2026-08-13

- Report the age range of the meteor trails actually displayed after the
  geographic filter and display-count limit.
- Raised the default GMN meteor trail display limit from 100 to 200 trails.

## 1.51.3 - 2026-08-13

- Fixed GMN meteor cache refreshes to use each file's `fetched_at_utc`
  six-hour TTL regardless of the date encoded in the GMN filename.

## 1.51.2 - 2026-08-13

- Moved `Inverted City` activation from the Layers menu into the `Space`
  display-mode cycle, skipping it when Urban Outline is unavailable.
- Added an `Inverted City [Space]` status indicator for the active mode.

## 1.51.1 - 2026-08-13

- Corrected `Inverted City` for elevated viewpoints so buildings already below
  the horizon remain below it instead of being reflected into the sky.

## 1.51.0 - 2026-08-13

- **Added the `Inverted City` GUI layer mode, which reflects building outlines,
  roof fills, and distant skyscraper outlines below the geometric horizon.**
- Kept `Inverted City` as a temporary GUI display setting; it is not persisted
  and is not available in `zstarview-export-image`.
- Kept all inverted-city building points at or below `alt=0°`, including when
  the observer is above the surrounding buildings, such as on a tower.

## 1.50.1 - 2026-08-13

- Lightened the GMN meteor trail and age-label color to a pale green while
  keeping the building-outline color unchanged.

## 1.50.0 - 2026-08-13

- Changed GMN meteor trails to use the latest available 24-hour observation
  window at or before the display time, and added its relative age range to
  the status line.
- Changed GMN meteor trails to retain and display the observation-time Alt/Az
  direction instead of following the fixed-celestial position as the display
  time changes.
- Limited the default GMN meteor trail display to the newest 100 observations,
  dropping older trails when a 24-hour window contains more records.
- Added `--meteor-trails-max-candidates` to adjust that display limit; `0`
  disables the limit.
- Added compact observation-age labels such as `-32h` at meteor trail starts;
  these labels intentionally do not participate in collision avoidance.
- Removed horizon-based filtering from GMN meteor trails; the geographic
  candidate radius is now `500 km` for a less horizon-heavy display.

## 1.49.1 - 2026-08-13

- Limited Open-Meteo forecast precipitation to real-time views, matching the
  existing cloud and tropical-cyclone time gating.
- Hid GMN meteor trails during fast-mode viewport rendering to keep interaction
  lightweight, while preserving the configured layer state.

## 1.49.0 - 2026-08-13

- Added Global Meteor Network observation trails, including cached daily-data
  loading, geographic and horizon filtering, fixed-celestial projection, and
  age-based fading over the previous 24 hours.
- Added the `--meteor-trails-opacity` option with a default of `0.4` and a
  Celestial-layer menu toggle. Setting the option to `0` disables GMN fetching
  and rendering for that run.
- Added GMN attribution and CC BY 4.0 licensing information to the bundled
  license and data-source summary.

## 1.48.5 - 2026-08-12

- Kept AKARI IR bands at the configured maximum opacity in simplified view,
  without the normal Sun-altitude fade.

## 1.48.4 - 2026-08-12

- Limited Road Lights processing to the nearest configured road candidates,
  added `--road-light-max-candidates`, and raised the default road-light
  opacity to `0.12` after visual review.

## 1.48.3 - 2026-08-12

- Clarified README screenshot descriptions and added common CLI startup
  examples for place names, view centers, aircraft, and forecast precipitation.

## 1.48.2 - 2026-08-12

- Added the observer's forecast precipitation to the center of the viewport as
  a distinct, bounded rain marker, while retaining the surrounding 48-point
  forecast display.
- Extended the precipitation streak intensity scale so heavy forecast rain
  retains useful visual differences up to 62 mm/h, while light rain remains
  visible with a single streak.
- Clarified that the Open-Meteo precipitation layer is a model forecast and may
  differ from the precipitation that actually occurs.

## 1.48.1 - 2026-08-12

- Split the viewer's bottom status display into fixed and dynamic rows, ordered
  the dynamic row as cloud, precipitation, tropical cyclone, satellite, and
  aircraft, shortened the Open-Meteo forecast label, and moved bottom-positioned
  observation info above the status rows to prevent overlap.

## 1.48.0 - 2026-08-12

- Added an opt-in Open-Meteo forecast precipitation overlay to the interactive
  viewer and image exporter. Rain is rendered as distance-faded blue streaks,
  with versioned confirmation of the Free API's non-commercial terms,
  Open-Meteo attribution, and the `-P` / `--precipitation-opacity` option.
- Reorganized `zstarview-gui` into `Observing Conditions`, `Celestial`,
  `Atmosphere`, `Ground`, and `General` tabs. Location, view, and time now use
  collapsible sections, and the City field is constrained to about three lines.
- Added a selectable, copyable `Licenses and Data Sources` dialog containing
  version-matched offline information, while retaining external links to the
  providers' current terms.

## 1.47.0 - 2026-08-11

- Softened the normal-viewer urban-outline blue-white from `(200, 225, 255)`
  to `(207, 229, 255)`, halfway back toward the previous palette.
- Reused fresh normal 2.5km or dedicated 0.15km Overture building caches for
  `--use-building-top`, downloading only missing small-cache feature types.
- Added optional display-only black/white tone compensation to `zstarview`,
  with shared numbered calibration patches in the CLI and GUI launcher,
  cached final-frame conversion, and uncorrected screenshots and volatile UI.
  Kept the device-specific options out of `zstarview-export-image` so exported
  images remain portable.
- Discarded scheduled image-export tasks that are at least three minutes late,
  with a warning that identifies the task, scheduled time, and delay instead
  of running overdue work as catch-up output.

## 1.46.6 - 2026-08-10

- Replaced local-clock visual profiles with Sun-altitude transitions for night
  lights, AKARI IR bands, the sky ambient floor, closed urban-outline roof
  fills, and Road Lights. Urban roof fills and continuous road light now also
  decrease after the Sun's minimum altitude, while outline and lamp-point
  visibility remain independent.
- Increased closed urban-outline roof-fill brightness by 20% without changing
  its Sun-altitude or post-minimum activity curves.
- Kept a subtle 5% floor for closed urban-outline roof fills during daylight.

## 1.46.5 - 2026-08-10

- Fixed fresh Road Lights API responses so successfully downloaded road data
  are returned and rendered immediately.
- Placed Road Lights against Copernicus DEM terrain in both the GUI and image
  exporter, using `DEM + 0.5m` for vehicle-light strokes and `DEM + 8m` for
  lamp points.
- Shifted the normal `zstarview` urban-outline color to a cooler LED-like
  blue-white `(200, 225, 255)` while retaining the Atlas gray palette.
- Reduced the density of orange Road Lights lamp points by increasing their
  spacing from approximately 120m to 240m.
- Softened sunset sky colors by restoring the atmospheric model's green-channel
  balance while retaining its slight red reduction.

## 1.46.4 - 2026-08-10

- Added 30-day Road Lights cache expiry, 5 km fallback after 10 km Overpass
  failures, and stale-cache reuse when refreshes fail.
- Updated Road Lights menu and startup-dialog regression tests.

## 1.46.3 - 2026-08-10

- Added the `-B` short option for `--use-building-top` to the main and
  `zstarview-export-image` command-line interfaces.
- Improved fast-mode interaction rendering by omitting water-boundary lines
  while retaining water points, and by preventing duplicate planet rendering.

## 1.46.2 - 2026-08-09

- Added Road Lights rendering to `zstarview-export-image`, reusing the GUI
  cache, geometry preparation, and rendering behavior. Road-light fetch or
  projection failures can be skipped when partial export output is allowed.

## 1.46.1 - 2026-08-09

- **Added the `Road Lights` overlay, which derives a stylized continuous road
  glow and approximately 120m-spaced lamp points from cached OSM major-road
  centerlines within the 0.5km–10km annulus. Added the
  `--road-light-opacity` setting, startup-dialog control, Layers-menu toggle,
  background loading, and cache/API status reporting.**
- Tuned Road Lights preparation and rendering: shared coordinate transforms,
  non-blocking shutdown, distance attenuation for distant roads, and a smooth
  lamp-point twilight fade from Sun altitude `0°` to `-4°`.
- Restored Sun, Moon, and planet cross gauges in `zstarview-export-image`
  output.

## 1.46.0 - 2026-08-09

- Moved Sun, Moon, and planet markers out of the base/present frame caches so
  the small solar-system marker layer is redrawn dynamically.
- Prevented the normal-size Moon marker from remaining underneath the hovered
  5x Moon, and kept the gauge cross visible for both enlarged display paths.
- Added a faint, thin white lunar limb around enlarged Moon rendering to make
  the new-Moon phase easier to see.

## 1.45.4 - 2026-08-09

- Added independent cloud-altitude shell fields so sunset tinting can be
  composited separately for the 3 km, 5 km, and 7 km cloud layers.
- Used the modelled solar-horizon sky colour for shell-specific sunset cloud
  tinting and reduced excessive green in low sunset sky colours.
- Updated sky-disc overlay tests for the antialiased circular clipping.

## 1.45.3 - 2026-08-07

- Added a phase-aware lunar outline for ordinary `--bright-bodies outline`
  rendering, drawing only the illuminated outer limb and terminator arc.
- Kept the enlarged and hover Moon rendering as a detailed filled phase image
  and prevented duplicate hover crosshairs.

## 1.45.2 - 2026-08-07

- Refreshed the sky-color disc independently near twilight while keeping star
  updates on the normal sky-update interval.
- Reduced sky-disc rendering cost and memory use with lower internal
  resolution, fewer solar-path samples, and chunked NumPy processing.
- Smoothed the final sky-disc edge with an antialiased circular clip.

## 1.45.1 - 2026-08-06

- Fixed the RGB scattering coefficients used by the sky model to the
  representative-wavelength formulation documented in the rendering design.

## 1.45.0 - 2026-08-06

- **Bundled a compact global CAMS EAC4 monthly AOD550 climatology for
  regional and seasonal aerosol effects without runtime API credentials or
  network access.**
- **Applied the bundled aerosol values to the Rayleigh/Mie sky-scattering
  pipeline** and used a 0-to-10-degree solar-horizon color average for the
  time-of-day marker.
- Added CAMS source, licence, attribution, and modified-data notices to the
  README files and bundled asset metadata.

## 1.44.1 - 2026-08-05

- Reduced the PyPI source distribution by excluding repository-only `docs/`
  content from the sdist while retaining the package README files.

## 1.44.0 - 2026-08-05

- **Made the OpenSky aircraft overlay opt-in: it is disabled by default and
  requires an explicit positive `-a` / `--aircraft-opacity` value to enable
  requests and rendering.**
- Documented the OpenSky request scope, conservative five-minute refresh
  interval, short-lived local caching, and identifying HTTP User-Agent in the
  English and Japanese README files.

## 1.43.4 - 2026-08-05

- Tuned the AKARI infrared display for the refreshed screenshot examples,
  including the creative-Hubble palette, gamma and highlight compression.
- Moved AKARI display tuning constants into a shared constants module and
  reduced the night-sky ambient background contribution.
- Hardened cached overlay updates and saved aircraft diagnostic frames at
  one-minute intervals.
- Removed the star-pixel Gaussian blur and refreshed the screenshot gallery.
- Added localized README timelapse examples and aligned AKARI band descriptions.

## 1.43.3 - 2026-08-02

- Faded water surfaces hidden behind nearer, higher terrain during normal
  rendering. Kept terrain-dependent water alpha in runtime memory and skipped
  the extra calculation during fast viewport-interaction rendering.

## 1.43.2 - 2026-08-02

- **Improved offline handling for satellite, aircraft, tropical cyclone, DEM,
  and water overlays.** Reused valid caches where possible, hid unavailable
  layers without traceback-style UI output, and retained partial DEM caches
  when adjacent tiles were unavailable.

## 1.43.1 - 2026-07-31

- Applied the local-time artificial-light activity curve to AKARI IR bands,
  with a default effective opacity range of `0.05` to `0.10`.

## 1.43.0 - 2026-07-31

- **Refreshed the bundled GeoNames and IAU star-name snapshots.**
- **Regenerated the bundled star catalogs from Hipparcos I/311 with the
  optional Tycho-2 I/259 supplement;** retained the legacy I/239 input for
  catalog-generation compatibility.

## 1.42.0 - 2026-07-30

- **Added `--temp-dir` to `zstarview-download-plateau-buildings`** so large
  CityGML downloads and extraction can use a filesystem with sufficient free
  space instead of the system temporary directory.
- Added actionable error guidance for temporary-filesystem exhaustion and
  documented the recovery command in the English and Japanese README
  troubleshooting sections.

## 1.41.3 - 2026-07-30

- **Added a smooth local-time deep-night profile for artificial-light layers,
  reducing night-light intensity around 02:00–04:00 while keeping edge/ridge
  glow and building outlines independently readable.**
- Made closed roof-polygon fills follow the night-light reduction; the fills
  may disappear in deep night while building outlines remain visible.
- Added time-dependent AKARI IR bands opacity, with a default effective range
  of `0.10` during ordinary night to `0.15` around 02:00–04:00. The
  `--akari-ir-bands-opacity` value now represents the deep-night maximum.
- Added a matching sky-disc ambient floor transition from RGB `[1, 2, 5]`
  to `[2, 4, 10]` and tuned the AKARI display gamma to `0.35`.
- Added regression coverage for the time-dependent sky, night-light, AKARI,
  and roof-fill behavior.

## 1.41.2 - 2026-07-30

- Changed the time-of-day marker's solar-direction sky-color sample altitude
  from 20 degrees to 0 degrees.

## 1.41.1 - 2026-07-29

- Clarified transparent-window border behavior so the resize grip remains
  owned and rendered by the dedicated resize-grip widget.

## 1.41.0 - 2026-07-29

- **Replaced empirical daytime sky-color tuning with spherical-Earth
  Rayleigh and aerosol Mie scattering, including a broader sunset
  transition.**
- **Added the creative Hubble palette for the molecular-cloud overlay** and
  documented the AKARI source attribution.
- Moved the exported time-of-day marker to the upper-left corner.
- Fixed the duplicate resize-grip line in the lower-right corner.

## 1.40.2 - 2026-07-29

- Switched the AKARI IR bands overlay to the JWST-inspired display palette.
- Increased the AKARI overlay gamma lift to `0.5` while retaining the HSV V-value compression.

## 1.40.1 - 2026-07-28

- Reduced AKARI IR bands rendering work by generating the overlay at one
  quarter of the final width and height, then applying smooth upscaling for
  the final image and `zstarview-export-image` output.

## 1.40.0 - 2026-07-28

- **Added a reversible AKARI infrared color palette switch, with the AKARI
  blue/green/red mapping as the default and a JWST-inspired palette available
  for comparison.**
- **Raised the default `--akari-ir-bands-opacity` from `0.1` to `0.15`.**

## 1.39.3 - 2026-07-28

- Extended the sunset transition from `-2°..2°` to `-1°..4°` and added a
  restrained yellow tint to the solar-direction glow as the Sun rises through
  `4°..12°`.
- Blended the solar glow as 70% additive light and 30% target-color replacement
  so sunset hues remain visible at stronger sky opacity settings.
- Made the weak all-direction horizon haze shift toward the sunset RGB as the
  Sun descends, while keeping its base strength unchanged.

## 1.39.2 - 2026-07-28

- Tuned the solar glow toward a whiter additive light and strengthened the
  sunset color near the horizon.

## 1.39.1 - 2026-07-28

- Added the solar-direction sky-color marker to the regular viewer, including
  twilight color handling and HUD-aware corner placement.
- Removed the decorative outer border from the frameless window chrome while
  retaining the menu control.

## 1.39.0 - 2026-07-26

- **Added `--list-schedule` (with `--list` as an alias) to the export-image
  schedule runner. It lists the next occurrence of each task in time order and
  exits without starting the scheduler.**
- **Retired the urban-outline feature-type and minimum-building-height tuning
  controls from the documented CLI and the initial GUI settings dialog.
  Existing CLI invocations remain compatible but now warn and use the active
  defaults.** Use `--urban-outline-max-candidates` for outline performance
  tuning.

## 1.38.2 - 2026-07-26

- Set the minimum sampling distance for inland-water dots, including rivers and
  lakes, to 5m.

## 1.38.1 - 2026-07-26

- Extended `zstarview-download-coastline --all` to download the optional global
  25m water-mask ZIP in addition to all coastline columns.
- Added `zstarview-download-coastline --water-25m` for explicit 25m water-mask
  downloads, with manifest and SHA-256 verification and a versioned cache.
- **Added optional 25m water-mask sampling for the nearest 250m, with a 50m
  minimum sample distance and fallback to the bundled 125m tiles.**

## 1.38.0 - 2026-07-26

- Fixed coastline cache replacement after an interrupted download leaves a non-empty column directory.
- Prevented the coastline reader from using a cache without a completed `READY` marker.
- Added per-column download progress and extraction status messages to `zstarview-download-coastline`.
- **Added `zstarview-download-coastline` for selecting and downloading
  coastline vector data by longitude range from the GitHub Release cache.**
- Added manifest, SHA-256, safe ZIP path, and atomic per-column cache installation checks.

## 1.37.6 - 2026-07-26

- Refreshed the bundled 125m, 250m, and 500m water-mask tiles from the updated OSM Water Polygons source.
- Added preparation tooling for the separately distributed coastline vector Release assets.

## 1.37.5 - 2026-07-25

- Fixed night-light altitude placement at elevated observation sites by using the observer's absolute elevation instead of treating the added observer height as an elevation above sea level.
- Raised the default `--night-light-opacity` from `0.1` to `0.16` so the overlay is easier to distinguish at startup.
- Added the `-s` short option for configuring sky opacity.
- Refined sky-color gradients and added warmer low-horizon haze for more natural dawn and dusk views.
- Preserved Geo-satellite cloud overlays when the viewing direction changes.
- Improved night-light rendering at elevated observation sites and added a night-light boundary scanner.
- Covered the sky-disc field-of-view edge to avoid visible gaps.

## 1.37.4 - 2026-07-20
- Bumped the package version to `1.37.4`.

## 1.37.3 - 2026-07-20
- Added read-only `--list` support to `zstarview-download-plateau-buildings` for listing valid PLATEAU caches by municipality code, dataset year, and saved path.
- Added `--jsonl` output for detailed cache metadata and `--city-code` filtering in list mode.
- Documented the cache listing workflow in the English and Japanese READMEs.

## 1.37.2 - 2026-07-19
- Disabled star-position interpolation when `--sky-update-interval` exceeds 90 seconds.
- Aligned the interpolation midpoint and range with the configured update interval, so 90-second updates use a midpoint at 45 seconds and a `+/-45` second range.

## 1.37.1 - 2026-07-19
- Removed unused production helpers and obsolete internal cache code identified during the production-function audit.

## 1.37.0 - 2026-07-19
- Set the regular `zstarview` projected edge FOV default to `90` degrees and the shared content FOV default to `115` degrees.
- Kept Atlas at its dedicated `90`-degree edge FOV and `110`-degree content FOV defaults.

## 1.36.6 - 2026-07-18
- Darkened the below-horizon ground reset color to `(18, 18, 18)` consistently across themes while preserving theme-specific opacity.

## 1.36.5 - 2026-07-18
- Corrected `zstarview-atlas --help` to show the Atlas-specific Vmag default (`4.0`) and catalog limit (`6.0`), while keeping the regular `zstarview` help unchanged.

## 1.36.4 - 2026-07-18
- Added Atlas bright-star diamond markers with subdued dark contrast and tuned colored-marker opacity for clearer white-background presentation.
- Added dark outlines around Atlas planet discs, changed the Atlas Sun marker to the same full-size cross gauge as `zstarview`, and kept the Moon phase rendering unchanged.
- Improved `zstarview-download-plateau-buildings` handling when a requested batch has no available building tiles, and clarified PLATEAU data availability and disclosure documentation.
- Updated the ClickPy download badges and links in the English and Japanese README files.

## 1.36.3 - 2026-07-17
- Tuned the sky-color disc toward a cooler, bluer appearance at high Sun altitudes and a stronger red-orange appearance near the horizon.
- Reduced haze blending, softened the sunset tint in the exact solar direction, and documented the sky-disc color factors and processing order.

## 1.36.2 - 2026-07-16
- Improved `zstarview-download-plateau-buildings` handling of HTTP 404 catalog responses so the CLI reports that PLATEAU building data may not be available for the municipality instead of showing a traceback.

## 1.36.1 - 2026-07-16
- Added the urban-outline source and final outline count to `zstarview-export-image` PNG metadata under `extra.urban_outline`.

## 1.36.0 - 2026-07-16
- **Added optional PLATEAU building-cache preparation and runtime source
  selection, with Overture Maps fallback when no completed PLATEAU cache
  covers the observation area.**
- Extended `zstarview-download-plateau-buildings` to accept municipality code ranges and comma-separated code lists.
- Added catalog-based PLATEAU cache update detection when the preparation CLI is run.
- **Added PLATEAU LOD1 building roof outlines and experimental LOD2
  `RoofSurface` outlines for more recognizable three-dimensional
  silhouettes.**
- Merged shared edges from nearby-height LOD2 roof surfaces and increased the merging tolerance with distance, reaching 3m at 3km and beyond.
- Added PLATEAU data-source labels to the urban-outline status display.

## 1.35.3 - 2026-07-14
- Restored `width,50,0.85` as the default cloud-stripe style for the regular viewer and CLI.
- Raised the default cloud opacity from `0.06` to `0.10` for clearer visibility across displays.
- Added the optional `width-quantized` cloud-stripe mode with five width levels, gaps at width transitions, and round line caps.

## 1.35.2 - 2026-07-14
- Improved Atlas compass-direction labels with a restrained gray color and medium font weight so they remain readable near the horizon line.
- Improved `zstarview-atlas` text readability with white outlines on labels, the fixed HUD, and the status line.
- Added a sun-altitude-based blue/orange/dark-gray right-isosceles triangle marker at the HUD-free left corner in `zstarview-atlas`, with an orange horizon transition for sunset-like readability.
- Thickened the artificial-satellite cross cursor in `zstarview-atlas` to match the visual weight of the aircraft overlay lines.
- Made Atlas simplified views hide the ground fill and urban outlines, and added named-star labels to the labels-enabled simplified view.
- Clarified the simplified-view status text as `Simplified: no labels [Space]` and `Simplified: with labels [Space]`.
- Split the Atlas and regular zstarview render pipelines while keeping shared rendering primitives in the common pipeline.
- Restored `width,50,0.85` as the default cloud-stripe style so cloud visibility does not depend as strongly on display contrast.
- Raised the default cloud opacity from `0.06` to `0.10` for clearer visibility across displays.

## 1.35.1 - 2026-07-12
- Raised the default cloud, night-light, and ridge-glow opacities slightly so these faint overlays remain visible on displays with limited color reproduction.

## 1.35.0 - 2026-07-11
- **Adopted the 2025 annual VIIRS Nighttime Lights VNL v2.2 product from the
  Earth Observation Group (EOG) for the night-light overlay.**
- **Documented distribution of the converted GeoTIFF through GitHub Releases
  instead of bundling the large raster data in the PyPI package.**
- Added the EOG attribution, change notice, source citation, and CC BY 4.0 licensing requirements for the redistributed night-light product.
- Added manifest and per-tile SHA-256 verification, atomic cache installation, and lazy download of only the tiles needed around the observation area.

## 1.34.0 - 2026-07-11
- **Added `zstarview-atlas`, a parchment-inspired white-background GUI entry
  for clouds, bright stars, planets, aircraft, satellites, and geographic
  helper layers.**
- **Added the Atlas presentation with black labels, sky-color rendering
  disabled by default, blue-gray cloud tinting on white, and a light-background
  star path** that skips stars below 1 px apparent diameter while drawing star
  outlines before colored bodies.
- Added Atlas-specific rendering for DSO and asterism outlines, Earth guides, cloud stripes, observation HUD information, and opaque startup-log backgrounds for improved readability on the white map surface.
- Added a shared OpenSky aircraft fetch lock and rate-limit marker so multiple GUI instances do not multiply aircraft requests across different observation areas.
- Kept `zstarview-export-image` outside the GUI shared rate-limit skip so explicit single-shot captures can still fetch aircraft data, while respecting the shared fetch lock.
- Refactored night-light profile inputs and processing helpers without changing the existing user-facing layer controls.

## 1.33.0 - 2026-07-05
- **Changed tall-window sky-disc geometry so portrait layouts keep the disc
  centered, allow the edge FOV to extend beyond the left/right window edges,
  and blend toward a content-FOV height fit only by `1:2` and taller aspect
  ratios.**
- Kept GUI rendering, export-image rendering, worker payload validation, and hover lookup on the same edge/content FOV geometry.
- Normalized `content_fov_deg` so it never falls below `edge_fov_deg`, preserving the projection scale invariant across direct viewer/projection construction paths.

## 1.32.13 - 2026-07-04
- Kept aircraft labels hidden in fast mode so the rapid refresh path stays uncluttered during interaction.
- Tuned the halftone cloud overlay to use a slightly larger dot base, proportional grid spacing, and an expanded content FOV so edge clouds stay visible a bit more consistently.

## 1.32.12 - 2026-07-03
- Reworked aircraft overlays into local-plane ribbon polygons, with a fallback polyline when the ribbon collapses, so nearby aircraft tracks read more like swept shapes than thick lines.
- Simplified the aircraft ribbon stroke width to a fixed thin outline, keeping the filled ribbon visually dominant.
- Kept the aircraft and palette sample colors aligned with the current runtime accent set while the aircraft presentation was being tuned.

## 1.32.11 - 2026-07-02
- Added `zstarview-install-overturemaps-exe-cli` as a copy-only staging helper for Windows `overturemaps` release executables, and taught the Overture import path to prefer a staged cache executable before falling back to `PATH`.
- Clarified the Arm64 Windows installation flow in the English, Japanese, and PyPI-facing READMEs so users can stage a Windows x64 `overturemaps` executable when Arm64 wheels are unavailable.
- Reduced wait-log frequency in `zstarview-export-image-schedule-runner` so it logs once when it starts waiting and then every 15 minutes instead of every minute.

## 1.32.10 - 2026-06-30
- Fixed the GOES CMI loading path so the worker no longer crashes while opening downloaded GOES files with CF time decoding enabled.
- Added `zstarview-diagnose-cloud-source` as a worker-oriented diagnostic CLI for cloud-source failures, with isolated output-dir handling, structured diagnostics, and `--source-file` support for already-downloaded GOES files.

## 1.32.9 - 2026-06-29
- Reworked internal GUI render-state transport so the live view and off-screen image rendering share a clearer render-input flow, with no intended visual behavior change.

## 1.32.8 - 2026-06-29
- Kept aircraft callsign labels visible in the GUI fast interaction frame so the live view no longer drops them while the window is refreshing.
- Saved the `aircraft-ready` debug screenshot from the final composited frame so the capture now includes the same overlays and labels shown on screen.

## 1.32.7 - 2026-06-29
- Added debug-level GOES cloud-download tracing so intermittent worker failures can be isolated more easily without changing the normal status display.

## 1.32.6 - 2026-06-27
- Restored the default `--night-light-opacity` value to `0.04` and `--ridge-glow-opacity` to `0.03`, with the CLI, GUI, render defaults, tests, and docs aligned to the runtime behavior.

## 1.32.5 - 2026-06-27
- Raised the default `--ridge-glow-opacity` value to `0.06` and aligned the CLI, GUI, render defaults, and documentation with the new default.

## 1.32.4 - 2026-06-27
- Added the `Square Window` menu toggle so the client area can be corrected to a square using the shorter side after resize interactions.
- Kept the resize interaction responsive by deferring the square correction until the fast-mode to normal-render transition, and suppressing the correction while a resize drag is still in progress.
- Updated the menu wording and hierarchy in the GUI docs to match the current File / Search / Layers / View Direction layout.

## 1.32.3 - 2026-06-27
- Simplified the GUI redraw flow so cloud source-ready no longer triggers an immediate repaint, which keeps the visible update tied to the later projection-ready step instead.
- Applied the same silent source-ready policy to the Geo-satellite path, and allowed it to reuse a cached raw image from a previous launch before rebuilding the visible overlay.

## 1.32.2 - 2026-06-27
- Aligned the asterism and DSO hover stroke widths at `2.2` so both hover outlines read a bit lighter and match each other more closely.

## 1.32.1 - 2026-06-25
- Tightened the halftone cloud overlay so the grid spacing now has a 20 px minimum, keeping small windows from turning the cloud field into a dense blob.
- Kept the halftone outline pass removed, so the cloud rendering stays cleaner while preserving the cloud positions.
- Aligned the GUI cloud-stripe startup default with the CLI default so both now start in `halftone,40,1.7`.

## 1.32.0 - 2026-06-25
- Added PNG metadata to `zstarview-export-image` output so exported PNGs now carry the app version and HUD-related information, with optional `--place` and `--search` resolution details available to tools such as `exiftool`.
- Kept the export-image metadata format versioned as `zstarview.export-image-metadata.v1` so future readers can distinguish compatible payloads from later schema changes.
- **Added a halftone cloud-stripe mode and made `--cloud-stripe halftone` the
  default** so cloud overlays now render as quantized halftone circles and
  chains unless overridden.

## 1.31.18 - 2026-06-25
- Added a 120-second default timeout for Overture Maps building downloads used by the urban outline layer. It is exposed as `--urban-outline-download-timeout-seconds` on the `zstarview`, `zstarview-gui`, `zstarview-debug`, and `zstarview-export-image` CLIs, and as `download_timeout_s` in `UrbanOutlineController`. This prevents the GUI/CLI from waiting indefinitely when the `overturemaps` subprocess stalls.

## 1.31.17 - 2026-06-24
- Fixed `zstarview-export-image` so aircraft and satellite overlays now render in exported images; the internal `time_obj` field was left unset, causing both `draw_aircraft_overlay` and `draw_satellite_overlay` to silently skip rendering.
- Changed the frameless-window "Fit to Screen" action to scale the client area to 90% of the available screen geometry instead of 100%, leaving a small margin around the window while still preserving the aspect ratio.

## 1.31.16 - 2026-06-21
- Made the night-light and ridge-glow spread shrink with distance so nearby glow stays broad while far glow tightens more gradually.
- Increased the altitude sampling resolution for night-light profile generation and added draw-time cropping of inactive altitude rows in the compositor to keep fullscreen glow rendering faster.

## 1.31.15 - 2026-06-21
- Raised the default opacity for `--night-light-opacity` to `0.06` and
  `--ridge-glow-opacity` to `0.03`, keeping the CLI defaults aligned with the
  GUI startup values.
- Kept night-light opacity flowing through the GUI startup and export paths so
  the renderer now treats a fully disabled night-light layer as disabled during
  startup work as well.

## 1.31.14 - 2026-06-20
- **Added a dedicated `--ridge-glow-opacity` control and kept ridge glow
  wired through the GUI, export, and startup render paths as a separate layer
  from night light.**
- Tuned the glow defaults to `--night-light-opacity 0.04` and `--ridge-glow-opacity 0.02`, and kept the shared glow warmup path enabled when either visible layer is active.
- Hid the tropical cyclone overlay for time-shifted views so live cloud, aircraft, satellite, and cyclone overlays now follow the same real-time gate.

## 1.31.12 - 2026-06-20
- Reduced the cost of night-light and ridge-glow profile generation by precomputing terrain visibility thresholds and reusing the azimuth glow kernel across accumulation passes.
- Kept the compositor behavior unchanged while cutting the profile-generation path from about one minute to about six seconds in the reported case.

## 1.31.11 - 2026-06-20
- Removed the background mouse-press simplified-view override, so simplified view now switches only through `Space`.
- Kept the three-state simplified view cycle in place, including the label-free and label-enabled modes.

## 1.31.10 - 2026-06-20
- Separated the night-light and ridge-glow opacity controls so the base night-light layer and the additive ridge glow can be tuned independently.
- Cleaned up the compositor wiring around the glow layers and updated the public docs to match the current split-layer behavior.

## 1.31.9 - 2026-06-17
- Split the night-light and ridge-glow mask cache away from the full-frame compositing cache, so glow reuse is handled independently from unrelated frame invalidations.
- Kept the full composited frame cache in place, preserving the existing reuse behavior for the rest of the scene.

## 1.31.8 - 2026-06-16
- Softened the cloud warm-threshold blend so local brightness-temperature samples only nudge the equatorial reference, reducing overly aggressive cloud attenuation in scenes where the local view is cooler.
- Kept the warm-threshold update shared across the common cloud render path, so the gentler blend applies consistently to current cloud overlays.

## 1.31.7 - 2026-06-16
- Recolored Sun, Moon, and planet labels with body-derived hues blended toward white, keeping the object identity while reducing the visual clutter of the raw marker colors.
- Applied the same white-blended treatment to simplified-view named-star labels shown in the Space-toggled label mode.

## 1.31.6 - 2026-06-16
- Reworked simplified view into a three-state cycle with `normal`, `simplified view (no labels)`, and `simplified view (labels)`, while keeping background mouse press as a temporary return-to-normal gesture from the simplified states.
- Added fixed-position simplified labels for named stars and artificial satellites, and kept the hover-only satellite label path separate so the two label styles do not duplicate each other.

## 1.31.5 - 2026-06-15
- Added a small screen-fixed noise modulation to the GlowMask alpha path so the night-light glow and ridge glow read as slightly rougher instead of perfectly smooth.
- Kept the noise deterministic at screen resolution so the texture stays stable from frame to frame.

## 1.31.4 - 2026-06-14
- Widened the cloud warm-threshold reference from a single equator line to a `+/-5°` equatorial belt, which makes cloud amount estimation more robust and reduces overbright cloud renders in scenes like Uyuni.
- Kept the Himawari tile selection in sync with the wider reference belt so the warm-threshold sampling and source selection stay aligned.

## 1.31.3 - 2026-06-14
- Forced the `overturemaps` child process to run with `PYTHONUTF8=1` so Windows builds are less likely to fail on non-ASCII building properties during urban-outline downloads.

## 1.31.2 - 2026-06-13
- Restored the `--night-light-opacity` default to `0.07`.
- Made the urban outline overlay fill closed roofline loops with a faint interior fill, and suppressed fills for clipped or very small projected fragments.

## 1.31.1 - 2026-06-13
- Fixed a startup crash in the GUI cloud toggle setup by initializing the cloud-disc handle before the toggle-support check runs.

## 1.31.0 - 2026-06-13
- Added a press-pending simplified display mode that hides clouds, night-light glow, Earth guide, secondary ridges, water, and urban outlines while keeping hover labels available.
- Kept the main terrain horizon visible in press-pending mode and reduced its line width to better match the fast interaction view.
- Replaced the earlier timed `star-focus` wording with the new press-state-driven behavior and fixed a Qt drag-exclusion warning in the window drag path.

## 1.30.8 - 2026-06-13
- Raised the default opacity for the `--night-light-opacity` and `--ridge-glow-opacity` CLI options so the night-light glow and ridge glow are easier to see at startup.
- Updated the CLI docs and startup assertions to match the new defaults.

## 1.30.7 - 2026-06-13
- Clarified tropical cyclone empty-data handling so the overlay now shows `TC none` when the service returns an empty collection, while keeping the expected no-observation warning at `WARNING` level.

## 1.30.6 - 2026-06-12
- Cleaned up internal ridge-glow, window-render, and test harness plumbing around unused arguments and dead helpers. No user-visible behavior change.

## 1.30.5 - 2026-06-12
- Treated an empty tropical-cyclone observed-position feed as a normal no-storm state, so the overlay now clears quietly instead of logging a warning.

## 1.30.4 - 2026-06-12
- Made `zstarview-export-image` warn and continue when cloud rendering is unsupported for the selected export region, so Europe-band observers can still export a scene without an unexpected hard stop.
- Kept the Geo-satellite cloud path available for Europe-band exports when `--geo-satellite true` is explicitly enabled.
- Avoided inserting unsupported cloud imagery implicitly when the Geo-satellite flag is omitted.

## 1.30.3 - 2026-06-12
- Blended the sky-glow color from the sky-disc horizon sample and the night-light base tone so the glow stays visible even when the night sky disc is nearly black.
- Kept the closest night-light glow band anchored at ground level so the nearest glow ring remains visible instead of collapsing away.
- Added a sky-glow color override hook so the night-light renderer can accept a custom glow color source without duplicating the band drawing logic.
- Updated the public specification and design notes to reflect the current sky-glow color source and versioned user-agent strings.

## 1.30.2 - 2026-06-09
- Unified outbound `User-Agent` strings so external HTTP requests now identify `zstarview/1.30.2` with a short service suffix.
- Updated the public specification and internal design notes to list the current outbound API identifiers and version-reading rule.

## 1.30.1 - 2026-06-07
- Aligned `zstarview-export-image` water-overlay generation with the GUI path so inland water no longer gets refit against a fresh DEM during export.
- Tightened the export-image terrain-horizon scan density to reduce narrow-sector ridge misses in export output.

## 1.30.0 - 2026-06-06
- Simplified tropical cyclone summary text so multiple storms now show only the count, keeping the overlay label compact.

## 1.29.14 - 2026-06-06
- Inland water polygons without explicit `ele` or `water_level` now use DEM-backed ground height in `zstarview-export-image`, so lakes and rivers follow the sampled terrain height instead of the observer-ground fallback.

## 1.29.13 - 2026-06-06
- Fixed the `--window-frame window` startup path so the standard decorated window now builds its shared `Help` menu correctly.
- Added an `INFO` shutdown log message for user-initiated exits, including the File menu Exit action, the window close button, and the frameless hamburger menu Exit action.

## 1.29.12 - 2026-06-06
- Added six more Horizons-backed spacecraft targets, fixed the search and shortcut labels to use `Spacecraft`, and kept ISS on the separate satellite path.
- Restored the shared GUI worker pool model and raised its concurrency to `2` so long-running background tasks block each other less often.
- Updated the JPL search expectations for the new `sct` lookup pass and cleaned up an unused render import.

## 1.29.11 - 2026-06-05
- Refined the water-surface overlay to use fixed `2.0°` sampling, scan-distance-based opacity, and small unfilled ellipses that flatten faster toward the horizon while staying less visually dominant.
- Refreshed the bundled Europe Geo-satellite gray-common mask with an updated IR frame set and thresholds, improving the packaged mask used by the Geo-satellite cloud path.

## 1.29.10 - 2026-06-04
- Added a `Geo-satellite` startup checkbox in the GUI startup dialog under `General`, matching the CLI option grouping.
- Kept the GUI `Geo-satellite` menu item disabled until the resolved observer location is known, then grey it out only when the observer is outside the Europe band.
- Made the tropical cyclone far marker use the same highlight-width pattern as the satellite crosshair: `1.0` normally and `2.0` when highlighted.

## 1.29.9 - 2026-06-03
- Made the cloud HUD show concrete GOES satellite names such as `GOES G18` and `GOES G19` so partial coverage and source anomalies are easier to distinguish at a glance.
- Kept the existing partial-cloud `?` and failure states unchanged while improving the source label shown in the status line.

## 1.29.8 - 2026-06-03
- Expanded the tropical cyclone overlay to fetch and render every active storm returned by the ArcGIS service, instead of selecting only the latest observed storm.
- Versioned the tropical cyclone cache, discarded stale cache files immediately, and re-fetched fresh data when the schema changes.
- Reduced clutter in the tropical cyclone overlay by showing out-of-range storm-name labels only on hover, while keeping the far marker visible.
- Raised the default tropical cyclone opacity to `0.7` so the overlay stands out more clearly by default.

## 1.29.7 - 2026-06-02
- Refined the water overlay presentation so water markers now use a fixed coarse `4-degree` sampling across all resolutions and a flatter screen-space shape near the horizon.
- Simplified asterism rendering to a single line with a stronger hover alpha, and simplified the tropical cyclone tether to a single thin stroke.

## 1.29.6 - 2026-06-02
- Moved GUI cloud-source fetching to a one-shot subprocess so Himawari and GOES native work no longer runs in the main window process.
- Kept `zstarview-export-image` on the existing one-shot in-process path, since it already runs as a single-shot export command.

## 1.29.5 - 2026-06-02
- Changed the cloud HUD to show `?` for partial Himawari slots so incomplete-but-usable satellite data no longer looks like an internal error.
- Kept the terminal INFO logs detailed, including tile counts and slot selection rationale, so partial-cloud diagnosis still has enough context.

## 1.29.4 - 2026-06-01
- Moved tropical cyclone rendering into the fast overlay path so cyclone markers update consistently with other dynamic overlays.
- Replaced the near-cyclone cylinder with a ground-to-`15km` centerline and added a filled base marker for storms within `400km`.
- Hid aircraft, satellite, and cyclone dynamic overlays during fast-mode resize/viewport interaction frames to avoid stale pre-resize positions.
- Kept fast mode active until refreshed sky data arrives, preventing normal rendering from combining a new view center with old star/DSO subsets.

## 1.29.3 - 2026-05-31
- Simplified the tropical cyclone fallback presentation to a fixed `15km`-tall, `500m`-radius cylinder when wind polygons are unavailable.
- Removed the wind-speed-dependent top cap radius from the fallback cyclone body so the schematic marker stays deterministic.
- Updated the cyclone specification and design notes to match the fixed-cylinder fallback behavior.

## 1.29.2 - 2026-05-31
- Scaled the water-surface point density by render surface size, with `2.0° / 1.0° / 0.5°` tiers and thresholds at `1200px` and `2400px`.
- Kept 4K-class surfaces on the `1.0°` tier so the water dots stay visually separated instead of merging into a band.
- Updated the water-surface specification, design notes, cache scope handling, and export-image path to follow the new density tiers.

## 1.29.1 - 2026-05-31
- Refined the tropical cyclone overlay into a cone-shaped outer contour, with a `maxwind_kt`-driven base radius, a `400km` visibility cutoff, and the label anchored below the cone tip.
- Lowered the default tropical cyclone opacity to `0.25` while keeping `0.0` as the explicit disable value for cyclone fetch and drawing.
- Updated the cyclone specification, design notes, and overlay CLI docs to match the current render behavior.

## 1.29.0 - 2026-05-30
- Added a tropical cyclone opacity option that also disables cyclone API fetches when set to `0.0`, and wired the value through both GUI and export-image flows.
- Reordered the bottom status line so cyclone status now appears right after clouds, and updated the README overlay descriptions to follow the Earth guide, terrain horizon, water surface, urban outline, and night lights order.

## 1.28.12 - 2026-05-30
- Removed the temporary tropical cyclone scaffolding in the window and updates paths, switching the overlay refresh flow to direct method calls instead of defensive `getattr` lookups.
- Kept the cyclone render projection on the draw path and cleaned up the release/update wiring so the overlay refreshes without the earlier temporary hooks.

## 1.28.11 - 2026-05-30
- Fixed the tropical cyclone overlay so the projected storm position advances over time instead of staying pinned to the cached advisory point.
- Removed the temporary cyclone debug prints and kept the render cache keyed on the projected storm state so the display updates when the projection changes.

## 1.28.10 - 2026-05-28
- **Added the initial tropical cyclone overlay for displaying nearby storm
  positions and projected paths.**
- Kept `zstarview-gui` aligned with the CLI-only Geo-satellite behavior, so the startup dialog no longer exposes that toggle while the internal GUI path still honors the feature when enabled from the command line.
- Refreshed the bundled Geo-satellite gray-common mask assets and documented the regenerated six-frame workflow used to rebuild them.

## 1.28.9 - 2026-05-28
- Added an experimental, opt-in Geo-satellite cloud path for the Europe workflow band, with GUI wiring, status handling, and `--geo-satellite` CLI docs.
- Improved urban-outline pruning and status reporting, including the new `--urban-outline-max-candidates` knob, split base/skyscraper counts, and updated overlay docs.
- Updated the README credits/license section for MET Norway Geo-satellite attribution and clarified the opt-in behavior in the main README.

## 1.28.8 - 2026-05-28
- Fixed startup overlay handling so explicit `-a 0` and `-c 0` disable aircraft and cloud overlays for the session, even when Geo-satellite is enabled.
- Updated the CLI and design/specification docs to reflect the explicit-disable behavior.

## 1.28.7 - 2026-05-25
- Restored fixed-interval cloud refresh scheduling so sky updates no longer keep postponing the next cloud download.

The entries below were generated later from `releases.txt`, git history, and `pyproject.toml` diffs.
It treats the first commit that changed `src/zstarview/__about__.py` to a released version as that release commit.

## 1.28.6 - 2026-05-24
- Focused on GUI startup flow. Added a **city auto button**, **launcher startup profile**, and **transparent theme opacity presets** to the startup experience.
- Allowed both time-mode checkboxes to be turned off, making startup configuration more flexible.

## 1.27.13 - 2026-05-22
- Improved interactive updates with **finer view direction control**, **idle-gated scheduler refreshes**, and **draw-time rendering for satellites and aircraft**.
- Split cloud handling into separate fetch and projection stages to simplify the update flow.
- Packaging: Removed the `zstarview-debug` entry point.

## 1.26.1 - 2026-05-17
- Cleaned up observer-height handling with a **`height-add-m` alias** and a more compact location height summary.
- Fixed water tile open counting and prevented water-surface mode from being used together with terrain horizon rendering.

## 1.25.11 - 2026-05-16
- Expanded water overlay processing with **observer-height-aware scans**, **overlay cancellation**, **runtime thinning**, and **raw SVG preview output**.
- Packaging: Added the `zstarview-gui` GUI entry point.

## 1.23.8 - 2026-05-11
- Stability-focused release for cloud rendering and startup flow. Fixed cloud opacity compositing, stale sky snapshots, startup input gating, and source-first cloud rendering.

## 1.23.5 - 2026-05-10
- Added a **night light overlay**, cached the base profile, and included **cloud coverage in export summaries**.
- Also adjusted DSO hover highlight colors.

## 1.22.3 - 2026-05-08
- Improved usability with a **CLI Alt/Az keep toggle**, **fit-to-screen action**, **map-like sky disc grid**, and **never-rises opacity control**.

## 1.21.9 - 2026-05-01
- Introduced the **transparent theme** and added **terrain ridge preview**, **secondary ridge overlay**, and **tall-building viewpoints**.

## 1.21.2 - 2026-04-28
- Switched the earth guide to a hatch-line style and tuned celestial reference line sampling, label placement, and the startup black-frame issue.

## 1.20.20 - 2026-04-25
- Added an **outline mode for bright bodies**, **direction-grid hover guides**, **direction-grid export-image support**, and a **shutdown status banner**.

## 1.20.15 - 2026-04-22
- Expanded display controls with **edge FOV projection control**, a **credits link in the help menu**, **square client-area resize**, and **visibility boost controls**.

## 1.20.7 - 2026-04-19
- Expanded JPL and Horizons integration with **spacecraft overlays**, **body-search fallback**, **small-body samples**, and **persistent refresh**.

## 1.9.18 - 2026-04-17
- Fixed GUI-script ephemeris download on Windows and updated overlay label color tests.

## 1.9.17 - 2026-04-14
- Added **overture release cache checks** and adjusted the white theme background, satellite overlay opacity, and earth-guide rendering during interaction.

## 1.9.10 - 2026-04-12
- Added **`--observation-info`**, an **observation-info overlay mode**, and **auto location resolution through `ip-api.com`**.
- Added a 3-second rate limit for IP-API access.

## 1.9.5 - 2026-04-12
- Added **decorated window mode** and **octilinear earth-guide preview**, expanding the earth-guide presentation.
- Lowered the minimum jump/search target view center to `-5` degrees.

## 1.8.11 - 2026-04-05
- Added a **building-top observer option** and tuned theme text, hover text, compass label placement, and the night-style status line.

## 1.8.8 - 2026-04-02
- Added **tower review candidates** and improved cloud stripe rendering and two-shell-height blending.

## 1.8.2 - 2026-03-30
- Added **guideline opacity control** and refined the observation overlay and window-edge chrome.

## 1.7.4 - 2026-03-29
- Fixed light-theme text, stale clouds during view changes, and splash behavior on location errors.
- Also started caching cloud samplers per source.

## 1.7.0 - 2026-03-27
- Added **export CLI cache-dir support**, **CLI version and overlay color constants**, and **famous mountain and tower viewpoints**.

## 1.6.5 - 2026-03-25
- Added **export metadata summaries**, a **satellite-element cache layer**, **OpenSky aircraft snapshot caching**, and expanded **station satellite overlays**.
- Packaging: Simplified GUI launch entry points and moved `zstarview` to `zstarview.gui.viewer:main`.

## 1.4.1 - 2026-03-22
- Added the **transparent theme** and tuned transparent-sky and faint-star rendering.
- Also skipped incomplete Himawari slots and removed the `pyresample` runtime dependency.

## 1.3.3 - 2026-03-21
- Added the **export-image CLI**, **sixel export**, and **PNG-to-stdout export**.
- Switched cloud ingestion to direct Himawari ISatSS tile input.
- Packaging: Added `zstarview-export-image` and cleaned up related entry points.

## 1.2.2 - 2026-03-20
- Added a **shared content-FOV option** and fixed stale disc renders, ocean DEM horizon fallback, and cloud hatch compatibility.

## 1.1.1 - 2026-03-19
- Added **OpenSky aircraft overlays** and an **aircraft-layer opacity toggle**.
- Also tuned cloud horizon cutoff and aircraft overlay motion.

## 1.0.6 - 2026-03-17
- Added **skyscraper urban outlines** and **tile seed data**, and consolidated Overture building layers.
- Also corrected urban-outline minimum-height handling at draw time.
- Packaging: Split `astropy` dependencies by Python version.

## 1.0.4 - 2026-03-16
- Restricted urban-outline cache loading and refreshed related documentation images.

## 1.0.3 - 2026-03-15
- Fixed off-screen planet labels and hamburger-menu visibility.
- Added an urban-outline screenshot gallery and cleaned up unused data.
- Packaging: Updated the development-status classifier from Beta to Production/Stable.

## 1.0.1 - 2026-03-15
- Added a **PLATEAU CityGML zip importer** and **import utility**, and switched urban outlines to an Overture-based pipeline.
- Also introduced height-based urban-outline opacity scaling.
- Packaging: Added the `zstarview-import-overture-buildings` entry point.

## 0.29.1 - 2026-03-14
- Added **Nominatim-based startup place search** and reordered overlay location info.
- Also continued cleaning up the legacy observer-height fallback.

## 0.28.4 - 2026-03-14
- Updated terrain and asterism stroke scaling, viewpoint-height overlay display, and cross-version data-tool compatibility.

## 0.28.0 - 2026-03-12
- Added **urban-outline layer controls**, an **urban debug layer**, and **derived tile indexes**.

## 0.27.1 - 2026-03-10
- Added **bundled mountain viewpoints**, **explicit viewpoint prefixes**, and **mountain dataset query/tooling support**.

## 0.24.4 - 2026-03-08
- Added **keyboard shortcuts for menu actions** and refined the view menu, sky-disc fallback, and terrain-opacity behavior.

## 0.24.1 - 2026-03-08
- Added a **terrain-horizon overlay**.
- Packaging: Tightened and reorganized dependency version constraints.

## 0.23.3 - 2026-03-07
- Added **boolean startup visibility options**, **hover-rotating asterism overlays**, and **great-circle asterism drawing**.

## 0.22.1 - 2026-03-05
- Added **DSO catalog generation**, **DSO overlays**, **dual hover labels**, and a **DSO visibility toggle**.
- Also added a CLI option for cloud missing-tint opacity.
- Packaging: Added `pyongc` and `mypy` as development dependencies.

## 0.20.2 - 2026-03-04
- Added the **`-w` alias for render width**, **expected-width star scaling**, and **window-geometry startup options**.
- Reduced the default sky update interval from 180 seconds to 60 seconds.

## 0.18.2 - 2026-03-02
- Introduced a 2nd-magnitude star baseline and diamond overlay, and smoothed the appearance of single-pixel stars.
- Also continued cleanup and documentation work around sky layers and helpers.

## 0.18.1 - 2026-03-02
- Precomputed star-render cache size and color factors, and tuned tiny-star culling outside the background FOV and hover-label conditions.

## 0.17.3 - 2026-03-01
- Added **extra10 split catalogs**, a **merged star-catalog generation pipeline**, a **named-star search menu**, and **famous-star jump support**.

## 0.15.0 - 2026-03-01
- Improved planet visibility and bloom rendering, and toned down excessive planet bloom.

## 0.14.3 - 2026-03-01
- Refined sky-disc layout rules for wide windows.

## 0.14.2 - 2026-03-01
- Added **altitude keys**, a **nadir marker**, **continuous star flare**, **below-horizon celestial rendering**, and **planet gauge markers**.
- Packaging: Added `pytest` as a development dependency.

## 0.12.4 - 2026-02-28
- Prepared PyPI-facing `pyproject` metadata and updated install guidance to use `pipx install zstarview`.

## 0.12.3 - 2026-02-28
- Introduced the **satellite-based cloud-disc overlay** as an experimental feature.
- Also added `--enlarge-moon`, `--sky-opacity`, and black-theme tuning.
