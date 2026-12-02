import argparse
import faulthandler
import json
import logging
import math
import sys
import uuid
from collections.abc import Callable
from dataclasses import replace
from datetime import datetime, timedelta, timezone
from pathlib import Path
from typing import Any, cast

from PySide6.QtCore import QObject, QTimer, Signal

from ..astro import load_ephemeris
from ..cache_maintenance import LongLivedCacheClearCooldownError, clear_long_lived_cache
from ..catalog import load_dso_catalog, load_star_catalog
from ..cli.args import _argv_has_option, _parse_cloud_stripe, _parse_window_geometry, parse_args
from ..cloud_voxel_style import CloudVoxelMarkStyle
from ..config import (
    CACHE_RETENTION_DEFAULT_HOURS,
    accept_open_meteo_noncommercial_terms,
    load_cache_retention_hours,
    load_last_city,
    load_last_window_geometry,
    open_meteo_noncommercial_terms_accepted,
    save_cache_retention_hours,
    save_last_city,
    save_last_window_geometry,
)
from ..data.import_overture_buildings import resolve_overturemaps_executable_path
from ..gui.window_inputs import (
    PreparedWindowCatalogs,
    prepare_window_catalogs,
    prepare_window_runtime_options,
    prepare_window_user_options,
    prepare_window_viewer_data,
)
from ..launch_time import (
    LaunchSetupError,
    parse_launch_time_arguments,
)
from ..location_resolver import (
    LocationResolveError,
    find_exact_viewpoint_matches,
    list_mountain_all_names,
    list_mountain_primary_names,
    list_tower_all_names,
    list_tower_primary_names,
    load_mountain_viewpoints,
    load_tower_viewpoints,
    mountain_viewpoint_to_dict,
    prefixed_viewpoint_name,
    resolve_launch_location,
    resolve_mountain_viewpoint,
    resolve_tower_viewpoint,
    split_prefixed_viewpoint,
    tower_viewpoint_to_dict,
)
from ..logging_utils import setup_root_logger
from ..nearby_walls import DEFAULT_WALL_RADIUS_KM
from ..offline import apply_offline_overrides, enable_offline_mode, is_offline
from ..overlay_time import target_time_utc_from_delta
from ..paths import (
    APP_DISPLAY_NAME,
    DSO_CSV_FILE,
    EPHEMERIS_FILENAME,
    OBSERVER_MAX_ALT_DEG,
    OBSERVER_MIN_ALT_DEG,
    ROAD_LIGHT_DEFAULT_OPACITY,
    STARS_CSV_FILE,
    THEME_STYLES_BY_PRESET,
)
from ..render.molecular_cloud_overlay import is_molecular_cloud_cache_available
from ..replay import cleanup_place_launch_metadata, save_place_launch_metadata
from ..runtime_diagnostics import (
    collect_runtime_diagnostics,
    format_runtime_diagnostics,
)
from ..search.jpl import search_jpl_targets
from ..search.resolver import resolve_search_targets
from ..search.places import resolve_place_search
from ..search.satellites import search_satellite_targets
from ..startup_log import BufferedStartupLogHandler
from ..types import ViewerData
from .application_services import ApplicationServices
from .display_mode import DISPLAY_MODE_NORMAL
from .garbage_collection import GuiGarbageCollector
from .launch_profile import (
    default_gui_launch_profile,
    load_gui_launch_profile,
    location_source_from_profile,
    save_gui_launch_profile,
)
from .startup_dialog import StartupDialog

logger = logging.getLogger(__name__)


def _enable_faulthandler() -> None:
    try:
        faulthandler.enable(all_threads=True)
    except Exception:
        pass


class _StartupBootstrap(QObject):
    """Resolve launch-time state off the UI thread."""

    finished = Signal(object)
    failed = Signal(str)

    def __init__(
        self,
        *,
        args: argparse.Namespace,
        catalogs: PreparedWindowCatalogs,
        view_center: tuple[float, float],
        load_last_city_func,
        save_last_city_func,
        services: ApplicationServices,
    ) -> None:
        super().__init__()
        self._args = args
        self._catalogs = catalogs
        self._view_center = (float(view_center[0]), float(view_center[1]))
        self._load_last_city_func = load_last_city_func
        self._save_last_city_func = save_last_city_func
        self._services = services
        self._started = False
        self._started_at_utc = datetime.now(timezone.utc)

    def start(self) -> None:
        if self._started:
            return
        self._started = True
        self._services.submit(self._run)

    def _run(self) -> None:
        try:
            place_search = str(getattr(self._args, "search_place", "") or "").strip()
            startup_search = place_search or str(getattr(self._args, "search", "") or "").strip()
            city = resolve_launch_location(
                getattr(self._args, "city", None),
                place_query=getattr(self._args, "place", None),
                place_countrycode=getattr(self._args, "place_countrycode", None),
                place_lang=getattr(self._args, "place_lang", "en"),
                use_building_top=bool(getattr(self._args, "use_building_top", False)),
                load_last_city_func=self._load_last_city_func,
                save_last_city_func=self._save_last_city_func,
            )
            timezone_override = getattr(self._args, "timezone", None)
            if timezone_override is not None:
                city = replace(city, tz=timezone_override)
            try:
                cleanup_place_launch_metadata()
            except Exception:
                logger.warning("Failed to clean expired launch metadata", exc_info=True)
            delta_t = parse_launch_time_arguments(
                getattr(self._args, "datetime", None),
                float(getattr(self._args, "days", 0.0)),
                float(getattr(self._args, "hours", 0.0)),
                timezone_name=city.tz,
                timezone_override=timezone_override,
            )
            startup_search_target = None
            if startup_search:
                startup_target_time_utc = target_time_utc_from_delta(delta_t)
                if place_search:
                    resolution = resolve_place_search(
                        place_search,
                        countrycode=getattr(self._args, "search_place_countrycode", None),
                        language=getattr(self._args, "search_place_lang", None) or "en",
                    )
                else:
                    resolution = resolve_search_targets(
                        startup_search,
                        self._catalogs.named_stars_search_all,
                        satellite_search_callback=lambda query: search_satellite_targets(
                            query, target_time_utc=startup_target_time_utc
                        ),
                        jpl_search_callback=lambda query: search_jpl_targets(
                            query, target_time_utc=startup_target_time_utc
                        ),
                    )
                count = len(resolution.candidates)
                if not count:
                    raise LaunchSetupError(f"No search candidates found for {startup_search!r}")
                chosen = resolution.candidates[0]
                safe_label = chosen.label.encode("ascii", "backslashreplace").decode("ascii")
                safe_id = (chosen.object_key or chosen.command or chosen.label).encode(
                    "ascii", "backslashreplace"
                ).decode("ascii")
                logger.info("Search matched %d candidate(s); selected label=%s id=%s", count, safe_label, safe_id)
                startup_search_target = replace(chosen, marker_duration_seconds=180.0)
            observer_height_value = getattr(self._args, "observer_height_m", None)
            if not isinstance(observer_height_value, (str, int, float)):
                observer_height_value = getattr(city, "height_add_m", 1.7)
            viewer_data = prepare_window_viewer_data(
                city.display_name,
                (city.lat, city.lon, city.tz),
                self._view_center,
                edge_fov_deg=float(getattr(self._args, "edge_fov_deg", 90.0)),
                vertical_fov_deg=getattr(self._args, "vertical_fov_deg", None),
                content_fov_deg=float(getattr(self._args, "content_fov_deg", 115.0)),
                ground_elevation_m=city.ground_elevation_m,
                location_height_label=city.location_height_label,
                location_height_m=city.location_height_m,
                height_add_m=float(cast(str | int | float, observer_height_value)),
            )
            place_query = getattr(self._args, "place", None)
            if isinstance(place_query, str) and place_query.strip():
                metadata_path = save_place_launch_metadata(
                    query=place_query,
                    countrycode=getattr(self._args, "place_countrycode", None),
                    language=str(getattr(self._args, "place_lang", "en")),
                    location=city,
                    observer_height_m=float(cast(str | int | float, observer_height_value)),
                    started_at_utc=self._started_at_utc,
                )
                if metadata_path is None:
                    logger.warning("--place launch metadata was not saved")
            self.finished.emit(
                {
                    "viewer_data": viewer_data,
                    "delta_t": delta_t,
                    "startup_search_target": startup_search_target,
                }
            )
        except (LocationResolveError, LaunchSetupError) as exc:
            exc_text = str(exc).strip()
            if exc_text:
                logger.error("Startup failed: %s: %s", exc.__class__.__name__, exc_text)
            else:
                logger.error("Startup failed: %s", exc.__class__.__name__)
            self.failed.emit(str(exc))
        except Exception as exc:
            logger.exception("Startup failed")
            self.failed.emit(str(exc))


class _StartupRevealGate:
    """Track when startup overlay can be hidden."""

    def __init__(self, *, requires_terrain: bool) -> None:
        self._initial_loaded = False
        self._terrain_resolved = not bool(requires_terrain)

    def mark_initial_loaded(self) -> bool:
        self._initial_loaded = True
        return self.is_ready()

    def mark_terrain_resolved(self) -> bool:
        self._terrain_resolved = True
        return self.is_ready()

    def is_ready(self) -> bool:
        return self._initial_loaded and self._terrain_resolved


def _is_gui_launcher() -> bool:
    return Path(sys.argv[0]).name == "zstarview-gui"


def _make_gui_profile_io(
    profile: dict[str, object],
) -> tuple[
    Callable[[], str | dict[str, object] | None],
    Callable[[str | dict[str, object]], None],
    Callable[[], tuple[int, int, int, int] | None],
    Callable[[int, int, int, int], None],
]:
    def load_city() -> str | dict[str, object] | None:
        value = profile.get("city")
        if isinstance(value, (str, dict)):
            return value
        return None

    def save_city(value: str | dict[str, object]) -> None:
        profile["city"] = value
        save_gui_launch_profile(profile)

    def load_geometry() -> tuple[int, int, int, int] | None:
        value = profile.get("window_geometry")
        if isinstance(value, tuple):
            return value
        if isinstance(value, list) and len(value) == 4:
            try:
                return tuple(int(item) for item in value)  # type: ignore[return-value]
            except (TypeError, ValueError):
                return None
        if isinstance(value, str):
            try:
                parsed = _parse_window_geometry(value)
            except Exception:
                return None
            return parsed if isinstance(parsed, tuple) else None
        return None

    def save_geometry(x: int, y: int, width: int, height: int) -> None:
        profile["window_geometry"] = [int(x), int(y), int(width), int(height)]
        save_gui_launch_profile(profile)

    return load_city, save_city, load_geometry, save_geometry


def _apply_gui_profile_to_args(args: argparse.Namespace, profile: dict[str, object]) -> None:
    defaults = default_gui_launch_profile()
    blankable_fields = {
        "place",
        "place_countrycode",
        "place_lang",
        "datetime",
        "timezone",
        "search",
        "search_place",
        "search_place_countrycode",
        "search_place_lang",
    }
    location_fields = {
        "city",
        "place",
        "place_countrycode",
        "place_lang",
    }

    def _is_explicit(key: str) -> bool:
        if not hasattr(args, key):
            return False
        if key not in defaults:
            return True
        return getattr(args, key) != defaults[key]

    def _can_apply_profile_field(key: str) -> bool:
        return not _is_explicit(key)

    structured_city = profile.get("city")
    structured_city_allowed = not any(_is_explicit(field) for field in location_fields)

    explicit_search = _is_explicit("search") or _is_explicit("search_place")
    search_fields = {"search", "search_place", "search_place_countrycode", "search_place_lang"}

    for key, value in profile.items():
        if explicit_search and key in search_fields:
            continue
        if key in {"enlarge_moon", "location_source"}:
            continue
        if key == "city" and isinstance(structured_city, dict):
            if not structured_city_allowed:
                continue
        elif not _can_apply_profile_field(key):
            continue

        if key in blankable_fields and isinstance(value, str) and not value.strip():
            setattr(args, key, None)
            continue
        setattr(args, key, value)

    city_value = profile.get("city")
    if structured_city_allowed:
        location_source = location_source_from_profile(profile)
        if location_source == "auto":
            # Same as omitting the location: auto, then the last location
            # (the stored profile city), then Tokyo.
            args.city = ""
        elif location_source in {"last", "place"} or isinstance(city_value, dict):
            # Use the stored location (a search result or a resolved place).
            args.city = "last"
        if location_source != "city" or isinstance(city_value, dict):
            args.place = None
            args.place_countrycode = None
            args.place_lang = "en"

    cloud_stripe = profile.get("cloud_stripe")
    if isinstance(cloud_stripe, str) and cloud_stripe.strip():
        try:
            args.cloud_stripe = _parse_cloud_stripe(cloud_stripe)
        except Exception:
            pass
    window_geometry = profile.get("window_geometry")
    if isinstance(window_geometry, str) and window_geometry.strip():
        args.window_geometry = window_geometry
    elif isinstance(window_geometry, list) and len(window_geometry) == 4:
        try:
            args.window_geometry = tuple(int(item) for item in window_geometry)
        except (TypeError, ValueError):
            pass
    display_tone_curve = profile.get("display_tone_curve")
    if isinstance(display_tone_curve, str):
        from .display_tone_curve import parse_display_tone_curve

        try:
            args.display_tone_curve = parse_display_tone_curve(display_tone_curve)
        except Exception:
            args.display_tone_curve = None

    if "view_center_alt" in profile:
        default_alt = defaults.get("view_center_alt", 5.0)
        args.view_center_alt_specified = profile["view_center_alt"] != default_alt
    if "view_center_az" in profile:
        default_az = defaults.get("view_center_az", 180.0)
        args.view_center_az_specified = profile["view_center_az"] != default_az


def _load_star_catalog_for_launch(vmag_limit: float | None):
    logger.info("Loading city and star data...")
    try:
        star_catalog = load_star_catalog(STARS_CSV_FILE, vmag_threshold=vmag_limit)
    except FileNotFoundError as exc:
        logger.error("Fail to load file: %s", STARS_CSV_FILE)
        raise LaunchSetupError() from exc

    limit_str = vmag_limit if vmag_limit is not None else "no limit"
    logger.info("Loaded %d stars (Vmag <= %s)", len(star_catalog), limit_str)
    return star_catalog


def _load_dso_catalog_for_launch():
    try:
        dso_catalog = load_dso_catalog(DSO_CSV_FILE)
    except FileNotFoundError:
        logger.info("DSO catalog not found: %s (shape overlay disabled)", DSO_CSV_FILE)
        return None
    except Exception:
        logger.warning("Failed to load DSO catalog: %s", DSO_CSV_FILE, exc_info=True)
        return None
    logger.info("Loaded %d DSO rows", len(dso_catalog))
    return dso_catalog


def _verify_ephemeris_for_launch() -> None:
    logger.info("Checking ephemeris cache...")
    try:
        load_ephemeris()
    except OSError as exc:
        logger.error(
            "Failed to load ephemeris %s. The app cannot continue until this file "
            "is available in the cache. %s",
            EPHEMERIS_FILENAME,
            exc,
        )
        if is_offline():
            logger.error(
                "Offline mode cannot download the ephemeris. Run zstarview once "
                "without --offline to cache it."
            )
        raise LaunchSetupError() from exc
    except Exception as exc:
        logger.error(
            "Unexpected ephemeris load failure for %s: %s", EPHEMERIS_FILENAME, exc
        )
        raise LaunchSetupError() from exc
    logger.info("Ephemeris ready: %s", EPHEMERIS_FILENAME)


OVERTUREMAPS_MISSING_MESSAGE = (
    "overturemaps CLI not found. Urban outlines need it to download building "
    "data. Install it (for example `pipx install overturemaps`; see "
    "README.md), or start with `--urban-outline-opacity 0` to disable urban "
    "outlines."
)


def _verify_overturemaps_for_launch(
    urban_outline_opacity: float, *, show_dialog: bool = False
) -> None:
    """Stop the launch when urban outlines are enabled but overturemaps is missing."""
    if float(urban_outline_opacity) <= 0.0:
        return
    if is_offline():
        # Offline mode only reads prepared building caches.
        return
    try:
        resolve_overturemaps_executable_path("overturemaps")
    except FileNotFoundError as exc:
        logger.error(OVERTUREMAPS_MISSING_MESSAGE)
        if show_dialog:
            from PySide6.QtWidgets import QMessageBox

            QMessageBox.critical(
                None, "zstarview not started", OVERTUREMAPS_MISSING_MESSAGE
            )
        raise LaunchSetupError() from exc


def _handle_dataset_query_cli(args: object) -> int | None:
    list_kind = getattr(args, "list_viewpoints", None)
    if list_kind:
        if list_kind == "t":
            for name in list_tower_primary_names():
                print(prefixed_viewpoint_name("tower", name))
        else:
            for name in list_mountain_primary_names():
                print(prefixed_viewpoint_name("mountain", name))
        return 0
    list_names_kind = getattr(args, "list_viewpoint_names", None)
    if list_names_kind:
        if list_names_kind == "t":
            for name in list_tower_all_names():
                print(prefixed_viewpoint_name("tower", name))
        else:
            for name in list_mountain_all_names():
                print(prefixed_viewpoint_name("mountain", name))
        return 0
    viewpoint_name = getattr(args, "show_viewpoint_json", None)
    if viewpoint_name:
        explicit = split_prefixed_viewpoint(viewpoint_name)
        if explicit is not None:
            kind, name = explicit
            if kind == "tower":
                tower = resolve_tower_viewpoint(name)
                if tower is None:
                    print(f"No tower found for {viewpoint_name!r}", file=sys.stderr)
                    return 1
                print(
                    json.dumps(
                        tower_viewpoint_to_dict(tower),
                        ensure_ascii=False,
                        indent=2,
                        sort_keys=True,
                    )
                )
                return 0
            mountain = resolve_mountain_viewpoint(name)
            if mountain is None:
                print(f"No mountain found for {viewpoint_name!r}", file=sys.stderr)
                return 1
            print(
                json.dumps(
                    mountain_viewpoint_to_dict(mountain),
                    ensure_ascii=False,
                    indent=2,
                    sort_keys=True,
                )
            )
            return 0

        exact_towers = find_exact_viewpoint_matches(
            viewpoint_name, load_tower_viewpoints()
        )
        exact_mountains = find_exact_viewpoint_matches(
            viewpoint_name, load_mountain_viewpoints()
        )
        if exact_towers and exact_mountains:
            candidates = [
                *(
                    prefixed_viewpoint_name("tower", tower.name)
                    for tower in exact_towers
                ),
                *(
                    prefixed_viewpoint_name("mountain", mountain.name)
                    for mountain in exact_mountains
                ),
            ]
            print(
                f"Ambiguous viewpoint name {viewpoint_name!r}. Matches:\n"
                + "\n".join(f"- {candidate}" for candidate in candidates),
                file=sys.stderr,
            )
            return 1

        tower = resolve_tower_viewpoint(viewpoint_name)
        if tower is not None:
            print(
                json.dumps(
                    tower_viewpoint_to_dict(tower),
                    ensure_ascii=False,
                    indent=2,
                    sort_keys=True,
                )
            )
            return 0
        mountain = resolve_mountain_viewpoint(viewpoint_name)
        if mountain is not None:
            print(
                json.dumps(
                    mountain_viewpoint_to_dict(mountain),
                    ensure_ascii=False,
                    indent=2,
                    sort_keys=True,
                )
            )
            return 0
        print(f"No viewpoint found for {viewpoint_name!r}", file=sys.stderr)
        return 1
    return None


def main() -> None:
    """Main entry point for the star sky visualizer."""
    services = ApplicationServices()
    with GuiGarbageCollector(services.native_work_lock) as garbage_collector:
        try:
            _main(
                services=services,
                garbage_collector=garbage_collector,
            )
        finally:
            # Drain worker threads before restoring automatic cyclic GC,
            # including setup failures and cancelled launch dialogs.
            services.shutdown(wait=True)


def _main(
    *,
    services: ApplicationServices,
    garbage_collector: GuiGarbageCollector,
) -> None:
    _enable_faulthandler()
    args = parse_args()
    calibration_requested = bool(
        getattr(args, "calibrate_display_tone_curve", False)
    )
    cache_retention_hours = getattr(args, "set_cache_retention_hours", None)
    if cache_retention_hours is not None:
        try:
            saved_hours = save_cache_retention_hours(
                cache_retention_hours, raise_on_error=True
            )
        except OSError:
            print("Failed to save cache history retention settings.", file=sys.stderr)
            raise SystemExit(1)
        print(f"Cache history retention set to {saved_hours} hours.")
        raise SystemExit(0)
    if not calibration_requested:
        cli_exit_code = _handle_dataset_query_cli(args)
        if cli_exit_code is not None:
            raise SystemExit(cli_exit_code)

    from ..gui.window import SkyWindow, StandardSkyWindow
    from ..splash import setup_app

    app = setup_app(APP_DISPLAY_NAME)
    garbage_collector.start_timer(app)

    if calibration_requested:
        from .display_tone_curve import DisplayToneCalibrationDialog

        initial_curve = getattr(args, "display_tone_curve", None) or (12, 247)
        calibration = DisplayToneCalibrationDialog(
            initial_curve,
            show_copy=True,
            fullscreen=False,
        )
        if calibration.exec() == 1:
            calibration.copy_option()
            print(calibration.option_fragment())
        raise SystemExit(0)

    gui_launcher = _is_gui_launcher()
    gui_profile: dict[str, object] | None = None
    if gui_launcher:
        gui_profile = dict(default_gui_launch_profile())
        gui_profile.update(load_gui_launch_profile())
        gui_profile["cache_retention_hours"] = load_cache_retention_hours()
        fov_overrides = {
            key: getattr(args, key)
            for key, options in (
                ("edge_fov_deg", ("--edge-fov-deg",)),
                ("vertical_fov_deg", ("-v", "--vertical-fov-deg")),
            )
            if _argv_has_option(sys.argv[1:], *options)
        }
        dialog = StartupDialog(
            profile=gui_profile,
            services=services,
            fov_overrides=fov_overrides,
        )
        if dialog.exec() != 1:
            raise SystemExit(0)
        gui_profile = dialog.selected_profile()
        cache_retention_hours = gui_profile.pop(
            "cache_retention_hours", CACHE_RETENTION_DEFAULT_HOURS
        )
        save_cache_retention_hours(cache_retention_hours)
        save_gui_launch_profile(gui_profile)
        _apply_gui_profile_to_args(args, gui_profile)
        for key, value in fov_overrides.items():
            setattr(args, key, value)

    offline_requested = bool(getattr(args, "offline", False))
    offline_disabled_layers: list[str] = []
    if offline_requested:
        enable_offline_mode()
        offline_disabled_layers = apply_offline_overrides(args)

    if (
        float(getattr(args, "precipitation_opacity", 0.0)) > 0.0
        and not open_meteo_noncommercial_terms_accepted()
    ):
        from PySide6.QtCore import Qt
        from PySide6.QtWidgets import QMessageBox

        confirmation = QMessageBox()
        confirmation.setIcon(QMessageBox.Icon.Information)
        confirmation.setWindowTitle("Open-Meteo Free API")
        confirmation.setTextFormat(Qt.TextFormat.RichText)
        confirmation.setText(
            "This optional layer uses the Open-Meteo Free API, which is "
            "limited to non-commercial use and subject to usage limits. "
            "Forecast data are licensed under CC BY 4.0 and require "
            "attribution. See "
            '<a href="https://open-meteo.com/en/terms">Open-Meteo terms</a>.'
        )
        confirmation.setInformativeText(
            "Select Accept to contact Open-Meteo and remember this confirmation."
        )
        confirmation.setStandardButtons(
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.Cancel
        )
        confirmation.setDefaultButton(QMessageBox.StandardButton.Cancel)
        confirmation.button(QMessageBox.StandardButton.Yes).setText("Accept")
        if confirmation.exec() != QMessageBox.StandardButton.Yes:
            QMessageBox.critical(
                None,
                "zstarview not started",
                "Open-Meteo Free API terms were not accepted. "
                "zstarview was not started.",
            )
            raise SystemExit(1)
        else:
            accept_open_meteo_noncommercial_terms()

    root_logger = setup_root_logger()
    startup_log_handler = BufferedStartupLogHandler()
    root_logger.addHandler(startup_log_handler)
    runtime_session_id = uuid.uuid4().hex
    logger.info(
        "Runtime diagnostics:\n%s",
        format_runtime_diagnostics(
            collect_runtime_diagnostics(session_id=runtime_session_id)
        ),
    )
    logger.info("%s starting...", APP_DISPLAY_NAME)
    if offline_requested:
        logger.info(
            "Offline mode: network access is disabled; cached long-lived data "
            "is used when present"
        )
        if offline_disabled_layers:
            logger.info(
                "Offline mode: turned off layers that need fresh data: %s",
                ", ".join(offline_disabled_layers),
            )

    try:
        _verify_ephemeris_for_launch()
        _verify_overturemaps_for_launch(
            float(getattr(args, "urban_outline_opacity", 0.0)),
            show_dialog=gui_launcher,
        )
    except LaunchSetupError:
        raise SystemExit(1)

    theme = THEME_STYLES_BY_PRESET.get(args.theme, THEME_STYLES_BY_PRESET["night"])
    star_catalog = _load_star_catalog_for_launch(args.vmag_limit)
    dso_catalog = _load_dso_catalog_for_launch()
    cloud_voxel_mark_style = CloudVoxelMarkStyle.from_cli(args.cloud_stripe)
    visual_preset = args.theme
    star_visibility_boost = theme.star_visibility_boost
    vmag_brightness_scale = -math.log10(args.vmag_brightness_multiplier)
    if gui_profile is not None:
        load_city_func, save_city_func, load_geometry_func, save_geometry_func = (
            _make_gui_profile_io(gui_profile)
        )
    else:
        load_city_func = load_last_city
        save_city_func = save_last_city
        load_geometry_func = load_last_window_geometry
        save_geometry_func = save_last_window_geometry
    catalogs = prepare_window_catalogs(
        star_catalog,
        dso_catalog=dso_catalog,
        vmag_brightness_scale=vmag_brightness_scale,
    )
    view_center = (args.view_center_alt, args.view_center_az)
    view_center = (
        min(OBSERVER_MAX_ALT_DEG, max(OBSERVER_MIN_ALT_DEG, view_center[0])),
        view_center[1] % 360,
    )
    user_options = prepare_window_user_options(
        sky_disc_alpha=args.sky_opacity,
        sky_disc_altaz_rings=args.sky_disc_altaz_rings,
        sky_disc_altaz_rings_hover=args.sky_disc_altaz_rings_hover,
        night_light_opacity=args.night_light_opacity,
        road_light_opacity=float(
            getattr(args, "road_light_opacity", ROAD_LIGHT_DEFAULT_OPACITY)
        ),
        diffuse_sky_source=str(getattr(args, "diffuse_sky_source", "gaia")),
        akari_ir_bands_opacity=float(
            getattr(args, "akari_ir_bands_opacity", 0.20)
        ),
        ridge_glow_opacity=args.ridge_glow_opacity,
        cloud_disc_alpha=args.cloud_opacity,
        precipitation_opacity=float(getattr(args, "precipitation_opacity", 0.0)),
        geo_satellite=bool(args.geo_satellite),
        satellite_opacity=args.satellite_opacity,
        aircraft_opacity=args.aircraft_opacity,
        meteor_trails_opacity=float(getattr(args, "meteor_trails_opacity", 0.5)),
        meteor_trails_max_candidates=int(
            getattr(args, "meteor_trails_max_candidates", 150)
        ),
        tropical_cyclone_opacity=args.tropical_cyclone_opacity,
        terrain_horizon_opacity=args.terrain_horizon_opacity,
        earth_guide_opacity=args.earth_guide_opacity,
        urban_outline_opacity=args.urban_outline_opacity,
        water_overlay_opacity=args.water_surface_opacity,
        overlay_font_size=args.overlay_font_size,
        moon_style=str(getattr(args, "moon_style", "marker")),
        moon_scale=int(getattr(args, "moon_scale", 1)),
        bright_bodies_mode=args.bright_bodies,
        star_base_radius=args.star_base_radius,
        vmag_limit=args.vmag_limit,
        twinkle_count=getattr(args, "twinkle_count", 30),
        visual_preset=visual_preset,
        star_visibility_boost=star_visibility_boost,
        asterism_opacity=getattr(args, "asterism_opacity", None),
        visibility_boost=args.visibility_boost,
        display_tone_curve=getattr(args, "display_tone_curve", None),
        show_dso_initial=args.show_dso_initial,
        show_asterisms_initial=args.show_asterisms_initial,
        show_guidelines_initial=args.show_guidelines_initial,
        observation_info_mode=args.observation_info,
        sky_disc_gui_allowed=args.sky_opacity > 0.0,
        cloud_gui_allowed=args.cloud_opacity > 0.0,
        satellite_gui_allowed=args.satellite_opacity > 0.0,
        aircraft_gui_allowed=args.aircraft_opacity > 0.0,
        meteor_trails_gui_allowed=(
            float(getattr(args, "meteor_trails_opacity", 0.5)) > 0.0
        ),
        tropical_cyclone_gui_allowed=args.tropical_cyclone_opacity > 0.0,
        terrain_horizon_gui_allowed=args.terrain_horizon_opacity > 0.0,
        earth_guide_gui_allowed=args.earth_guide_opacity > 0.0,
        night_light_gui_allowed=args.night_light_opacity > 0.0,
        road_light_gui_allowed=(
            float(getattr(args, "road_light_opacity", ROAD_LIGHT_DEFAULT_OPACITY))
            > 0.0
        ),
        akari_ir_bands_gui_allowed=(
            is_molecular_cloud_cache_available(
                str(getattr(args, "diffuse_sky_source", "gaia"))
            )
            and float(getattr(args, "akari_ir_bands_opacity", 0.20)) > 0.0
        ),
        urban_outline_gui_allowed=args.urban_outline_opacity > 0.0,
        initial_display_mode=str(
            getattr(args, "initial_display_mode", DISPLAY_MODE_NORMAL)
        ),
    )
    runtime_options = prepare_window_runtime_options(
        delta_t=timedelta(0),
        sky_update_interval=args.sky_update_interval,
        urban_outline_radius_km=args.urban_outline_radius_km,
        urban_outline_wall_radius_km=getattr(args, "urban_outline_wall_radius_km", DEFAULT_WALL_RADIUS_KM),
        urban_outline_skyscraper_radius_km=args.urban_outline_skyscraper_radius_km,
        urban_outline_max_candidates=args.urban_outline_max_candidates,
        road_light_max_candidates=getattr(
            args, "road_light_max_candidates", 5000
        ),
        urban_outline_skyscraper_only=args.urban_outline_skyscraper_only,
        urban_outline_download_timeout_seconds=args.urban_outline_download_timeout_seconds,
        cloud_voxel_mark_style=cloud_voxel_mark_style,
        visibility_boost=args.visibility_boost,
        star_render_expected_width=args.expected_render_width,
        content_fov_deg=args.content_fov_deg,
        window_geometry_arg=args.window_geometry,
        window_frame_mode=args.window_frame,
        load_last_window_geometry=load_geometry_func,
        save_last_window_geometry=save_geometry_func,
    )
    window_cls = SkyWindow if args.window_frame == "frameless" else StandardSkyWindow
    main_win = window_cls(
        ViewerData(
            location=(0.0, 0.0),
            timezone_name="UTC",
            city_name="Loading...",
            view_center=view_center,
            edge_fov_deg=args.edge_fov_deg,
            vertical_fov_deg=getattr(args, "vertical_fov_deg", None),
            content_fov_deg=args.content_fov_deg,
            observer_height_m=1.7
            if args.observer_height_m is None
            else args.observer_height_m,
            height_add_m=1.7
            if args.observer_height_m is None
            else args.observer_height_m,
            ground_elevation_m=0.0,
            location_height_label=None,
            location_height_m=0.0,
        ),
        catalogs,
        user_options=user_options,
        runtime_options=runtime_options,
        services=services,
        defer_initial_load=True,
    )
    main_win._search_view_center_alt_specified = bool(
        getattr(args, "view_center_alt_specified", False)
    )
    main_win._search_view_center_az_specified = bool(
        getattr(args, "view_center_az_specified", False)
    )
    startup_log_overlay = main_win._ensure_startup_log_overlay()
    startup_log_handler.set_consumer(startup_log_overlay.append_line)
    startup_log_overlay.show()
    startup_log_overlay.raise_()
    main_win._raise_overlay_widgets()
    main_win.show()
    app.setQuitOnLastWindowClosed(True)
    app.processEvents()

    close_on_startup_error = bool(getattr(args, "close_on_startup_error", False))
    startup_handler_attached = True
    pending_startup_search_target = None

    def _detach_startup_logging(*, hide_overlay: bool) -> None:
        nonlocal startup_handler_attached
        if not startup_handler_attached:
            return
        startup_log_handler.set_consumer(None)
        if hide_overlay:
            main_win._hide_startup_log_overlay()
        root_logger.removeHandler(startup_log_handler)
        startup_handler_attached = False

    startup_error = False
    if getattr(args, "clear_long_lived_cache", False):
        try:
            logger.info("Clearing long-lived cache on user request...")
            clear_long_lived_cache()
        except LongLivedCacheClearCooldownError as exc:
            logger.error("Startup failed: %s", exc)
            startup_error = True

    if startup_error:
        main_win._raise_overlay_widgets()
        if close_on_startup_error:
            QTimer.singleShot(0, lambda: app.exit(1))
    else:
        startup_bootstrap = _StartupBootstrap(
            args=args,
            catalogs=catalogs,
            view_center=view_center,
            load_last_city_func=load_city_func,
            save_last_city_func=save_city_func,
            services=services,
        )

        def _on_initial_loaded() -> None:
            nonlocal pending_startup_search_target
            if not startup_reveal_gate.mark_initial_loaded():
                return
            _detach_startup_logging(hide_overlay=True)
            if pending_startup_search_target is not None:
                target = pending_startup_search_target
                pending_startup_search_target = None
                QTimer.singleShot(
                    0,
                    lambda: main_win._jump_to_search_target(target),
                )

        def _on_startup_terrain_resolved(_payload: object) -> None:
            nonlocal pending_startup_search_target
            if not startup_reveal_gate.mark_terrain_resolved():
                return
            _detach_startup_logging(hide_overlay=True)
            if pending_startup_search_target is not None:
                target = pending_startup_search_target
                pending_startup_search_target = None
                QTimer.singleShot(
                    0,
                    lambda: main_win._jump_to_search_target(target),
                )

        def _on_startup_ready(payload: dict[str, Any]) -> None:
            nonlocal pending_startup_search_target
            data = dict(payload)
            viewer_data = data["viewer_data"]
            delta_t = data["delta_t"]
            pending_startup_search_target = data.get("startup_search_target")
            main_win.apply_startup_delta_t(delta_t)
            main_win.apply_startup_viewer_data(viewer_data)
            main_win.start_initial_data_load()

        def _on_startup_failed(_message: str) -> None:
            if close_on_startup_error:
                QTimer.singleShot(0, lambda: app.exit(1))

        startup_reveal_gate = _StartupRevealGate(
            requires_terrain=main_win.terrain_horizon_opacity > 0.0
        )
        main_win.initial_data_loaded.connect(_on_initial_loaded)
        if main_win.terrain_horizon_opacity > 0.0:
            terrain_horizon_controller = main_win._terrain_horizon_controller
            if terrain_horizon_controller is None:
                raise RuntimeError("Terrain horizon controller is unavailable")
            terrain_horizon_controller.terrain_ready.connect(
                _on_startup_terrain_resolved
            )
            terrain_horizon_controller.terrain_failed.connect(
                _on_startup_terrain_resolved
            )
        startup_bootstrap.finished.connect(_on_startup_ready)
        startup_bootstrap.failed.connect(_on_startup_failed)
        QTimer.singleShot(0, startup_bootstrap.start)

    exit_code = app.exec()
    _detach_startup_logging(hide_overlay=False)
    sys.exit(exit_code)


if __name__ == "__main__":
    main()
