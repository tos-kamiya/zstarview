from __future__ import annotations

from collections.abc import Callable
from datetime import datetime, timedelta, timezone
from typing import TYPE_CHECKING, cast

from PySide6.QtCore import QPointF, QRectF, Qt, QUrl
from PySide6.QtGui import (
    QAction,
    QColor,
    QDesktopServices,
    QIcon,
    QKeySequence,
    QPainter,
    QPen,
    QPixmap,
    QPolygonF,
)
from PySide6.QtWidgets import QApplication, QMenu, QMenuBar, QWidget

from ..__about__ import __version__
from ..night_lights_constants import NIGHT_LIGHTS_GLOW_RGB
from ..overlay_time import overlay_availability_for_delta
from ..paths import (
    CLOUD_UPDATE_INTERVAL,
    DEFAULT_GUIDE_STYLE,
    DEFAULT_OVERLAY_STYLES,
    OBSERVER_MAX_ALT_DEG,
    OBSERVER_MIN_ALT_DEG,
)
from .display_mode import (
    DISPLAY_MODE_INVERTED_CITY,
    DISPLAY_MODE_NORMAL,
    apply_display_mode,
)
from .license_dialog import LicenseDialog
from .window_shared_state import SkyWindowSharedState

OPEN_METEO_TERMS_URL = "https://open-meteo.com/en/terms"

_MENU_SKY_COLOR_LEGEND_RGB = (92, 148, 214)
_MENU_CLOUD_LEGEND_RGB = (212, 220, 232)
_MENU_METEOR_LEGEND_RGB = (232, 238, 248)
_MENU_ROAD_LIGHTS_LEGEND_RGB = (255, 206, 128)


def _dark_menu_stylesheet() -> str:
    """Return the dark instrument stylesheet shared by popup and sub-menus."""
    return (
        "QMenu {"
        " background-color: rgb(15, 19, 27);"
        " color: rgb(220, 228, 240);"
        " border: 1px solid rgba(186, 204, 228, 72);"
        " padding: 4px 3px;"
        "}"
        "QMenu::item {"
        " background-color: transparent;"
        " padding: 3px 22px 3px 8px;"
        " margin: 0px 3px;"
        " border-radius: 4px;"
        "}"
        "QMenu::item:selected {"
        " background-color: rgba(176, 204, 238, 42);"
        " color: rgb(246, 250, 255);"
        "}"
        "QMenu::item:disabled {"
        " color: rgba(164, 176, 194, 118);"
        "}"
        "QMenu::separator {"
        " height: 1px;"
        " background: rgba(186, 204, 228, 36);"
        " margin: 3px 10px;"
        "}"
        "QMenu::icon {"
        " padding-left: 4px;"
        "}"
        "QMenu::right-arrow {"
        " width: 8px;"
        " height: 8px;"
        " margin-right: 6px;"
        "}"
    )


def _render_checkable_layer_pixmap(
    *,
    checked: bool,
    disabled: bool,
    legend_rgb: tuple[int, int, int] | None,
) -> QPixmap:
    """Render a crisp 16x16 HiDPI check-badge tinted by optional layer color."""
    dpr = 2.0
    logical_size = 16
    pixmap = QPixmap(int(logical_size * dpr), int(logical_size * dpr))
    pixmap.setDevicePixelRatio(dpr)
    pixmap.fill(Qt.GlobalColor.transparent)
    painter = QPainter(pixmap)
    try:
        painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        box_rect = QRectF(2.0, 2.0, 12.0, 12.0)
        alpha_scale = 0.38 if disabled else 1.0
        rgb = legend_rgb if legend_rgb is not None else (176, 198, 226)
        luma = 0.2126 * rgb[0] + 0.7152 * rgb[1] + 0.0722 * rgb[2]

        if checked:
            if legend_rgb is not None:
                fill = QColor(rgb[0], rgb[1], rgb[2], int(round(218 * alpha_scale)))
                border = QColor(rgb[0], rgb[1], rgb[2], int(round(248 * alpha_scale)))
                check_rgb = (12, 16, 24) if luma >= 148.0 else (244, 248, 255)
            else:
                fill = QColor(172, 198, 230, int(round(72 * alpha_scale)))
                border = QColor(208, 224, 246, int(round(196 * alpha_scale)))
                check_rgb = (238, 245, 255)
            painter.setBrush(fill)
            painter.setPen(QPen(border, 1.1))
            painter.drawRoundedRect(box_rect, 3.0, 3.0)

            check_pen = QPen(QColor(*check_rgb, int(round(245 * alpha_scale))), 1.7)
            check_pen.setCapStyle(Qt.PenCapStyle.RoundCap)
            check_pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
            painter.setPen(check_pen)
            painter.setBrush(Qt.BrushStyle.NoBrush)
            painter.drawPolyline(
                QPolygonF(
                    [
                        QPointF(4.9, 8.2),
                        QPointF(7.1, 10.5),
                        QPointF(11.3, 5.6),
                    ]
                )
            )
        else:
            fill = QColor(18, 24, 34, int(round(145 * alpha_scale)))
            border_alpha = int(round((175 if legend_rgb is not None else 108) * alpha_scale))
            border = QColor(rgb[0], rgb[1], rgb[2], border_alpha)
            painter.setBrush(fill)
            painter.setPen(QPen(border, 1.25 if legend_rgb is not None else 1.1))
            painter.drawRoundedRect(box_rect, 3.0, 3.0)
    finally:
        painter.end()
    return pixmap


def _attach_layer_menu_icon(
    action: object,
    legend_rgb: tuple[int, int, int] | None = None,
) -> None:
    """Attach a stateful checkable layer icon to a real QAction."""
    if not isinstance(action, QAction):
        return
    icon = _build_checkable_layer_icon(legend_rgb)
    if icon is not None:
        action.setIcon(icon)
        action.setIconVisibleInMenu(True)


def _build_checkable_layer_icon(
    legend_rgb: tuple[int, int, int] | None = None,
) -> QIcon | None:
    """Create a stateful QIcon for checkable Layers menu items."""
    if QApplication.instance() is None:
        return None
    icon = QIcon()
    icon.addPixmap(
        _render_checkable_layer_pixmap(checked=True, disabled=False, legend_rgb=legend_rgb),
        QIcon.Mode.Normal,
        QIcon.State.On,
    )
    icon.addPixmap(
        _render_checkable_layer_pixmap(checked=False, disabled=False, legend_rgb=legend_rgb),
        QIcon.Mode.Normal,
        QIcon.State.Off,
    )
    icon.addPixmap(
        _render_checkable_layer_pixmap(checked=True, disabled=True, legend_rgb=legend_rgb),
        QIcon.Mode.Disabled,
        QIcon.State.On,
    )
    icon.addPixmap(
        _render_checkable_layer_pixmap(checked=False, disabled=True, legend_rgb=legend_rgb),
        QIcon.Mode.Disabled,
        QIcon.State.Off,
    )
    return icon


def _dark_menu_bar_stylesheet() -> str:
    """Return the dark instrument stylesheet for the standard window menu bar."""
    return (
        "QMenuBar {"
        " background-color: rgb(12, 16, 23);"
        " color: rgb(214, 224, 238);"
        " border-bottom: 1px solid rgba(186, 204, 228, 44);"
        " padding: 2px 4px;"
        "}"
        "QMenuBar::item {"
        " background-color: transparent;"
        " padding: 4px 10px;"
        " border-radius: 4px;"
        "}"
        "QMenuBar::item:selected {"
        " background-color: rgba(176, 204, 238, 42);"
        " color: rgb(246, 250, 255);"
        "}"
    )


def _apply_dark_menu_style(menu: object) -> None:
    """Apply the dark instrument stylesheet to real Qt QMenu / QMenuBar instances."""
    if isinstance(menu, QMenu):
        menu.setStyleSheet(_dark_menu_stylesheet())
    elif isinstance(menu, QMenuBar):
        menu.setStyleSheet(_dark_menu_bar_stylesheet())


def open_open_meteo_terms() -> None:
    QDesktopServices.openUrl(QUrl(OPEN_METEO_TERMS_URL))


if TYPE_CHECKING:
    # The mixin is only composed into QWidget-based windows; expose that base
    # so menus and actions can use the window as their Qt parent.
    _ActionsMixinBase = QWidget
else:
    _ActionsMixinBase = object


class SkyWindowActionsMixin(SkyWindowSharedState, _ActionsMixinBase):
    def _build_window_menu(self) -> None:
        """Build window actions and the popup menu shared by chrome implementations."""
        from . import window as window_module

        menu_class = window_module.QMenu
        self.menu = menu_class("Menu", self)
        self.file_menu = menu_class("File", self)
        self.search_menu = menu_class("Search", self)
        self.observer_view_menu = menu_class("View Direction", self)
        self.display_menu = menu_class("Layers", self)
        self.help_menu = menu_class("Help", self)
        for menu_widget in (
            self.menu,
            self.file_menu,
            self.search_menu,
            self.observer_view_menu,
            self.display_menu,
            self.help_menu,
        ):
            _apply_dark_menu_style(menu_widget)
        if not self._frameless_window:
            self.menu.addMenu(self.file_menu)
        self.menu.addMenu(self.search_menu)
        self.menu.addMenu(self.display_menu)
        self.menu.addMenu(self.observer_view_menu)
        self.menu.addMenu(self.help_menu)

        self._add_menu_action(
            self.observer_view_menu,
            f"Rotate Left (-{self.state.rotation_step:.0f}°)",
            triggered=lambda: self._rotate_view(
                d_az=-self.state.rotation_step, interactive_viewport=True
            ),
        )
        self._add_menu_action(
            self.observer_view_menu,
            f"Rotate Right (+{self.state.rotation_step:.0f}°)",
            triggered=lambda: self._rotate_view(
                d_az=+self.state.rotation_step, interactive_viewport=True
            ),
        )
        self._action_raise_view = self._add_menu_action(
            self.observer_view_menu,
            f"Raise View (+{self.state.rotation_step:.0f}° alt)",
            triggered=lambda: self._rotate_view(
                d_alt=+self.state.rotation_step, interactive_viewport=True
            ),
        )
        self._action_lower_view = self._add_menu_action(
            self.observer_view_menu,
            f"Lower View (-{self.state.rotation_step:.0f}° alt)",
            triggered=lambda: self._rotate_view(
                d_alt=-self.state.rotation_step, interactive_viewport=True
            ),
        )

        self.observer_view_menu.addSeparator()
        self._add_menu_action(
            self.observer_view_menu,
            "Set View Center...",
            triggered=self._open_view_direction_dialog,
        )

        self.observer_view_menu.addSeparator()
        self._add_menu_action(
            self.search_menu,
            "Jump to Named Star...",
            shortcut=QKeySequence("Ctrl+J"),
            triggered=self._open_named_star_jump_dialog,
        )
        self._add_menu_action(
            self.search_menu,
            "Search Objects...",
            shortcut=QKeySequence("Ctrl+F"),
            triggered=self._open_named_star_search_dialog,
        )
        self._add_menu_action(
            self.search_menu,
            "Search Places...",
            triggered=self._open_place_search_dialog,
        )

        self.search_menu.addSeparator()
        self._add_menu_action(
            self.search_menu,
            "Clear Search Result",
            triggered=self._clear_search_results,
        )

        theme = getattr(self, "theme", None)
        overlays = getattr(theme, "overlays", DEFAULT_OVERLAY_STYLES)
        guide_style = getattr(theme, "guide_style", DEFAULT_GUIDE_STYLE)

        self.display_menu.addSeparator()
        vmag_limit_action = self._add_menu_action(
            self.display_menu,
            self._vmag_limit_menu_text(),
        )
        vmag_limit_action.setEnabled(False)
        self._action_moon_option = self._add_checkable_menu_action(
            self.display_menu,
            "Moon Option",
            checked=SkyWindowActionsMixin._moon_toggle_active(self),
            shortcut=QKeySequence(Qt.Key.Key_M),
            triggered=self.toggle_moon_option,
        )
        _attach_layer_menu_icon(self._action_moon_option)
        self._action_toggle_dso = self._add_checkable_menu_action(
            self.display_menu,
            "DSO",
            checked=self.show_dso,
            enabled=self.dso_catalog_np is not None,
            shortcut=QKeySequence(Qt.Key.Key_D),
            triggered=self.toggle_dso,
        )
        _attach_layer_menu_icon(self._action_toggle_dso, overlays.dso.rgb)
        self._action_toggle_asterisms = self._add_checkable_menu_action(
            self.display_menu,
            "Asterisms",
            checked=self.show_asterisms,
            enabled=bool(getattr(self, "_asterism_toggle_supported", True)),
            shortcut=QKeySequence(Qt.Key.Key_P),
            triggered=self.toggle_asterisms,
        )
        _attach_layer_menu_icon(self._action_toggle_asterisms, overlays.asterism.rgb)
        if hasattr(self, "_akari_ir_bands_toggle_supported"):
            self._action_toggle_akari_ir_bands = self._add_checkable_menu_action(
                self.display_menu,
                "Diffuse sky",
                checked=float(getattr(self, "akari_ir_bands_opacity", 0.40)) > 0.0,
                enabled=self._akari_ir_bands_toggle_supported,
                shortcut=QKeySequence(Qt.Key.Key_K),
                triggered=getattr(self, "toggle_akari_ir_bands", lambda: None),
            )
            _attach_layer_menu_icon(self._action_toggle_akari_ir_bands)
        else:
            self._action_toggle_akari_ir_bands = None
        self._action_toggle_twinkle = self._add_checkable_menu_action(
            self.display_menu,
            "Twinkle",
            checked=bool(getattr(self, "twinkle_enabled", False)),
            enabled=int(getattr(self, "twinkle_count", 0)) > 0,
            triggered=self.toggle_twinkle,
        )
        _attach_layer_menu_icon(self._action_toggle_twinkle)
        self._action_toggle_guidelines = self._add_checkable_menu_action(
            self.display_menu,
            "Sky Guides",
            checked=self.show_guidelines,
            shortcut=QKeySequence(Qt.Key.Key_G),
            triggered=self.toggle_guidelines,
        )
        _attach_layer_menu_icon(self._action_toggle_guidelines, guide_style.horizon_rgb)
        self.display_menu.addSeparator()
        self._action_toggle_sky_disc = self._add_checkable_menu_action(
            self.display_menu,
            "Sky Color",
            checked=self.sky_disc_alpha > 0.0,
            shortcut=QKeySequence(Qt.Key.Key_S),
            triggered=self.toggle_sky_disc,
        )
        _attach_layer_menu_icon(self._action_toggle_sky_disc, _MENU_SKY_COLOR_LEGEND_RGB)
        self._action_toggle_clouds = self._add_checkable_menu_action(
            self.display_menu,
            "Clouds",
            checked=self.cloud_disc_alpha > 0.0,
            shortcut=QKeySequence(Qt.Key.Key_C),
            triggered=self.toggle_clouds,
        )
        _attach_layer_menu_icon(self._action_toggle_clouds, _MENU_CLOUD_LEGEND_RGB)
        self._action_toggle_geo_satellite = self._add_checkable_menu_action(
            self.display_menu,
            "Geo-satellite",
            checked=self._geo_satellite_enabled
            and self._geo_satellite_toggle_supported(),
            enabled=self._geo_satellite_toggle_supported(),
            triggered=self.toggle_geo_satellite,
        )
        _attach_layer_menu_icon(self._action_toggle_geo_satellite)
        self._action_toggle_precipitation = self._add_checkable_menu_action(
            self.display_menu,
            "Forecast Precipitation",
            checked=float(getattr(self, "precipitation_opacity", 0.0)) > 0.0,
            enabled=bool(getattr(self, "_precipitation_toggle_supported", False)),
            triggered=getattr(self, "toggle_precipitation", lambda: None),
        )
        _attach_layer_menu_icon(self._action_toggle_precipitation)
        self._action_toggle_tropical_cyclone = self._add_checkable_menu_action(
            self.display_menu,
            "Typhoon / Cyclone",
            checked=self.show_tropical_cyclone_overlay,
            enabled=self._tropical_cyclone_toggle_supported,
            triggered=self.toggle_tropical_cyclone_overlay,
        )
        _attach_layer_menu_icon(self._action_toggle_tropical_cyclone)
        self._action_toggle_aircraft = self._add_checkable_menu_action(
            self.display_menu,
            "Aircraft",
            checked=self.aircraft_opacity > 0.0,
            shortcut=QKeySequence(Qt.Key.Key_A),
            triggered=self.toggle_aircraft,
        )
        _attach_layer_menu_icon(self._action_toggle_aircraft, overlays.aircraft.rgb)
        self._action_toggle_satellites = self._add_checkable_menu_action(
            self.display_menu,
            "Satellites",
            checked=self.satellite_opacity > 0.0,
            shortcut=QKeySequence(Qt.Key.Key_I),
            triggered=self.toggle_satellites,
        )
        _attach_layer_menu_icon(self._action_toggle_satellites, overlays.satellite.rgb)
        self._action_toggle_meteors = self._add_checkable_menu_action(
            self.display_menu,
            "Meteor trails",
            checked=float(getattr(self, "meteor_opacity", 0.0)) > 0.0,
            enabled=bool(getattr(self, "_meteor_gui_allowed", True)),
            triggered=getattr(self, "toggle_meteors", lambda: None),
        )
        _attach_layer_menu_icon(self._action_toggle_meteors, _MENU_METEOR_LEGEND_RGB)
        self.display_menu.addSeparator()
        self._action_toggle_terrain_horizon = self._add_checkable_menu_action(
            self.display_menu,
            "Terrain Horizon",
            checked=self.terrain_horizon_opacity > 0.0,
            shortcut=QKeySequence(Qt.Key.Key_T),
            triggered=self.toggle_terrain_horizon,
        )
        _attach_layer_menu_icon(self._action_toggle_terrain_horizon, overlays.terrain_horizon.rgb)
        self._action_toggle_earth_guide = self._add_checkable_menu_action(
            self.display_menu,
            "Earth Guide",
            checked=self.earth_guide_opacity > 0.0,
            shortcut=QKeySequence(Qt.Key.Key_E),
            triggered=self.toggle_earth_guide,
        )
        _attach_layer_menu_icon(self._action_toggle_earth_guide, overlays.earth_guide.rgb)
        self._action_toggle_water_overlay = self._add_checkable_menu_action(
            self.display_menu,
            "Water Surface",
            checked=self.water_overlay_opacity > 0.0,
            enabled=self._water_overlay_action_enabled(),
            shortcut=QKeySequence(Qt.Key.Key_W),
            triggered=self.toggle_water_overlay,
        )
        _attach_layer_menu_icon(self._action_toggle_water_overlay, overlays.water.rgb)
        self._action_toggle_night_lights = self._add_checkable_menu_action(
            self.display_menu,
            "Night Lights",
            checked=self.night_light_opacity > 0.0,
            enabled=bool(self._night_light_toggle_supported),
            shortcut=QKeySequence(Qt.Key.Key_L),
            triggered=self.toggle_night_lights,
        )
        _attach_layer_menu_icon(self._action_toggle_night_lights, NIGHT_LIGHTS_GLOW_RGB)
        self._action_toggle_road_lights = self._add_checkable_menu_action(
            self.display_menu,
            "Road Lights",
            checked=self.road_night_lights_opacity > 0.0,
            enabled=self._road_light_toggle_supported,
            shortcut=QKeySequence(Qt.Key.Key_R),
            triggered=self.toggle_road_lights,
        )
        _attach_layer_menu_icon(self._action_toggle_road_lights, _MENU_ROAD_LIGHTS_LEGEND_RGB)
        self._action_toggle_urban_outline = self._add_checkable_menu_action(
            self.display_menu,
            "Urban Outline",
            checked=self.urban_outline_opacity > 0.0,
            shortcut=QKeySequence(Qt.Key.Key_U),
            triggered=self.toggle_urban_outline,
        )
        _attach_layer_menu_icon(self._action_toggle_urban_outline, overlays.urban_outline.rgb)

        self.display_menu.addSeparator()
        self._action_toggle_observation_info = self._add_checkable_menu_action(
            self.display_menu,
            "Observation Info",
            checked=self.show_observation_info,
            enabled=self.observation_info_mode != "off",
            triggered=self.toggle_observation_info,
        )
        _attach_layer_menu_icon(self._action_toggle_observation_info)

        restore_aspect_ratio_action = self._add_menu_action(
            self.file_menu,
            "Restore Aspect Ratio",
            triggered=self.restore_window_aspect_ratio,
        )
        self._action_restore_aspect_ratio = restore_aspect_ratio_action
        restore_default_size_action = self._add_menu_action(
            self.file_menu,
            "Default Window Size",
            triggered=self._restore_default_window_size,
        )
        fit_to_screen_action = self._add_menu_action(
            self.file_menu,
            "Fit to Screen",
            triggered=self._fit_client_area_to_screen,
        )
        fullscreen_action = self._add_menu_action(
            self.file_menu,
            "Fullscreen",
            shortcut=QKeySequence(Qt.Key.Key_F11),
            triggered=self.toggle_fullscreen,
        )

        exit_action = self._add_menu_action(
            self.file_menu,
            "Exit",
            shortcut=QKeySequence(Qt.Key.Key_Q),
            triggered=self._request_application_quit,
        )

        self._add_menu_action(
            self.help_menu,
            "Open-Meteo Terms...",
            triggered=open_open_meteo_terms,
        )
        self._add_menu_action(
            self.help_menu,
            "Licenses and Data Sources...",
            triggered=lambda: LicenseDialog(cast(QWidget, self)).exec(),
        )
        version_action = self._add_menu_action(
            self.help_menu,
            f"Version {__version__}",
        )
        version_action.setEnabled(False)

        if self._frameless_window:
            self.menu.addSeparator()
            self.menu.addAction(restore_aspect_ratio_action)
            self.menu.addAction(restore_default_size_action)
            self.menu.addAction(fit_to_screen_action)
            self.menu.addAction(fullscreen_action)
            self.menu.addSeparator()
            self.menu.addAction(exit_action)

    def _create_menu_action(self, menu: QMenu, text: str) -> QAction:
        """Create a menu action and add it to the target menu."""
        action = QAction(text, self)
        menu.addAction(action)
        return action

    def _add_menu_action(
        self,
        menu: QMenu,
        text: str,
        *,
        shortcut: QKeySequence | str | int | None = None,
        enabled: bool = True,
        triggered: Callable[..., object] | None = None,
    ) -> QAction:
        """Create a non-checkable menu action."""
        action = self._create_menu_action(menu, text)
        if shortcut is not None:
            action.setShortcut(QKeySequence(shortcut))
            action.setShortcutContext(Qt.ShortcutContext.WindowShortcut)
            self.addAction(action)
        action.setEnabled(enabled)
        if triggered is not None:
            action.triggered.connect(triggered)
        return action

    def _add_checkable_menu_action(
        self,
        menu: QMenu,
        text: str,
        *,
        checked: bool = False,
        shortcut: QKeySequence | str | int | None = None,
        enabled: bool = True,
        triggered: Callable[..., object] | None = None,
    ) -> QAction:
        """Create a checkable menu action."""
        action = self._create_menu_action(menu, text)
        action.setCheckable(True)
        action.setChecked(checked)
        if shortcut is not None:
            action.setShortcut(QKeySequence(shortcut))
            action.setShortcutContext(Qt.ShortcutContext.WindowShortcut)
            self.addAction(action)
        action.setEnabled(enabled)
        if triggered is not None:
            action.triggered.connect(triggered)
        return action
    def _vmag_limit_menu_text(self) -> str:
        return f"Vmag limit {self.vmag_limit:.1f}"
    def _sync_view_altitude_actions(self) -> None:
        alt, _ = self.viewer_data.view_center
        if self._action_raise_view is not None:
            self._action_raise_view.setEnabled(float(alt) < OBSERVER_MAX_ALT_DEG)
        if self._action_lower_view is not None:
            self._action_lower_view.setEnabled(float(alt) > OBSERVER_MIN_ALT_DEG)
    def _sync_geo_satellite_action_state(self) -> None:
        if self._action_toggle_geo_satellite is None:
            return
        supported = self._geo_satellite_toggle_supported()
        self._action_toggle_geo_satellite.setEnabled(supported)
        self._action_toggle_geo_satellite.setChecked(
            bool(self._geo_satellite_enabled) and supported
        )

    def _sync_cloud_action_state(self) -> None:
        if self._action_toggle_clouds is None:
            return
        supported = bool(
            self._cloud_toggle_supported
            and self._cloud_gui_allowed
            and (self._clouddisc is not None or self._geo_satellite_enabled)
        )
        self._action_toggle_clouds.setEnabled(supported)
        self._action_toggle_clouds.setChecked(
            supported and float(self.cloud_disc_alpha) > 0.0
        )
    def _moon_toggle_target(self) -> tuple[str, int]:
        configured_style = str(
            getattr(
                self,
                "_configured_moon_style",
                getattr(self, "moon_style", "marker"),
            )
        )
        configured_scale = int(
            getattr(
                self,
                "_configured_moon_scale",
                getattr(self, "moon_scale", 1),
            )
        )
        if configured_style == "marker" and configured_scale == 1:
            return "sphere", 5
        return configured_style, configured_scale

    def _moon_toggle_active(self) -> bool:
        target_style, target_scale = SkyWindowActionsMixin._moon_toggle_target(self)
        return (
            getattr(self, "moon_style", "marker") == target_style
            and getattr(self, "moon_scale", 1) == target_scale
        )

    def toggle_moon_option(self) -> None:
        target_style, target_scale = SkyWindowActionsMixin._moon_toggle_target(self)
        if SkyWindowActionsMixin._moon_toggle_active(self):
            self.moon_style = "marker"
            self.moon_scale = 1
        else:
            self.moon_style = target_style
            self.moon_scale = target_scale
        if (
            self._action_moon_option is not None
            and self._action_moon_option.isChecked()
            != SkyWindowActionsMixin._moon_toggle_active(self)
        ):
            self._action_moon_option.setChecked(
                SkyWindowActionsMixin._moon_toggle_active(self)
            )
        self.request_client_update()

    def toggle_clouds(self) -> None:
        if not self._cloud_toggle_supported or not self._cloud_gui_allowed:
            self._sync_cloud_action_state()
            return

        enable_clouds = self.cloud_disc_alpha <= 0.0
        self.cloud_disc_alpha = self._cloud_alpha_when_enabled if enable_clouds else 0.0
        self._sync_cloud_action_state()

        if enable_clouds:
            self.request_cloud_projection_update(reason="toggle-on")
            self.state.cloud_next_refresh_utc = datetime.now(timezone.utc) + timedelta(
                seconds=CLOUD_UPDATE_INTERVAL
            )
        else:
            self.state.cloud_next_refresh_utc = None

        self.request_client_update()

    def toggle_geo_satellite(self) -> None:
        if not self._geo_satellite_toggle_supported():
            self._sync_geo_satellite_action_state()
            return
        self._geo_satellite_enabled = not bool(self._geo_satellite_enabled)
        self._sync_geo_satellite_action_state()
        overlay_availability = overlay_availability_for_delta(
            self.delta_t, allow_cached_history=True
        )
        self._cloud_toggle_supported = overlay_availability.cloud and (
            self._clouddisc is not None or self._geo_satellite_enabled
        )
        if not self._cloud_toggle_supported:
            self.cloud_disc_alpha = 0.0
        self._sync_cloud_action_state()

        self.request_cloud_projection_update(reason="toggle-geo-satellite")

        self.state.cloud_next_refresh_utc = datetime.now(timezone.utc) + timedelta(
            seconds=CLOUD_UPDATE_INTERVAL
        )
        self.request_client_update()

    def toggle_satellites(self) -> None:
        if not self._satellite_toggle_supported or not self._satellite_gui_allowed:
            if self._action_toggle_satellites is not None:
                self._action_toggle_satellites.setChecked(self.satellite_opacity > 0.0)
            return

        enable_satellites = self.satellite_opacity <= 0.0
        self.satellite_opacity = (
            self._satellite_opacity_when_enabled if enable_satellites else 0.0
        )
        if (
            self._action_toggle_satellites is not None
            and self._action_toggle_satellites.isChecked() != enable_satellites
        ):
            self._action_toggle_satellites.setChecked(enable_satellites)

        if enable_satellites:
            self._enable_satellite_layer(reason="toggle-on")
        else:
            self._stop_satellite_timers()

        self.request_client_update()

    def toggle_aircraft(self) -> None:
        if not self._aircraft_toggle_supported or not self._aircraft_gui_allowed:
            if self._action_toggle_aircraft is not None:
                self._action_toggle_aircraft.setChecked(self.aircraft_opacity > 0.0)
            return

        enable_aircraft = self.aircraft_opacity <= 0.0
        self.aircraft_opacity = (
            self._aircraft_opacity_when_enabled if enable_aircraft else 0.0
        )
        if (
            self._action_toggle_aircraft is not None
            and self._action_toggle_aircraft.isChecked() != enable_aircraft
        ):
            self._action_toggle_aircraft.setChecked(enable_aircraft)

        if enable_aircraft:
            self._enable_aircraft_layer(reason="toggle-on")
        else:
            self._stop_aircraft_timers()

        self.request_client_update()

    def toggle_meteors(self) -> None:
        if not bool(getattr(self, "_meteor_gui_allowed", False)):
            if self._action_toggle_meteors is not None:
                self._action_toggle_meteors.setChecked(False)
            return
        enable = self.meteor_opacity <= 0.0
        self.meteor_opacity = self._meteor_opacity_when_enabled if enable else 0.0
        if self._action_toggle_meteors is not None:
            self._action_toggle_meteors.setChecked(enable)
        if enable:
            self.start_background_meteor_update(reason="toggle-on")
        else:
            self.state.meteor_next_refresh_utc = None
        self.request_client_update()

    def toggle_tropical_cyclone_overlay(self) -> None:
        if not self._tropical_cyclone_toggle_supported:
            if self._action_toggle_tropical_cyclone is not None:
                self._action_toggle_tropical_cyclone.setChecked(False)
            return

        if self.tropical_cyclone_opacity > 0.0:
            self._tropical_cyclone_opacity_when_enabled = self.tropical_cyclone_opacity
        enable_tropical_cyclone = self.tropical_cyclone_opacity <= 0.0
        self.tropical_cyclone_opacity = (
            self._tropical_cyclone_opacity_when_enabled
            if enable_tropical_cyclone
            else 0.0
        )
        self.show_tropical_cyclone_overlay = bool(self.tropical_cyclone_opacity > 0.0)
        if (
            self._action_toggle_tropical_cyclone is not None
            and self._action_toggle_tropical_cyclone.isChecked()
            != self.show_tropical_cyclone_overlay
        ):
            self._action_toggle_tropical_cyclone.setChecked(
                self.show_tropical_cyclone_overlay
            )
        cyclone_snapshots = self.tropical_cyclone_state.snapshots
        if self.show_tropical_cyclone_overlay and not cyclone_snapshots:
            self.start_background_tropical_cyclone_update(reason="toggle-on")
        self.request_client_update()

    def toggle_precipitation(self) -> None:
        if not self._precipitation_toggle_supported:
            if self._action_toggle_precipitation is not None:
                self._action_toggle_precipitation.setChecked(False)
            return

        enable_precipitation = self.precipitation_opacity <= 0.0
        self.precipitation_opacity = (
            self._precipitation_opacity_when_enabled
            if enable_precipitation
            else 0.0
        )
        if (
            self._action_toggle_precipitation is not None
            and self._action_toggle_precipitation.isChecked() != enable_precipitation
        ):
            self._action_toggle_precipitation.setChecked(enable_precipitation)
        if enable_precipitation:
            self.start_background_precipitation_update(reason="toggle-on")
        self._compositor.invalidate()
        self.request_client_update()

    def toggle_dso(self) -> None:
        if self.dso_catalog_np is None:
            self.show_dso = False
            if self._action_toggle_dso is not None:
                self._action_toggle_dso.setChecked(False)
            return
        self.show_dso = not self.show_dso
        if (
            self._action_toggle_dso is not None
            and self._action_toggle_dso.isChecked() != self.show_dso
        ):
            self._action_toggle_dso.setChecked(self.show_dso)
        self.request_client_update()

    def toggle_asterisms(self) -> None:
        self.show_asterisms = not self.show_asterisms
        if (
            self._action_toggle_asterisms is not None
            and self._action_toggle_asterisms.isChecked() != self.show_asterisms
        ):
            self._action_toggle_asterisms.setChecked(self.show_asterisms)
        self.request_client_update()

    def toggle_twinkle(self) -> None:
        """Temporarily toggle star twinkle for the current GUI session."""
        if int(getattr(self, "twinkle_count", 0)) <= 0:
            return
        self.twinkle_enabled = not bool(self.twinkle_enabled)
        if self._action_toggle_twinkle is not None:
            self._action_toggle_twinkle.setChecked(self.twinkle_enabled)
        self.state.twinkle_targets = ()
        self.state.twinkle_bucket = None
        if self.twinkle_enabled:
            self._update_twinkle()
        else:
            self.request_client_update()

    def toggle_guidelines(self) -> None:
        self.show_guidelines = not self.show_guidelines
        if (
            self._action_toggle_guidelines is not None
            and self._action_toggle_guidelines.isChecked() != self.show_guidelines
        ):
            self._action_toggle_guidelines.setChecked(self.show_guidelines)
        self.request_client_update()

    def toggle_observation_info(self) -> None:
        # If CLI explicitly disabled the overlay, the menu toggle should be inert.
        if self.observation_info_mode == "off":
            self.show_observation_info = False
            if (
                self._action_toggle_observation_info is not None
                and self._action_toggle_observation_info.isChecked()
                != self.show_observation_info
            ):
                self._action_toggle_observation_info.setChecked(
                    self.show_observation_info
                )
            return

        # Toggle visibility. When re-enabling and the overlay is pinned, ensure
        # the pinned position is enforced.
        self.show_observation_info = not self.show_observation_info

        if self.show_observation_info and self.observation_info_pinned:
            mode = self.observation_info_mode
            try:
                if mode == "bottom":
                    self.state.overlay_info_bottom_left = True
                elif mode == "top":
                    self.state.overlay_info_bottom_left = False
            except Exception:
                pass

        if (
            self._action_toggle_observation_info is not None
            and self._action_toggle_observation_info.isChecked()
            != self.show_observation_info
        ):
            self._action_toggle_observation_info.setChecked(self.show_observation_info)
        self.request_client_update()

    def toggle_sky_disc(self) -> None:
        if not self._sky_disc_gui_allowed:
            if self._action_toggle_sky_disc is not None:
                self._action_toggle_sky_disc.setChecked(self.sky_disc_alpha > 0.0)
            return
        enable_sky_disc_gradient = self.sky_disc_alpha <= 0.0
        self.sky_disc_alpha = (
            self._sky_disc_alpha_when_enabled if enable_sky_disc_gradient else 0.0
        )
        if (
            self._action_toggle_sky_disc is not None
            and self._action_toggle_sky_disc.isChecked() != enable_sky_disc_gradient
        ):
            self._action_toggle_sky_disc.setChecked(enable_sky_disc_gradient)
        self._compositor.invalidate()
        self.request_sky_data_update()
        self.request_client_update()

    def toggle_terrain_horizon(self) -> None:
        if not self._terrain_horizon_gui_allowed:
            if self._action_toggle_terrain_horizon is not None:
                self._action_toggle_terrain_horizon.setChecked(
                    self.terrain_horizon_opacity > 0.0
                )
            self._sync_water_overlay_action_enabled()
            return

        enable_terrain = self.terrain_horizon_opacity <= 0.0
        self.terrain_horizon_opacity = (
            self._terrain_horizon_opacity_when_enabled if enable_terrain else 0.0
        )
        if (
            self._action_toggle_terrain_horizon is not None
            and self._action_toggle_terrain_horizon.isChecked() != enable_terrain
        ):
            self._action_toggle_terrain_horizon.setChecked(enable_terrain)
        self._refresh_water_overlay_active_dots()
        self._sync_water_overlay_action_enabled()
        self._compositor.invalidate()
        if enable_terrain:
            self.start_background_terrain_horizon_update(reason="toggle-on")
        self.request_client_update()

    def toggle_water_overlay(self) -> None:
        if not self._water_overlay_action_enabled():
            if self._action_toggle_water_overlay is not None:
                self._action_toggle_water_overlay.setChecked(
                    self.water_overlay_opacity > 0.0
                )
            return

        enable_water_overlay = self.water_overlay_opacity <= 0.0
        self.water_overlay_opacity = (
            self._water_overlay_opacity_when_enabled if enable_water_overlay else 0.0
        )
        self.show_water_overlay_layer = self.water_overlay_opacity > 0.0
        if (
            self._action_toggle_water_overlay is not None
            and self._action_toggle_water_overlay.isChecked() != enable_water_overlay
        ):
            self._action_toggle_water_overlay.setChecked(enable_water_overlay)
        self.request_client_update()

    def toggle_earth_guide(self) -> None:
        if not self._earth_guide_gui_allowed:
            if self._action_toggle_earth_guide is not None:
                self._action_toggle_earth_guide.setChecked(
                    self.earth_guide_opacity > 0.0
                )
            return

        enable_earth_guide = self.earth_guide_opacity <= 0.0
        self.earth_guide_opacity = (
            self._earth_guide_opacity_when_enabled if enable_earth_guide else 0.0
        )
        if (
            self._action_toggle_earth_guide is not None
            and self._action_toggle_earth_guide.isChecked() != enable_earth_guide
        ):
            self._action_toggle_earth_guide.setChecked(enable_earth_guide)
        self._compositor.invalidate()
        self.request_client_update()

    def toggle_night_lights(self) -> None:
        if not bool(self._night_light_toggle_supported):
            if self._action_toggle_night_lights is not None:
                self._action_toggle_night_lights.setChecked(
                    self.night_light_opacity > 0.0
                )
            return

        enable_night_lights = self.night_light_opacity <= 0.0
        self.night_light_opacity = (
            self._night_light_opacity_when_enabled if enable_night_lights else 0.0
        )
        if (
            self._action_toggle_night_lights is not None
            and self._action_toggle_night_lights.isChecked() != enable_night_lights
        ):
            self._action_toggle_night_lights.setChecked(enable_night_lights)
        self.request_client_update()

    def toggle_road_lights(self) -> None:
        if not bool(self._road_light_toggle_supported):
            if self._action_toggle_road_lights is not None:
                self._action_toggle_road_lights.setChecked(
                    self.road_night_lights_opacity > 0.0
                )
            return

        enable_road_lights = self.road_night_lights_opacity <= 0.0
        self.road_night_lights_opacity = (
            self._road_light_opacity_when_enabled if enable_road_lights else 0.0
        )
        if (
            self._action_toggle_road_lights is not None
            and self._action_toggle_road_lights.isChecked() != enable_road_lights
        ):
            self._action_toggle_road_lights.setChecked(enable_road_lights)
        if enable_road_lights:
            self.start_background_road_night_lights_update(reason="toggle-on")
        self.request_client_update()

    def toggle_akari_ir_bands(self) -> None:
        if not self._akari_ir_bands_toggle_supported:
            if self._action_toggle_akari_ir_bands is not None:
                self._action_toggle_akari_ir_bands.setChecked(
                    self.akari_ir_bands_opacity > 0.0
                )
            return

        enable_akari_ir_bands = self.akari_ir_bands_opacity <= 0.0
        self.akari_ir_bands_opacity = (
            self._akari_ir_bands_opacity_when_enabled
            if enable_akari_ir_bands
            else 0.0
        )
        if (
            self._action_toggle_akari_ir_bands is not None
            and self._action_toggle_akari_ir_bands.isChecked() != enable_akari_ir_bands
        ):
            self._action_toggle_akari_ir_bands.setChecked(enable_akari_ir_bands)
        self.request_client_update()

    def toggle_urban_outline(self) -> None:
        if not self._urban_outline_gui_allowed:
            if self._action_toggle_urban_outline is not None:
                self._action_toggle_urban_outline.setChecked(
                    self.urban_outline_opacity > 0.0
                )
            return
        enable_urban_outline = self.urban_outline_opacity <= 0.0
        self.urban_outline_opacity = (
            self._urban_outline_opacity_when_enabled if enable_urban_outline else 0.0
        )
        self.show_urban_outline_layer = self.urban_outline_opacity > 0.0
        if (
            not enable_urban_outline
            and self.state.current_display_mode == DISPLAY_MODE_INVERTED_CITY
        ):
            self.inverted_city_enabled = apply_display_mode(
                self.state, DISPLAY_MODE_NORMAL
            )
        if (
            self._action_toggle_urban_outline is not None
            and self._action_toggle_urban_outline.isChecked() != enable_urban_outline
        ):
            self._action_toggle_urban_outline.setChecked(enable_urban_outline)
        if enable_urban_outline:
            self.start_background_urban_outline_update(reason="toggle-on")
        self.request_client_update()

    def restore_window_aspect_ratio(self) -> None:
        self.restore_client_aspect_ratio()
        self.request_client_update()

    def toggle_fullscreen(self) -> None:
        if self.isFullScreen():
            self.showNormal()
        else:
            self.showFullScreen()
