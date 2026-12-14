from __future__ import annotations

import time
from dataclasses import replace
from typing import TYPE_CHECKING, Any, cast

from PySide6.QtCore import QEvent, QObject, Qt
from PySide6.QtGui import QKeyEvent, QMouseEvent
from PySide6.QtWidgets import QApplication, QWidget

from ..types import ViewerData
from .view_direction import clamp_view_center_alt_az, resolve_view_direction_step
from .window_shared_state import SkyWindowSharedState

HOVER_REPAINT_INTERVAL_MS = 33
# Longest time an arrow-key auto-repeat waits for the previous rotation step
# to be painted before it rotates anyway.
VIEWPORT_ROTATION_PAINT_WAIT_S = 0.25

# Arrow key -> (altitude sign, azimuth sign) for one rotation step.
_ROTATION_KEY_DIRECTIONS: dict[int, tuple[int, int]] = {
    Qt.Key.Key_Left: (0, -1),
    Qt.Key.Key_Right: (0, 1),
    Qt.Key.Key_Up: (1, 0),
    Qt.Key.Key_Down: (-1, 0),
}
_DISALLOWED_PLAIN_KEY_MODIFIERS = (
    Qt.KeyboardModifier.ShiftModifier
    | Qt.KeyboardModifier.ControlModifier
    | Qt.KeyboardModifier.AltModifier
    | Qt.KeyboardModifier.MetaModifier
)


def _replace_viewer_data(viewer_data: ViewerData, /, **changes: object) -> ViewerData:
    return replace(viewer_data, **cast(Any, changes))


def _is_timelapse_active(owner: object) -> bool:
    checker = getattr(owner, "_timelapse_preview_active", None)
    if callable(checker):
        return bool(checker())
    state = getattr(owner, "state", None)
    return getattr(state, "timelapse_session", None) is not None


if TYPE_CHECKING:
    # The mixin is only composed into QWidget-based windows; expose that base
    # to the type checker so cooperative ``super()`` calls resolve.
    _InputMixinBase = QWidget
else:
    _InputMixinBase = object


class SkyWindowInputMixin(SkyWindowSharedState, _InputMixinBase):
    def eventFilter(self, watched: QObject, event: QEvent) -> bool:
        if isinstance(watched, QApplication):
            if event.type() in (QEvent.Type.KeyPress, QEvent.Type.KeyRelease):
                if self._startup_input_blocked():
                    return True
                key_event = event if isinstance(event, QKeyEvent) else None
                if key_event is not None:
                    key = key_event.key()
                    if key == Qt.Key.Key_F:
                        if event.type() == QEvent.Type.KeyPress:
                            if _is_timelapse_active(self):
                                return True
                            if (
                                QApplication.activePopupWidget() is None
                                and self.isActiveWindow()
                                and not (
                                    key_event.modifiers()
                                    & _DISALLOWED_PLAIN_KEY_MODIFIERS
                                )
                            ):
                                if not key_event.isAutoRepeat():
                                    self._start_timelapse_preview()
                                return True
                        elif _is_timelapse_active(self):
                            if not key_event.isAutoRepeat():
                                self._stop_timelapse_preview()
                            return True
                    if _is_timelapse_active(self) and self.isActiveWindow():
                        if event.type() == QEvent.Type.KeyPress:
                            return True
                    if key in {
                        Qt.Key.Key_Left,
                        Qt.Key.Key_Right,
                        Qt.Key.Key_Up,
                        Qt.Key.Key_Down,
                    }:
                        if (
                            QApplication.activePopupWidget() is None
                            and self.isActiveWindow()
                        ):
                            if event.type() == QEvent.Type.KeyPress:
                                self._handle_client_key_press(key_event)
                            else:
                                self._handle_client_key_release(key_event)
                            return True
        return super().eventFilter(watched, event)
    def _begin_interaction_mode(self) -> None:
        self.state.interaction_mode = True
        self._interaction_idle_timer.start()

    def _end_interaction_mode(self) -> None:
        if not self.state.interaction_mode:
            return
        self.state.interaction_mode = False
        self.request_sky_data_update(reason="interaction-idle")
        self.request_cloud_projection_update(reason="view-change-idle")
        self.start_background_terrain_horizon_update(reason="view-change-idle")

    def _begin_viewport_interaction_mode(
        self,
        preserve_cloud_buffers: bool = False,
        *,
        start_idle_timer: bool = True,
    ) -> None:
        if not self._startup_initial_load_started:
            return
        self.state.viewport_interaction_mode = True
        self.state.viewport_interaction_release_pending = False
        cloud_controller = self._cloud_controller

        # Keep the Geo-satellite buffers so a slow or failed follow-up request
        # does not leave the viewport with an empty cloud layer. The image is
        # a raster for the previous view, so hide it until the reprojection
        # for the new view arrives (or the reprojection fails).
        preserve_geo_satellite_buffers = False
        geo_mode_active = getattr(self, "_geo_satellite_mode_active", None)
        if callable(geo_mode_active):
            preserve_geo_satellite_buffers = bool(geo_mode_active())
        hid_geo_satellite_image = False
        geo_state = getattr(self, "geosatellite_state", None)
        if (
            preserve_geo_satellite_buffers
            and geo_state is not None
            and geo_state.image is not None
            and not geo_state.image_hidden_until_reprojected
        ):
            geo_state.image_hidden_until_reprojected = True
            hid_geo_satellite_image = True
        cleared_cloud = self._clear_cloud_render_buffers(
            preserve_cloud_buffers=preserve_cloud_buffers,
            preserve_geo_satellite_buffers=preserve_geo_satellite_buffers,
        )
        if cleared_cloud or hid_geo_satellite_image:
            self._compositor.invalidate()
        if cloud_controller is not None:
            invalidate = cloud_controller.invalidate_pending_render_results
            if callable(invalidate):
                invalidate()
        self._sync_viewport_interaction_chrome_visibility()
        if start_idle_timer:
            timer = self._viewport_interaction_idle_timer
            if timer.isActive():
                timer.stop()
            timer.start()

    def _update_viewport_interaction_stars(self) -> None:
        if self.state.celestial_data is None:
            self.state.viewport_interaction_stars = None
            return
        from . import window as window_module

        stars, _location = window_module.calculate_visible_stars(
            self.star_catalog_np,
            self.viewer_data.location[0],
            self.viewer_data.location[1],
            self.viewer_data.observer_height_m,
            self._current_time_obj(),
            max_vmag=4.0,
            subset_indices=self.star_catalog_lod6_indices,
        )
        self.state.viewport_interaction_stars = stars

    def _end_viewport_interaction_mode(
        self,
        reason: str = "viewport-interaction-idle",
    ) -> None:

        if not self._startup_initial_load_started:
            return
        if (
            reason == "viewport-interaction-idle"
            and not getattr(self, "_startup_initial_data_loaded", True)
            and bool(getattr(self, "_startup_input_blocked_state", False))
        ):
            return
        if not self.state.viewport_interaction_mode:
            return
        if self.state.viewport_interaction_release_pending:
            return
        self.request_sky_data_update(
            reason=reason,
            allow_during_viewport_interaction=True,
        )
        # Keep the viewport in fast mode (sky disc hidden) until a sky
        # payload for the final view arrives, for both key release and the
        # idle timeout (menu rotation). When the worker is still busy with an
        # older view (quick repeated key taps), that payload is discarded as
        # stale and retried for the current view; leaving fast mode now would
        # draw the old sky disc under the new horizon.
        self.state.viewport_interaction_release_pending = True
        self.state.viewport_interaction_completion_reason = (
            "view-change-release" if reason.endswith("release") else "view-change-idle"
        )
        self.reproject_tropical_cyclone_overlay(
            allow_during_viewport_interaction=True
        )

    def _handle_client_leave(self, event: QEvent) -> None:
        self.state.mouse_pos = None
        if self._hover_repaint_timer.isActive():
            self._hover_repaint_timer.stop()
        self.request_client_update()
        event.accept()

    def _handle_client_mouse_move(self, event: QMouseEvent) -> None:
        if self._startup_input_blocked():
            event.accept()
            return
        self.state.mouse_pos = event.pos()
        # Covers a cursor already inside when the window appeared; the hover
        # repaint below redraws with stars in front of the clouds.
        self.state.cursor_inside_window = True
        self._note_landscape_cursor_motion()
        if not self._hover_repaint_timer.isActive():
            self._hover_repaint_timer.start()
        event.accept()

    def _rotate_view(
        self,
        d_alt: float = 0.0,
        d_az: float = 0.0,
        *,
        interactive_viewport: bool = False,
        start_viewport_idle_timer: bool = True,
    ) -> None:
        alt, az = self.viewer_data.view_center
        self._set_view_center(
            alt + d_alt,
            az + d_az,
            interactive_viewport=interactive_viewport,
            start_viewport_idle_timer=start_viewport_idle_timer,
        )

    def _set_view_center(
        self,
        alt_deg: float,
        az_deg: float,
        *,
        interactive_viewport: bool = False,
        start_viewport_idle_timer: bool = True,
    ) -> None:
        if interactive_viewport:
            if not bool(self.state.viewport_interaction_mode):
                self._begin_viewport_interaction_mode(
                    start_idle_timer=start_viewport_idle_timer
                )
            else:
                if self.state.viewport_interaction_release_pending:
                    # A new step supersedes the pending refresh; the next
                    # release or idle timeout requests one for the final view.
                    self.state.viewport_interaction_release_pending = False
                    self.state.viewport_interaction_completion_reason = None
                if start_viewport_idle_timer:
                    timer = self._viewport_interaction_idle_timer
                    if timer.isActive():
                        timer.stop()
                    timer.start()
        new_alt, new_az = clamp_view_center_alt_az(alt_deg, az_deg)
        self.viewer_data = _replace_viewer_data(
            self.viewer_data, view_center=(new_alt, new_az)
        )
        self.state.render_view_center = (new_alt, new_az)
        self._sync_view_altitude_actions()
        if interactive_viewport:
            self._update_viewport_interaction_stars()
            self.request_client_update()
            return
        if self.state.viewport_interaction_mode:
            self._end_viewport_interaction_mode(reason="view-change-idle")
            return
        self._begin_interaction_mode()
        self.request_sky_data_update()
        self.request_client_update()

    def _viewport_rotation_keys(self) -> set[int]:
        return self._viewport_rotation_keys_down

    def _handle_client_key_press(self, event: QKeyEvent) -> None:
        if self._startup_input_blocked():
            event.accept()
            return
        key = event.key()
        modifiers = event.modifiers()
        if key == Qt.Key.Key_F and not (modifiers & _DISALLOWED_PLAIN_KEY_MODIFIERS):
            if not event.isAutoRepeat() and not _is_timelapse_active(self):
                start_fn = getattr(self, "_start_timelapse_preview", None)
                if callable(start_fn):
                    start_fn()
            event.accept()
            return
        if _is_timelapse_active(self):
            event.accept()
            return

        # --- View Control ---
        if key in _ROTATION_KEY_DIRECTIONS:
            if event.isAutoRepeat() and getattr(
                self, "_viewport_rotation_paint_pending", False
            ):
                # Rotate at most one step per painted frame. Auto-repeats
                # that arrive before the previous step is painted are
                # dropped, so the view does not jump several steps at once.
                # A stale pending flag (no paint observed) must not stop the
                # rotation, so re-request a paint and give up waiting after
                # VIEWPORT_ROTATION_PAINT_WAIT_S.
                waited_s = time.monotonic() - float(
                    getattr(self, "_viewport_rotation_step_time", 0.0)
                )
                if waited_s < VIEWPORT_ROTATION_PAINT_WAIT_S:
                    self.request_client_update()
                    event.accept()
                    return
            step_deg = resolve_view_direction_step(modifiers, self.state.rotation_step)
            if not event.isAutoRepeat():
                self._viewport_rotation_keys().add(key)
            d_alt_sign, d_az_sign = _ROTATION_KEY_DIRECTIONS[key]
            self._rotate_view(
                d_alt=d_alt_sign * step_deg,
                d_az=d_az_sign * step_deg,
                interactive_viewport=True,
                start_viewport_idle_timer=False,
            )
            self._viewport_rotation_paint_pending = True
            self._viewport_rotation_step_time = time.monotonic()
            event.accept()

        # --- Toggles ---
        elif key == Qt.Key.Key_Space:
            if not event.isAutoRepeat():
                self.toggle_simplified_view(
                    reverse=bool(modifiers & Qt.KeyboardModifier.ShiftModifier)
                )
            event.accept()
        elif key == Qt.Key.Key_M:
            self.toggle_moon_option()
            event.accept()
        elif key == Qt.Key.Key_C:
            self.toggle_clouds()
            event.accept()
        elif key == Qt.Key.Key_A:
            self.toggle_aircraft()
            event.accept()
        elif key == Qt.Key.Key_T:
            self.toggle_terrain_horizon()
            event.accept()
        elif key == Qt.Key.Key_W:
            self.toggle_water_overlay()
            event.accept()
        elif key == Qt.Key.Key_E:
            self.toggle_earth_guide()
            event.accept()
        elif key == Qt.Key.Key_L:
            self.toggle_night_lights()
            event.accept()
        elif key == Qt.Key.Key_U:
            self.toggle_urban_outline()
            event.accept()
        elif key == Qt.Key.Key_D:
            self.toggle_dso()
            event.accept()
        elif key == Qt.Key.Key_P:
            self.toggle_asterisms()
            event.accept()
        elif key == Qt.Key.Key_G:
            self.toggle_guidelines()
            event.accept()
        elif key == Qt.Key.Key_S:
            self.toggle_sky_disc()
            event.accept()
        elif key == Qt.Key.Key_X:
            disallowed_mods = (
                Qt.KeyboardModifier.ShiftModifier
                | Qt.KeyboardModifier.ControlModifier
                | Qt.KeyboardModifier.AltModifier
                | Qt.KeyboardModifier.MetaModifier
            )
            if not (modifiers & disallowed_mods) and not event.isAutoRepeat():
                self.toggle_dinosaur_easter_egg()
            event.accept()

        # --- Window Control ---
        elif key == Qt.Key.Key_F11:
            self.toggle_fullscreen()
            event.accept()
        elif key == Qt.Key.Key_Escape:
            if self.isFullScreen():
                self.showNormal()
            event.accept()
        elif key == Qt.Key.Key_Q:
            self._request_application_quit()
            event.accept()
        else:
            super().keyPressEvent(event)

    def _handle_client_key_release(self, event: QKeyEvent) -> None:
        if self._startup_input_blocked():
            event.accept()
            return
        key = event.key()
        if key == Qt.Key.Key_F and _is_timelapse_active(self):
            if not event.isAutoRepeat():
                stop_fn = getattr(self, "_stop_timelapse_preview", None)
                if callable(stop_fn):
                    stop_fn()
            event.accept()
            return
        if key not in {
            Qt.Key.Key_Left,
            Qt.Key.Key_Right,
            Qt.Key.Key_Up,
            Qt.Key.Key_Down,
        }:
            if key == Qt.Key.Key_Space:
                event.accept()
            return
        if event.isAutoRepeat():
            event.accept()
            return
        keys_down = self._viewport_rotation_keys()
        keys_down.discard(key)
        if not keys_down:
            self._end_viewport_interaction_mode(reason="viewport-interaction-release")
        event.accept()
