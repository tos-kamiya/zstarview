from __future__ import annotations

import logging
import time
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from datetime import timezone
from typing import Any, cast

from PySide6.QtCore import QPoint, QPointF, QRect, Qt
from PySide6.QtGui import QFont, QImage, QPainter, QPaintEvent

from ..astro import altaz_to_normalized_xy, resolve_star_names
from ..moon_hover import normalize_dialamoon_time
from ..render import asterisms as render_asterisms
from ..render import deep_sky_objects as render_deep_sky_objects
from ..render import dinosaur as render_dinosaur
from ..render import geometry as render_geometry
from ..render import guides as render_guides
from ..render import pipeline as shared_pipeline
from ..render import satellites as render_satellites
from ..render import stars as render_stars
from ..render import text as render_text
from ..render import timelapse_preview as render_timelapse_preview
from ..render import tropical_cyclones as render_tropical_cyclones
from ..render.pipeline import (
    FrameContext,
    RenderHudState,
    RenderSceneData,
    RenderStyle,
    compute_star_render_surface_size,
    render_base_scene_into_painter,
    render_deferred_cloud_layers_into_painter,
    render_dynamic_overlay_layers_into_painter,
    render_hud_overlay_into_painter,
    render_terrain_foreground_into_painter,
)
from ..satellites.types import SatelliteOmmRecord, SatelliteOverlayPoint
from ..solar_hover import normalize_solar_hover_time
from ..tropical_cyclones.models import TropicalCycloneSnapshot
from ..types import (
    CelestialData,
    CelestialObject,
    DeepSkyObject,
    ScreenGeometry,
    ViewerData,
)
from .window_render_cache import SkyWindowRenderCacheMixin

logger = logging.getLogger(__name__)


@dataclass(frozen=True, slots=True)
class HoverTargets:
    object: tuple[CelestialObject, QPointF] | None = None
    dso: tuple[DeepSkyObject, QPointF] | None = None
    satellite: tuple[SatelliteOverlayPoint, QPointF] | None = None
    tropical_cyclone: tuple[TropicalCycloneSnapshot, QPointF] | None = None


@dataclass(frozen=True, slots=True)
class RenderInputs:
    scene: RenderSceneData
    style: RenderStyle
    hud: RenderHudState


def _resolve_hover_targets(
    *,
    celestial_data: CelestialData,
    render_viewer: ViewerData,
    mouse_pos: QPoint | None,
    geometry: ScreenGeometry,
    satellite_records_by_group: Mapping[str, Sequence[SatelliteOmmRecord]] | None = None,
    tropical_cyclone_snapshots: object | None = None,
    time_obj: object | None = None,
    show_dso: bool = False,
) -> HoverTargets:
    highlighted_object = None
    highlighted_dso = None
    highlighted_satellite = None
    highlighted_tropical_cyclone = None
    if mouse_pos is None:
        return HoverTargets()

    highlighted_object = render_stars.find_highlighted_object(
        celestial_data,
        render_viewer,
        mouse_pos,
        geometry,
    )
    if show_dso:
        highlighted_dso = render_deep_sky_objects.find_highlighted_dso(
            celestial_data,
            render_viewer,
            mouse_pos,
            geometry,
        )
    highlighted_satellite = render_satellites.find_highlighted_satellite(
        satellite_records_by_group,
        mouse_pos,
        geometry,
        viewer_data=render_viewer,
        time_obj=time_obj,
    )
    highlighted_tropical_cyclone = (
        render_tropical_cyclones.find_highlighted_tropical_cyclone(
            tropical_cyclone_snapshots,
            mouse_pos,
            geometry,
            viewer_data=render_viewer,
            time_obj=time_obj.to_datetime()
            if hasattr(time_obj, "to_datetime")
            else None,
        )
    )
    return HoverTargets(
        object=highlighted_object,
        dso=highlighted_dso,
        satellite=highlighted_satellite,
        tropical_cyclone=highlighted_tropical_cyclone,
    )


class SkyWindowRenderMixin(SkyWindowRenderCacheMixin):
    # Set by SkyWindowClientWidget; used by methods that only run on the
    # client widget.
    _owner: Any

    def _prepare_solar_hover_image(self, frame: FrameContext) -> None:
        if frame.time_obj is None:
            self.state.solar_hover_image_key = None
            self.state.solar_hover_image = None
            return
        target_time = frame.time_obj.to_datetime(timezone=timezone.utc)
        key = normalize_solar_hover_time(target_time)
        if self.state.solar_hover_image_key != key:
            self.state.solar_hover_image = None
        self.state.solar_hover_image_key = key
        loaded = self._solar_hover_controller.request(target_time)
        if loaded is not None:
            self.state.solar_hover_image = loaded

    def _prepare_moon_hover_image(
        self, hover_targets: HoverTargets, frame: FrameContext
    ) -> None:
        highlighted = hover_targets.object
        persistent_image = str(self.moon_style) == "image"
        if frame.time_obj is None:
            self.state.moon_hover_image_key = None
            self.state.moon_hover_image = None
            return
        if not persistent_image:
            if highlighted is None:
                self.state.moon_hover_image_key = None
                self.state.moon_hover_image = None
                return
            obj = highlighted[0]
            name = getattr(obj, "name", None) if hasattr(obj, "name") else obj.get("name")
            if str(name).strip().lower() != "moon":
                self.state.moon_hover_image_key = None
                self.state.moon_hover_image = None
                return
        target_time = frame.time_obj.to_datetime(timezone=timezone.utc)
        key = normalize_dialamoon_time(target_time)
        self.state.moon_hover_image_key = key
        loaded = self._moon_hover_controller.request(target_time)
        self.state.moon_hover_image = loaded

    def _startup_splash_visible(self) -> bool:
        overlay = self._owner._startup_log_overlay
        return bool(overlay is not None and overlay.isVisible())

    def _render_present_frame_image(
        self,
        *,
        base_frame_key: tuple[object, ...],
        frame: FrameContext,
        render_inputs: RenderInputs,
    ) -> QImage:
        base_label_candidates: list[dict[str, object]] = []
        clouds_in_front = bool(render_inputs.style.clouds_in_front_of_stars)
        # Each cloud order keeps its own base/present cache, so moving the
        # cursor into or out of the window switches without re-rendering.
        cache_suffix = "_clouds_front" if clouds_in_front else ""
        # Terrain, water, roads, precipitation and buildings do not depend
        # on the sky disc or clouds; cache them separately so sky-disc and
        # cloud refreshes only redraw the sky layers.
        dinosaur_active = getattr(self.state, "dinosaur_session", None) is not None
        terrain_foreground_image = SkyWindowRenderMixin._render_cached_image(
            self,
            image_size=self.client_size(),
            frame_key=(
                "terrain-foreground",
                self._render_frame_cache_key(
                    frame=frame,
                    celestial_data=render_inputs.scene.celestial_data,
                    include_fast_overlays=False,
                    include_sky_layers=False,
                ),
            ),
            render_fn=lambda foreground_painter: (
                render_terrain_foreground_into_painter(
                    foreground_painter,
                    frame=frame,
                    scene=render_inputs.scene,
                    style=render_inputs.style,
                    hud=render_inputs.hud,
                    draw_urban_outlines=not dinosaur_active,
                )
            ),
            cache_key_attr="_terrain_foreground_cache_key",
            cache_image_attr="_terrain_foreground_cache_image",
        )

        def render_base_frame(frame_painter: QPainter) -> None:
            render_base_scene_into_painter(
                frame_painter,
                frame=frame,
                scene=render_inputs.scene,
                style=render_inputs.style,
                hud=render_inputs.hud,
                compositor=self._compositor,
                label_candidates=base_label_candidates,
                draw_labels=False,
                draw_stars=False,
                draw_planets=False,
                draw_asterisms=False,
                terrain_foreground_image=terrain_foreground_image,
                draw_deferred_cloud_layers=False,
            )
            self.__dict__[
                "_cached_base_label_candidates" + cache_suffix
            ] = list(base_label_candidates)
            self._cached_base_label_candidates = list(base_label_candidates)

        base_frame_image = SkyWindowRenderMixin._render_cached_frame_image(
            self,
            frame_key=base_frame_key,
            render_fn=render_base_frame,
            cache_key_attr="_frame_cache_key" + cache_suffix,
            cache_image_attr="_frame_cache_image" + cache_suffix,
        )
        star_surface_image: QImage | None = None
        split_bright_stars = float(render_inputs.style.sky_disc_alpha) > 0.0
        star_surface_image = SkyWindowRenderMixin._render_cached_star_surface_image(
            self,
            frame=frame,
            render_inputs=render_inputs,
            faint_only=split_bright_stars,
        )
        cached_base_label_candidates = self.__dict__.get(
            "_cached_base_label_candidates" + cache_suffix, []
        )
        present_label_candidates: list[dict[str, object]] = []
        present_frame_key = SkyWindowRenderMixin._compute_present_frame_cache_key(
            self,
            base_frame_key=base_frame_key,
        )

        def render_present_frame(frame_painter: QPainter) -> None:
            SkyWindowRenderMixin._draw_present_frame_layers(
                self,
                frame_painter=frame_painter,
                base_frame_image=base_frame_image,
                base_label_candidates=cached_base_label_candidates,
                present_label_candidates=present_label_candidates,
                frame=frame,
                render_inputs=render_inputs,
                star_surface_image=star_surface_image,
                star_surface_is_faint=split_bright_stars,
                terrain_foreground_image=terrain_foreground_image,
            )
            self._cached_present_label_candidates = list(present_label_candidates)

        return SkyWindowRenderMixin._render_cached_frame_image(
            self,
            frame_key=present_frame_key,
            render_fn=render_present_frame,
            cache_key_attr="_present_frame_cache_key" + cache_suffix,
            cache_image_attr="_present_frame_cache_image" + cache_suffix,
        )

    def _render_timelapse_frame_image(
        self,
        *,
        session: Any,
        frame: FrameContext,
        render_inputs: RenderInputs,
    ) -> tuple[QImage, FrameContext, RenderInputs, list[dict[str, Any]]]:
        """Render a timelapse frame using isolated caches so normal caches stay intact."""
        render_state = getattr(self, "_timelapse_render_state", None)
        if render_state is None:
            render_state = render_timelapse_preview.TimelapseRenderState(
                config=session.config
            )
            self._timelapse_render_state = render_state

        tl_frame, tl_scene, tl_style, tl_hud, _planets = (
            render_timelapse_preview.build_timelapse_render_inputs(
                session=session,
                base_frame=frame,
                base_scene=render_inputs.scene,
                base_style=render_inputs.style,
                base_hud=render_inputs.hud,
                render_state=render_state,
            )
        )
        size = self.client_size()
        image = render_state.ensure_frame_image(size.width(), size.height())
        label_candidates: list[dict[str, Any]] = []
        frame_painter = QPainter(image)
        frame_painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        frame_painter.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform, True)
        try:
            render_timelapse_preview.render_timelapse_scene_into_painter(
                frame_painter,
                session=session,
                frame=tl_frame,
                scene=tl_scene,
                style=tl_style,
                hud=tl_hud,
                render_state=render_state,
                label_candidates=label_candidates,
            )
        finally:
            frame_painter.end()
        return (
            image,
            tl_frame,
            RenderInputs(scene=tl_scene, style=tl_style, hud=tl_hud),
            label_candidates,
        )

    def _render_cached_star_surface_image(
        self,
        *,
        frame: FrameContext,
        render_inputs: RenderInputs,
        faint_only: bool,
    ) -> QImage:
        """Cache the snapshot-based star surface independently of other layers."""
        viewport_width = max(1, int(frame.viewport_rect.width()))
        viewport_height = max(1, int(frame.viewport_rect.height()))
        surface_width, surface_height = compute_star_render_surface_size(
            viewport_width,
            viewport_height,
            int(frame.geometry.radius * 2),
            render_inputs.style.star_render_expected_width,
        )
        scale_x = surface_width / float(viewport_width)
        scale_y = surface_height / float(viewport_height)
        surface_geometry = ScreenGeometry(
            center=(
                int(round(frame.geometry.center[0] * scale_x)),
                int(round(frame.geometry.center[1] * scale_y)),
            ),
            radius=max(
                1,
                int(round(frame.geometry.radius * min(scale_x, scale_y))),
            ),
        )
        surface_viewport_rect = QRect(0, 0, surface_width, surface_height)
        star_surface_key = (
            "star-surface",
            self._render_cache_stamp(render_inputs.scene.celestial_data),
            tuple(float(value) for value in frame.viewer.view_center),
            float(frame.viewer.edge_fov_deg),
            frame.geometry.center,
            int(frame.geometry.radius),
            surface_width,
            surface_height,
            round(float(render_inputs.style.star_base_radius), 6),
            round(float(render_inputs.style.star_visibility_boost), 6),
            round(float(render_inputs.style.vmag_limit), 6),
            int(render_inputs.style.star_render_expected_width),
            str(render_inputs.style.bright_bodies_mode),
            bool(faint_only),
        )
        return SkyWindowRenderMixin._render_cached_image(
            self,
            image_size=surface_viewport_rect.size(),
            frame_key=star_surface_key,
            render_fn=lambda star_painter: shared_pipeline._draw_star_layer(
                star_painter,
                geometry=surface_geometry,
                viewport_rect=surface_viewport_rect,
                scene=render_inputs.scene,
                viewer=frame.viewer,
                style=render_inputs.style,
                render_cache=getattr(
                    getattr(self, "_compositor", None), "star_render_cache", None
                ),
                star_render_surface_size=(surface_width, surface_height),
                draw_vmag_limit=float(render_inputs.style.vmag_limit),
                draw_vmag_min_exclusive=4.0 if faint_only else None,
                clip_to_disc=False,
            ),
            cache_key_attr="_star_surface_cache_key",
            cache_image_attr="_star_surface_cache_image",
        )

    def _render_fast_frame_image(
        self,
        *,
        base_frame_key: tuple[object, ...],
        frame: FrameContext,
        render_inputs: RenderInputs,
    ) -> QImage:
        # Fast mode renders the heavy scene into a capped-size buffer and then
        # scales it up into the final window-sized frame.
        fast_frame_size = SkyWindowRenderMixin._fast_frame_render_size(self, frame)
        fast_viewport_rect = QRect(
            0,
            0,
            fast_frame_size.width(),
            fast_frame_size.height(),
        )
        fast_geometry = render_geometry.get_screen_geometry(
            fast_frame_size.width(),
            fast_frame_size.height(),
            frame.viewer.view_center[0],
            edge_fov_deg=frame.viewer.edge_fov_deg,
            vertical_fov_deg=frame.viewer.vertical_fov_deg,
            content_fov_deg=frame.viewer.content_fov_deg,
        )
        fast_frame = FrameContext(
            viewer=frame.viewer,
            time_obj=frame.time_obj,
            geometry=fast_geometry,
            viewport_rect=fast_viewport_rect,
            sky_update_interval=frame.sky_update_interval,
        )
        fast_base_frame_key = (
            base_frame_key,
            int(fast_frame_size.width()),
            int(fast_frame_size.height()),
            "fast-base",
            # The fast base scene draws stars itself.
            SkyWindowRenderMixin._star_table_cache_stamp(
                self, render_inputs.scene.celestial_data
            ),
        )
        fast_base_frame_image = SkyWindowRenderMixin._render_cached_image(
            self,
            image_size=fast_frame_size,
            frame_key=fast_base_frame_key,
            render_fn=lambda frame_painter: render_base_scene_into_painter(
                frame_painter,
                frame=fast_frame,
                scene=render_inputs.scene,
                style=render_inputs.style,
                hud=render_inputs.hud,
                compositor=self._compositor,
                draw_planets=False,
                label_candidates=[],
                draw_labels=False,
                draw_direction_labels=False,
            ),
            cache_key_attr="_fast_frame_base_cache_key",
            cache_image_attr="_fast_frame_base_cache_image",
        )

        def render_fast_present_frame(frame_painter: QPainter) -> None:
            frame_painter.drawImage(frame.viewport_rect, fast_base_frame_image)
            if (
                not bool(getattr(render_inputs.hud, "landscape_mode", False))
                or float(render_inputs.hud.landscape_annotation_opacity) > 0.0
            ):
                frame_painter.save()
                if bool(getattr(render_inputs.hud, "landscape_mode", False)):
                    frame_painter.setOpacity(
                        frame_painter.opacity()
                        * float(render_inputs.hud.landscape_annotation_opacity)
                    )
                render_guides.draw_direction_labels(
                    frame_painter,
                    frame.geometry,
                    frame.viewer,
                    render_inputs.style.text_font,
                    None,
                    theme=render_inputs.style.theme,
                )
                frame_painter.restore()

        return SkyWindowRenderMixin._render_cached_frame_image(
            self,
            frame_key=(
                "fast-present",
                fast_base_frame_key,
                int(fast_frame_size.width()),
                int(fast_frame_size.height()),
            ),
            render_fn=render_fast_present_frame,
            cache_key_attr="_fast_frame_cache_key",
            cache_image_attr="_fast_frame_cache_image",
        )

    def _render_normal_frame_image(
        self,
        *,
        base_frame_key: tuple[object, ...],
        frame: FrameContext,
        render_inputs: RenderInputs,
    ) -> QImage:
        return self._render_present_frame_image(
            base_frame_key=base_frame_key,
            frame=frame,
            render_inputs=render_inputs,
        )

    def _draw_present_frame_layers(
        self,
        *,
        frame_painter: QPainter,
        base_frame_image: QImage,
        base_label_candidates: list[dict[str, object]]
        | tuple[dict[str, object], ...]
        | None,
        present_label_candidates: list[dict[str, object]],
        frame: FrameContext,
        render_inputs: RenderInputs,
        star_surface_image: QImage | None = None,
        star_surface_is_faint: bool = False,
        terrain_foreground_image: QImage | None = None,
    ) -> None:
        frame_painter.drawImage(0, 0, base_frame_image)
        label_candidates: list[dict[str, object]] = list(base_label_candidates or [])
        if star_surface_image is None:
            shared_pipeline._draw_star_layer(
                frame_painter,
                geometry=frame.geometry,
                viewport_rect=frame.viewport_rect,
                scene=render_inputs.scene,
                viewer=frame.viewer,
                style=render_inputs.style,
                render_cache=getattr(
                    getattr(self, "_compositor", None), "star_render_cache", None
                ),
                star_render_surface_size=compute_star_render_surface_size(
                    int(frame.viewport_rect.width()),
                    int(frame.viewport_rect.height()),
                    frame.geometry.radius * 2,
                    render_inputs.style.star_render_expected_width,
                ),
                draw_vmag_min_exclusive=4.0,
            )
            shared_pipeline._draw_star_layer(
                frame_painter,
                geometry=frame.geometry,
                viewport_rect=frame.viewport_rect,
                scene=render_inputs.scene,
                viewer=frame.viewer,
                style=render_inputs.style,
                bright_stars_only=True,
            )
        else:
            shared_pipeline._draw_cached_star_surface(
                frame_painter,
                star_surface_image,
                geometry=frame.geometry,
                edge_fov_deg=float(frame.viewer.edge_fov_deg),
                content_fov_deg=float(frame.viewer.content_fov_deg),
                viewport_rect=frame.viewport_rect,
            )
            if star_surface_is_faint:
                shared_pipeline._draw_star_layer(
                    frame_painter,
                    geometry=frame.geometry,
                    viewport_rect=frame.viewport_rect,
                    scene=render_inputs.scene,
                    viewer=frame.viewer,
                    style=render_inputs.style,
                    render_cache=getattr(
                        getattr(self, "_compositor", None), "star_render_cache", None
                    ),
                    bright_stars_only=True,
                )
        shared_pipeline._draw_planet_layer(
            frame_painter,
            geometry=frame.geometry,
            scene=render_inputs.scene,
            viewer=frame.viewer,
            style=render_inputs.style,
            outline_bright_bodies=(
                str(render_inputs.style.bright_bodies_mode) == "outline"
            ),
            dark_contrast_enabled=(
                float(render_inputs.style.sky_disc_alpha) > 0.0
            ),
            label_candidates=label_candidates,
            # With clouds in front, the bodies go under the clouds here and
            # the volatile layer skips them; the cursor is outside the window,
            # so no hover state changes them.
            draw_markers=bool(render_inputs.style.clouds_in_front_of_stars),
            external_moon_image=self.state.moon_hover_image,
        )
        if (
            not bool(getattr(render_inputs.hud, "landscape_mode", False))
            and
            render_inputs.style.show_asterisms
            and (
                render_inputs.style.asterism_opacity is None
                or render_inputs.style.asterism_opacity > 0.0
            )
        ):
            frame_painter.save()
            try:
                line_width_scale = (
                    shared_pipeline.compute_star_render_upscale_factor(
                        frame.geometry.radius * 2,
                        render_inputs.style.star_render_expected_width,
                    )
                )
                render_asterisms.draw_asterisms(
                    frame_painter,
                    frame.geometry,
                    frame.viewer,
                    render_inputs.scene.celestial_data,
                    None,
                    render_inputs.style.text_font,
                    None,
                    label_candidates=label_candidates,
                    theme=render_inputs.style.theme,
                    line_width_scale=line_width_scale,
                    base_line_width_scale=(
                        line_width_scale
                        * float(render_inputs.style.asterism_visibility_boost)
                    ),
                    base_line_alpha_scale=float(
                        render_inputs.style.asterism_visibility_boost
                    ),
                    opacity=render_inputs.style.asterism_opacity,
                    content_fov_deg=float(
                        frame.viewer.content_fov_deg
                    ),
                    draw_base=True,
                    draw_highlight=False,
                    label_matrix=None,
                )
            finally:
                frame_painter.restore()
        # Clouds in front cover the asterism lines too, as in export-image.
        if bool(render_inputs.style.clouds_in_front_of_stars):
            render_deferred_cloud_layers_into_painter(
                frame_painter,
                frame=frame,
                scene=render_inputs.scene,
                style=render_inputs.style,
                hud=render_inputs.hud,
                compositor=self._compositor,
                terrain_foreground_image=terrain_foreground_image,
            )
        render_dynamic_overlay_layers_into_painter(
            frame_painter,
            frame=frame,
            scene=render_inputs.scene,
            style=render_inputs.style,
            highlighted_satellite=None,
            highlighted_tropical_cyclone=None,
            label_candidates=label_candidates,
            draw_labels=False,
        )
        present_label_candidates[:] = label_candidates

    def _draw_dinosaur_overlay_layers(
        self,
        painter: QPainter,
        *,
        frame: FrameContext,
        render_inputs: RenderInputs,
    ) -> None:
        session = getattr(self.state, "dinosaur_session", None)
        if session is None:
            self.__dict__.pop("_dinosaur_intact_urban_cache_key", None)
            self.__dict__.pop("_dinosaur_intact_urban_cache_image", None)
            return
        if bool(self.state.viewport_interaction_mode):
            return

        style = render_inputs.style
        scene = render_inputs.scene
        inverted_city = bool(style.inverted_city_enabled)
        draw_urban = (
            not bool(self._simplified_view_active())
            and bool(style.show_urban_outline_layer)
            and float(style.urban_outline_opacity) > 0.0
        )
        if draw_urban:
            fill_factor = shared_pipeline.scene_urban_outline_fill_factor(
                scene, frame.viewer
            )
            wall_fill_factor = shared_pipeline.scene_urban_wall_fill_factor(scene)
            night_factor = shared_pipeline.scene_urban_roof_night_factor(scene)
            intact_outlines = session.intact_outlines
            if intact_outlines:
                intact_scene = replace(scene, urban_outlines=intact_outlines)
                intact_cache_key = (
                    "dinosaur-intact-urban",
                    int(self.client_width()),
                    int(self.client_height()),
                    tuple(frame.geometry.center),
                    int(frame.geometry.radius),
                    tuple(float(v) for v in frame.viewer.view_center),
                    float(frame.viewer.edge_fov_deg),
                    float(frame.viewer.content_fov_deg),
                    round(float(style.urban_outline_opacity), 4),
                    round(float(fill_factor), 4),
                    round(float(wall_fill_factor), 4),
                    round(float(night_factor), 4),
                    inverted_city,
                    id(session),
                    int(session.intact_revision),
                )
                intact_image = SkyWindowRenderMixin._render_cached_image(
                    self,
                    image_size=self.client_size(),
                    frame_key=intact_cache_key,
                    render_fn=lambda intact_painter: (
                        shared_pipeline._draw_urban_outline_layer(
                            intact_painter,
                            geometry=frame.geometry,
                            scene=intact_scene,
                            viewer=frame.viewer,
                            style=style,
                        )
                    ),
                    cache_key_attr="_dinosaur_intact_urban_cache_key",
                    cache_image_attr="_dinosaur_intact_urban_cache_image",
                )
                painter.drawImage(0, 0, intact_image)

            if session.collapsing_buildings:
                render_dinosaur.draw_collapsing_buildings(
                    painter,
                    frame.geometry,
                    frame.viewer,
                    session.collapsing_buildings,
                    opacity=style.urban_outline_opacity,
                    fill_opacity_factor=fill_factor,
                    wall_fill_opacity_factor=wall_fill_factor,
                    line_width_scale=1.0,
                    layer_style=style.theme.overlays.urban_outline,
                    inverted_city=inverted_city,
                    night_factor=night_factor,
                )

        render_dinosaur.draw_wireframe_dinosaur(
            painter,
            frame.geometry,
            frame.viewer,
            session,
            inverted_city=inverted_city,
        )

    def _draw_volatile_overlay_layers(
        self,
        painter: QPainter,
        *,
        frame: FrameContext,
        render_inputs: RenderInputs,
        hover_targets: HoverTargets,
    ) -> None:
        SkyWindowRenderMixin._draw_dinosaur_overlay_layers(
            self,
            painter,
            frame=frame,
            render_inputs=render_inputs,
        )
        label_candidates = list(
            getattr(self, "_cached_present_label_candidates", ())
            or getattr(self, "_cached_base_label_candidates", ())
            or ()
        )
        highlighted_object = hover_targets.object
        suppress_moon_marker = False
        if highlighted_object is not None:
            obj = highlighted_object[0]
            obj_name = (
                getattr(obj, "name", None)
                if hasattr(obj, "name")
                else obj.get("name")
            )
            suppress_moon_marker = (
                str(obj_name).strip().lower() == "moon"
                and str(render_inputs.style.moon_style) != "image"
            )
        if not bool(self._simplified_view_active()):
            shared_pipeline._draw_twinkle_layer(
                painter,
                geometry=frame.geometry,
                scene=render_inputs.scene,
                viewer=frame.viewer,
                style=render_inputs.style,
                twinkle_targets=self.state.twinkle_targets,
                fast_mode=bool(self.state.viewport_interaction_mode),
            )
        planets_in_present_frame = bool(
            render_inputs.style.clouds_in_front_of_stars
        ) and not bool(self.state.viewport_interaction_mode)
        if not planets_in_present_frame:
            shared_pipeline._draw_planet_layer(
                painter,
                geometry=frame.geometry,
                scene=render_inputs.scene,
                viewer=frame.viewer,
                style=render_inputs.style,
                outline_bright_bodies=(
                    str(render_inputs.style.bright_bodies_mode) == "outline"
                ),
                dark_contrast_enabled=(
                    float(render_inputs.style.sky_disc_alpha) > 0.0
                ),
                label_candidates=[],
                draw_labels=False,
                suppress_moon_marker=suppress_moon_marker,
                external_moon_image=self.state.moon_hover_image,
            )
        render_hud_overlay_into_painter(
            painter,
            frame=frame,
            scene=render_inputs.scene,
            style=render_inputs.style,
            hud=render_inputs.hud,
            highlighted_object=highlighted_object,
            highlighted_dso=hover_targets.dso,
            highlighted_satellite=hover_targets.satellite,
            highlighted_tropical_cyclone=hover_targets.tropical_cyclone,
            external_moon_image=self.state.moon_hover_image,
            external_solar_image=self.state.solar_hover_image,
            label_candidates=label_candidates,
            search_overlay_target=self.state.persistent_search_target,
        )

    def _compose_periodic_debug_snapshot_image(
        self,
        present_frame: QImage,
        *,
        hover_targets: HoverTargets | None,
        frame: FrameContext,
        render_inputs: RenderInputs,
    ) -> QImage:
        debug_snapshot_frame = QImage(present_frame)
        if hover_targets is None:
            return debug_snapshot_frame
        debug_painter = QPainter(debug_snapshot_frame)
        debug_painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        debug_painter.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform, True)
        try:
            self._draw_volatile_overlay_layers(
                debug_painter,
                frame=frame,
                render_inputs=render_inputs,
                hover_targets=hover_targets,
            )
        finally:
            debug_painter.end()
        return debug_snapshot_frame

    def _frame_context_for_render(
        self, *, viewport_rect: QRect | None = None
    ) -> FrameContext:
        viewer = ViewerData(
            location=self.viewer_data.location,
            timezone_name=self.viewer_data.timezone_name,
            city_name=self.viewer_data.city_name,
            view_center=self.state.render_view_center,
            edge_fov_deg=self.viewer_data.edge_fov_deg,
            vertical_fov_deg=getattr(self.viewer_data, "vertical_fov_deg", None),
            content_fov_deg=self.viewer_data.content_fov_deg,
            observer_height_m=self.viewer_data.observer_height_m,
            height_add_m=self.viewer_data.height_add_m,
            ground_elevation_m=self.viewer_data.ground_elevation_m,
            location_height_label=self.viewer_data.location_height_label,
            location_height_m=self.viewer_data.location_height_m,
        )
        if viewport_rect is None:
            viewport_rect = self.client_rect()
        geometry = render_geometry.get_screen_geometry(
            int(self.client_width()),
            int(self.client_height()),
            viewer.view_center[0],
            edge_fov_deg=viewer.edge_fov_deg,
            vertical_fov_deg=viewer.vertical_fov_deg,
            content_fov_deg=viewer.content_fov_deg,
        )
        time_obj = self.state.dynamic_display_time
        if time_obj is None:
            time_obj = self._current_time_obj()
        return FrameContext(
            viewer=viewer,
            time_obj=time_obj,
            geometry=geometry,
            viewport_rect=viewport_rect,
            sky_update_interval=self.sky_update_interval,
        )

    def _viewer_data_for_render(self) -> ViewerData:
        return ViewerData(
            location=self.viewer_data.location,
            timezone_name=self.viewer_data.timezone_name,
            city_name=self.viewer_data.city_name,
            view_center=self.state.render_view_center,
            edge_fov_deg=self.viewer_data.edge_fov_deg,
            vertical_fov_deg=getattr(self.viewer_data, "vertical_fov_deg", None),
            content_fov_deg=self.viewer_data.content_fov_deg,
            observer_height_m=self.viewer_data.observer_height_m,
            height_add_m=self.viewer_data.height_add_m,
            ground_elevation_m=self.viewer_data.ground_elevation_m,
            location_height_label=self.viewer_data.location_height_label,
            location_height_m=self.viewer_data.location_height_m,
        )

    def _render_inputs(
        self,
        *,
        celestial_data: CelestialData,
    ) -> RenderInputs:
        return RenderInputs(
            scene=SkyWindowRenderMixin._render_scene_data(
                self,
                celestial_data=celestial_data,
            ),
            style=SkyWindowRenderMixin._render_style(self),
            hud=SkyWindowRenderMixin._render_hud_state(self),
        )

    def _render_scene_data(
        self,
        *,
        celestial_data: CelestialData,
    ) -> RenderSceneData:
        state = self.state
        tropical_cyclone_state = self.tropical_cyclone_state
        tropical_cyclone_snapshots = tropical_cyclone_state.snapshots
        return RenderSceneData(
            celestial_data=celestial_data,
            sky_disc_image=state.sky_disc_image,
            cloud_voxel_image=self._render_cloud_image(),
            terrain_horizon_profile=state.terrain_horizon_profile,
            terrain_horizon_profile_distances_m=state.terrain_horizon_profile_distances_m,
            terrain_secondary_ridges_altaz_layers=state.terrain_secondary_ridges_altaz_layers,
            terrain_secondary_ridges_distances_m_layers=state.terrain_secondary_ridges_distances_m_layers,
            urban_outlines=state.urban_outlines,
            water_overlay_dots=state.water_overlay_dots,
            water_overlay_polylines=self.water_overlay_state.polylines,
            road_night_light_polylines=self.road_night_light_polylines,
            precipitation_columns=state.precipitation_columns,
            tropical_cyclone_snapshots=tropical_cyclone_snapshots,
            satellite_element_epoch_utc=self.satellite_state.element_epoch_utc,
            satellite_records_by_group=self.satellite_state.records_by_group,
            aircraft_snapshots=self.aircraft_state.snapshots,
            meteor_trails=(
                self.meteor_state.result.trails
                if self.meteor_state is not None
                and self.meteor_state.result is not None
                else None
            ),
            meteor_window_end_utc=(
                self.meteor_state.result.window_end_utc
                if self.meteor_state is not None
                and self.meteor_state.result is not None
                else None
            ),
            night_light_glow_profile=state.night_light_glow_profile,
            dynamic_planets=state.dynamic_planets,
        )

    def _render_style(self) -> RenderStyle:
        settings = self.display_settings
        status_line_font = self.status_line_font
        return RenderStyle(
            theme=settings.theme,
            visual_preset=settings.visual_preset,
            text_font=self.text_font,
            status_line_font=cast(QFont, status_line_font),
            show_background_gradient=True,
            show_custom_window_frame=bool(self._frameless_window),
            show_observation_info=bool(settings.show_observation_info),
            show_dso=bool(settings.show_dso),
            show_asterisms=bool(settings.show_asterisms),
            show_guidelines=bool(settings.show_guidelines),
            moon_style=str(settings.moon_style),
            moon_scale=int(settings.moon_scale),
            bright_bodies_mode=str(settings.bright_bodies_mode),
            star_base_radius=float(settings.star_base_radius),
            star_visibility_boost=float(settings.star_visibility_boost),
            asterism_opacity=settings.asterism_opacity,
            sky_disc_alpha=float(settings.sky_disc_alpha),
            asterism_visibility_boost=float(settings.asterism_visibility_boost),
            earth_guide_visibility_boost=float(settings.earth_guide_visibility_boost),
            vmag_limit=float(settings.vmag_limit),
            sky_disc_altaz_rings=str(settings.sky_disc_altaz_rings),
            sky_disc_altaz_rings_hover=str(settings.sky_disc_altaz_rings_hover),
            cloud_disc_alpha=float(settings.cloud_disc_alpha),
            satellite_opacity=float(settings.satellite_opacity),
            terrain_horizon_opacity=float(settings.terrain_horizon_opacity),
            earth_guide_opacity=float(settings.earth_guide_opacity),
            night_light_opacity=float(settings.night_light_opacity),
            diffuse_sky_source=str(settings.diffuse_sky_source),
            akari_ir_bands_opacity=float(settings.akari_ir_bands_opacity),
            ridge_glow_opacity=float(settings.ridge_glow_opacity),
            urban_outline_opacity=float(settings.urban_outline_opacity),
            show_urban_outline_layer=bool(settings.show_urban_outline_layer),
            inverted_city_enabled=bool(
                getattr(
                    self.state,
                    "current_display_mode",
                    "inverted-city"
                    if bool(self.inverted_city_enabled)
                    else "normal",
                )
                == "inverted-city"
            ),
            water_overlay_opacity=float(settings.water_overlay_opacity),
            road_night_lights_opacity=float(settings.road_night_lights_opacity),
            precipitation_opacity=float(settings.precipitation_opacity),
            aircraft_opacity=float(settings.aircraft_opacity),
            meteor_opacity=float(settings.meteor_opacity),
            meteor_max_candidates=int(getattr(self, "meteor_trails_max_candidates", 150)),
            tropical_cyclone_opacity=float(settings.tropical_cyclone_opacity),
            show_tropical_cyclone_overlay=bool(settings.show_tropical_cyclone_overlay),
            star_render_expected_width=int(settings.star_render_expected_width),
            # Clouds cover the stars unless the cursor is inside the window.
            clouds_in_front_of_stars=not bool(
                getattr(self.state, "cursor_inside_window", False)
            ),
        )

    def _resolve_overlay_info_bottom_left(self, mouse_pos: QPoint | None) -> bool:
        overlay_info_bottom_left = bool(self.state.overlay_info_bottom_left)
        if mouse_pos is None:
            return overlay_info_bottom_left
        if self.observation_info_pinned:
            # Pinned CLI modes own the placement; mouse movement must not override it.
            return overlay_info_bottom_left
        window_height = max(1, int(self.client_height()))
        upper_threshold = float(window_height) / 3.0
        lower_threshold = 2.0 * float(window_height) / 3.0
        mouse_y = float(mouse_pos.y())
        if mouse_y <= upper_threshold:
            return True
        if mouse_y >= lower_threshold:
            return False
        return overlay_info_bottom_left

    def _render_hud_state(self) -> RenderHudState:
        status_message = self._status_line_message()
        mode_status_message = self._mode_status_line()
        mouse_pos = self.state.mouse_pos
        if self._startup_input_blocked():
            mouse_pos = None
        # Keep this state write centralized until overlay placement moves to input handlers.
        overlay_info_bottom_left = (
            SkyWindowRenderMixin._resolve_overlay_info_bottom_left(
                self,
                mouse_pos,
            )
        )
        self.state.overlay_info_bottom_left = overlay_info_bottom_left
        viewport_interaction_mode = bool(self.state.viewport_interaction_mode)
        return RenderHudState(
            mouse_pos=mouse_pos,
            overlay_info_bottom_left=overlay_info_bottom_left,
            viewport_interaction_mode=viewport_interaction_mode,
            viewport_interaction_stars=self.state.viewport_interaction_stars,
            simplified_view_enabled=bool(self._simplified_view_enabled()),
            simplified_view_labels_enabled=bool(self._simplified_view_labels_enabled()),
            landscape_mode=bool(
                getattr(self, "_landscape_mode", lambda: False)()
            ),
            landscape_annotation_opacity=float(
                getattr(self, "_landscape_annotation_opacity", 0.0)
            ),
            status_message=status_message,
            mode_status_message=mode_status_message,
        )

    def _update_star_render_stats(self, geometry: ScreenGeometry) -> None:
        win_w = int(self.client_width())
        win_h = int(self.client_height())
        low_w, low_h = compute_star_render_surface_size(
            win_w,
            win_h,
            geometry.radius * 2,
            int(self.display_settings.star_render_expected_width),
        )
        stats = (win_w, win_h, low_w, low_h)
        if stats != self.state.last_star_render_stats:
            logger.info(
                "Star render resolution: window=%dx%d draw=%dx%d",
                win_w,
                win_h,
                low_w,
                low_h,
            )
            self.state.last_star_render_stats = stats

    def _active_jump_highlight_object(self, geometry):
        jump_highlight_name = self.state.jump_highlight_name
        if not jump_highlight_name:
            return None
        jump_highlight_until_ms = self.state.jump_highlight_until_ms
        if time.monotonic() * 1000.0 > jump_highlight_until_ms:
            self.state.jump_highlight_name = None
            self.state.jump_highlight_altaz = None
            self.state.jump_highlight_until_ms = 0.0
            return None
        celestial_data = self.state.celestial_data
        if not celestial_data:
            return None

        target_name = jump_highlight_name
        stars = celestial_data.stars
        star_names = resolve_star_names(stars, celestial_data.star_catalog_meta)
        best_idx = None
        best_vmag = float("inf")
        for idx, raw_name in enumerate(star_names):
            name = str(raw_name).strip()
            if name != target_name:
                continue
            vmag = float(stars["vmag"][idx])
            if vmag < best_vmag:
                best_vmag = vmag
                best_idx = idx

        if best_idx is not None:
            alt = float(stars["alt"][best_idx])
            az = float(stars["az"][best_idx])
        else:
            jump_highlight_altaz = self.state.jump_highlight_altaz
            if jump_highlight_altaz is not None:
                alt, az = jump_highlight_altaz
            else:
                return None

        nx, ny = altaz_to_normalized_xy(
            alt,
            az,
            self.state.render_view_center,
            edge_fov_deg=float(self.viewer_data.edge_fov_deg),
        )
        px, py = render_geometry.normalized_to_screen_xy(nx, ny, geometry)
        return ({"name": target_name}, QPointF(px, py))

    def _draw_current_image_with_hud(
        self,
        painter: QPainter,
        *,
        frame: FrameContext,
        render_inputs: RenderInputs,
    ) -> None:
        label_candidates: list[dict[str, object]] = []
        render_base_scene_into_painter(
            painter,
            frame=frame,
            scene=render_inputs.scene,
            style=render_inputs.style,
            hud=render_inputs.hud,
            compositor=self._compositor,
            label_candidates=label_candidates,
            draw_labels=False,
        )
        render_dynamic_overlay_layers_into_painter(
            painter,
            frame=frame,
            scene=render_inputs.scene,
            style=render_inputs.style,
            highlighted_tropical_cyclone=None,
            fast_mode=render_inputs.hud.viewport_interaction_mode,
            label_candidates=label_candidates,
            draw_labels=(
                not bool(getattr(render_inputs.hud, "landscape_mode", False))
                or float(render_inputs.hud.landscape_annotation_opacity) > 0.0
            ),
            label_opacity=(
                float(render_inputs.hud.landscape_annotation_opacity)
                if bool(getattr(render_inputs.hud, "landscape_mode", False))
                else 1.0
            ),
        )
        highlighted_object = None
        highlighted_dso = None
        jump_highlight = self._active_jump_highlight_object(frame.geometry)
        if jump_highlight is not None:
            highlighted_object = jump_highlight
        render_hud_overlay_into_painter(
            painter,
            frame=frame,
            scene=render_inputs.scene,
            style=render_inputs.style,
            hud=render_inputs.hud,
            highlighted_object=highlighted_object,
            highlighted_dso=highlighted_dso,
            external_moon_image=self.state.moon_hover_image,
            external_solar_image=self.state.solar_hover_image,
            label_candidates=label_candidates,
            search_overlay_target=self.state.persistent_search_target,
        )

    def _draw_current_image_without_hud(
        self,
        painter: QPainter,
        *,
        frame: FrameContext,
        render_inputs: RenderInputs,
    ) -> None:
        render_base_scene_into_painter(
            painter,
            frame=frame,
            scene=render_inputs.scene,
            style=render_inputs.style,
            hud=render_inputs.hud,
            compositor=self._compositor,
        )
        render_dynamic_overlay_layers_into_painter(
            painter,
            frame=frame,
            scene=render_inputs.scene,
            style=render_inputs.style,
            highlighted_tropical_cyclone=None,
            fast_mode=render_inputs.hud.viewport_interaction_mode,
            draw_labels=(
                not bool(getattr(render_inputs.hud, "landscape_mode", False))
                or float(render_inputs.hud.landscape_annotation_opacity) > 0.0
            ),
            label_opacity=(
                float(render_inputs.hud.landscape_annotation_opacity)
                if bool(getattr(render_inputs.hud, "landscape_mode", False))
                else 1.0
            ),
        )

    def render_current_image(self, *, include_hud: bool = False) -> QImage:
        """Render the current window state into an off-screen image."""
        image = QImage(
            self.client_size(),
            QImage.Format.Format_ARGB32_Premultiplied,
        )
        image.fill(Qt.GlobalColor.transparent)
        painter = QPainter(image)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform, True)
        try:
            celestial_data = self.state.celestial_data
            if celestial_data is None:
                loading_color, _ = render_text.get_text_style(self.theme)
                painter.setPen(loading_color)
                painter.setFont(self.text_font)
                painter.drawText(
                    self.client_rect(),
                    Qt.AlignmentFlag.AlignCenter,
                    "Loading celestial data...",
                )
                return image

            frame = self._frame_context_for_render(viewport_rect=self.client_rect())
            render_inputs = self._render_inputs(
                celestial_data=celestial_data,
            )
            if include_hud:
                self._draw_current_image_with_hud(
                    painter,
                    frame=frame,
                    render_inputs=render_inputs,
                )
            else:
                self._draw_current_image_without_hud(
                    painter,
                    frame=frame,
                    render_inputs=render_inputs,
                )
            return image
        finally:
            painter.end()

    def paintEvent(self, _event: QPaintEvent) -> None:
        # A frame is being painted, so the next arrow-key auto-repeat may
        # rotate the view again (see `_handle_client_key_press`).
        self._viewport_rotation_paint_pending = False
        if self._startup_splash_visible():
            return
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform, True)

        celestial_data = self.state.celestial_data
        if celestial_data is None:
            loading_color, _ = render_text.get_text_style(self.theme)
            painter.setPen(loading_color)
            painter.setFont(self.text_font)
            painter.drawText(
                self.client_rect(),
                Qt.AlignmentFlag.AlignCenter,
                "Loading celestial data...",
            )
            return

        frame = self._frame_context_for_render(viewport_rect=self.client_rect())
        geometry = frame.geometry
        timelapse_session = getattr(self.state, "timelapse_session", None)
        if timelapse_session is not None:
            render_inputs = self._render_inputs(celestial_data=celestial_data)
            present_frame, tl_frame, tl_inputs, tl_labels = (
                self._render_timelapse_frame_image(
                    session=timelapse_session,
                    frame=frame,
                    render_inputs=render_inputs,
                )
            )
            display_frame = self._display_frame_image(present_frame)
            painter.drawImage(0, 0, display_frame)
            render_hud_overlay_into_painter(
                painter,
                frame=tl_frame,
                scene=tl_inputs.scene,
                style=tl_inputs.style,
                hud=tl_inputs.hud,
                highlighted_object=None,
                highlighted_dso=None,
                highlighted_satellite=None,
                highlighted_tropical_cyclone=None,
                external_moon_image=None,
                external_solar_image=None,
                label_candidates=tl_labels,
                search_overlay_target=None,
            )
            return

        frame_key = self._render_frame_cache_key(
            frame=frame,
            celestial_data=celestial_data,
            include_fast_overlays=False,
        )
        self._update_star_render_stats(geometry)
        render_inputs = self._render_inputs(
            celestial_data=celestial_data,
        )
        hover_targets: HoverTargets | None = None
        if self.state.viewport_interaction_mode:
            present_frame = self._render_fast_frame_image(
                base_frame_key=frame_key,
                frame=frame,
                render_inputs=render_inputs,
            )
            hover_targets = HoverTargets()
        else:
            mouse_pos = self.state.mouse_pos
            if self._startup_input_blocked():
                mouse_pos = None

            hover_targets = _resolve_hover_targets(
                celestial_data=celestial_data,
                render_viewer=frame.viewer,
                mouse_pos=mouse_pos,
                geometry=geometry,
                satellite_records_by_group=self.satellite_state.records_by_group,
                tropical_cyclone_snapshots=self.tropical_cyclone_state.snapshots,
                time_obj=frame.time_obj,
                show_dso=bool(self.show_dso),
            )
            jump_highlight = self._active_jump_highlight_object(geometry)
            if jump_highlight is not None:
                hover_targets = HoverTargets(
                    object=jump_highlight,
                    dso=hover_targets.dso,
                    satellite=hover_targets.satellite,
                    tropical_cyclone=hover_targets.tropical_cyclone,
                )
            self._prepare_solar_hover_image(frame)
            self._prepare_moon_hover_image(hover_targets, frame)
            present_frame = self._render_normal_frame_image(
                base_frame_key=frame_key,
                frame=frame,
                render_inputs=render_inputs,
            )
        display_frame = self._display_frame_image(present_frame)
        painter.drawImage(0, 0, display_frame)
        if hover_targets is not None:
            self._draw_volatile_overlay_layers(
                painter,
                frame=frame,
                render_inputs=render_inputs,
                hover_targets=hover_targets,
            )
        if self._pending_periodic_debug_snapshot_path is not None:
            debug_snapshot_frame = (
                SkyWindowRenderMixin._compose_periodic_debug_snapshot_image(
                    self,
                    present_frame,
                    hover_targets=hover_targets,
                    frame=frame,
                    render_inputs=render_inputs,
                )
            )
            self._flush_periodic_debug_snapshot_save(debug_snapshot_frame)
