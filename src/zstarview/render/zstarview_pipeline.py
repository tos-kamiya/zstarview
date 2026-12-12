"""Scenic presentation used by the regular ``zstarview`` viewer."""

from __future__ import annotations

from dataclasses import replace
from typing import Any

from PySide6.QtCore import QPointF, QRect, QRectF, Qt
from PySide6.QtGui import QImage, QPainter

from ..cloud_voxel_style import cloud_display_opacity, cloud_star_dimming
from ..gui.composite import SkyCompositorCache
from ..night_lights import night_light_strength_factor
from ..road_night_lights import road_night_light_lamp_strength_factor
from ..types import CelestialObject, ScreenGeometry, ViewerData, ViewProjection
from . import molecular_cloud_overlay as render_molecular_cloud_overlay
from . import pipeline as shared
from . import sky_disc as render_sky_disc
from . import time_of_day_marker as render_time_of_day_marker
from .aerosol_profile import bundled_aod550_or_default
from .precipitation import draw_precipitation_columns
from .render_types import FrameContext, RenderHudState, RenderSceneData, RenderStyle

ORIENTATION_INTERACTION_STAR_VMAG_LIMIT = 4.0
TIME_OF_DAY_MARKER_SKY_ALT_DEG = 0.0
TIME_OF_DAY_MARKER_SKY_MAX_ALT_DEG = 3.0
TIME_OF_DAY_MARKER_SKY_SAMPLE_COUNT = 4


def render_base_scene_into_painter(
    painter: QPainter,
    *,
    frame: FrameContext,
    scene: RenderSceneData,
    style: RenderStyle,
    hud: RenderHudState,
    compositor: SkyCompositorCache,
    label_candidates: list[dict[str, Any]] | None = None,
    draw_labels: bool = True,
    draw_direction_labels: bool = True,
    draw_stars: bool = True,
    draw_planets: bool = True,
    draw_asterisms: bool = True,
    terrain_foreground_image: QImage | None = None,
    draw_deferred_cloud_layers: bool = True,
) -> None:
    """Render the regular scenic base scene.

    ``terrain_foreground_image``, when given, is a transparent viewport-sized
    image produced by :func:`render_terrain_foreground_into_painter` for the
    same frame; it replaces drawing those layers here so callers can cache
    them independently of the sky layers.

    When ``style.clouds_in_front_of_stars`` is true, the clouds and the
    terrain foreground move after the stars and planets.  Callers that draw
    stars and planets separately pass ``draw_deferred_cloud_layers=False``
    and call :func:`render_deferred_cloud_layers_into_painter` themselves
    after those layers.
    """
    win_w, win_h = int(frame.viewport_rect.width()), int(frame.viewport_rect.height())
    star_surface_size = shared.compute_star_render_surface_size(
        win_w,
        win_h,
        frame.geometry.radius * 2,
        style.star_render_expected_width,
    )
    star_render_cache = getattr(compositor, "star_render_cache", None)
    _clear_background_layer(painter, frame.viewport_rect)
    _draw_background_layer(
        painter,
        geometry=frame.geometry,
        viewport_rect=frame.viewport_rect,
        viewer=frame.viewer,
        style=style,
        landscape_mode=shared._landscape_mode(hud),
        draw_menu_button=not hud.viewport_interaction_mode,
    )
    sky_cloud_style = (
        replace(
            style,
            cloud_disc_alpha=0.0,
            earth_guide_opacity=0.0,
        )
        if shared._simplified_view_active(hud)
        else replace(style, cloud_disc_alpha=0.0)
        if hud.viewport_interaction_mode
        else style
    )
    defer_clouds = bool(style.clouds_in_front_of_stars)
    if defer_clouds:
        sky_cloud_style = replace(sky_cloud_style, cloud_disc_alpha=0.0)
    _draw_sky_cloud_layers(
        painter,
        geometry=frame.geometry,
        scene=scene,
        viewer=frame.viewer,
        style=sky_cloud_style,
        compositor=compositor,
        simplified_view_active=shared._simplified_view_active(hud),
        landscape_mode=shared._landscape_mode(hud),
        fast_mode=hud.viewport_interaction_mode,
        draw_sky_disc=not hud.viewport_interaction_mode,
        time_obj=frame.time_obj,
    )
    sun_altaz = shared._sun_altaz(scene.celestial_data)
    if sun_altaz is not None and frame.time_obj is not None:
        aerosol_optical_depth = bundled_aod550_or_default(
            float(frame.viewer.location[0]),
            float(frame.viewer.location[1]),
            int(frame.time_obj.datetime.month),
        )
        render_time_of_day_marker.draw_time_of_day_marker(
            painter,
            frame.viewport_rect,
            bottom_left=(
                hud.time_of_day_marker_bottom_left
                if hud.time_of_day_marker_bottom_left is not None
                else not hud.overlay_info_bottom_left
            ),
            tint_rgba=render_sky_disc.sky_color_near_solar_horizon(
                sun_altaz,
                alpha=1.0,
                exposure=1.0,
                observer_height_m=float(frame.viewer.observer_height_m),
                aerosol_optical_depth=aerosol_optical_depth,
                max_alt_deg=TIME_OF_DAY_MARKER_SKY_MAX_ALT_DEG,
                sample_count=TIME_OF_DAY_MARKER_SKY_SAMPLE_COUNT,
            ),
        )
    if not defer_clouds or hud.viewport_interaction_mode:
        _draw_guide_layer(
            painter,
            frame=frame,
            style=style,
            hud=hud,
            draw_direction_labels=draw_direction_labels,
        )
    if hud.viewport_interaction_mode:
        _draw_viewport_interaction_layers(
            painter,
            geometry=frame.geometry,
            viewport_rect=frame.viewport_rect,
            scene=scene,
            viewer=frame.viewer,
            style=style,
            hud=hud,
            draw_planets=draw_planets,
        )
        return

    label_reservations: list[QRectF] = []
    local_label_candidates = label_candidates if label_candidates is not None else []
    _draw_terrain_layers(
        painter,
        geometry=frame.geometry,
        scene=scene,
        viewer=frame.viewer,
        style=style,
        simplified_view_active=shared._simplified_view_active(hud),
        landscape_mode=shared._landscape_mode(hud),
        highlighted_object=None,
        label_reservations=label_reservations,
        label_candidates=local_label_candidates,
        draw_asterisms=draw_asterisms,
        landscape_annotation_opacity=shared._landscape_annotation_opacity(hud),
        terrain_foreground_image=terrain_foreground_image,
        draw_terrain_foreground=not defer_clouds,
    )
    if draw_stars:
        shared._draw_star_layer(
            painter,
            geometry=frame.geometry,
            viewport_rect=frame.viewport_rect,
            scene=scene,
            viewer=frame.viewer,
            style=style,
            star_render_surface_size=star_surface_size,
            separate_bright_stars=True,
            render_cache=star_render_cache,
        )
    if draw_planets:
        shared._draw_planet_layer(
            painter,
            geometry=frame.geometry,
            scene=scene,
            viewer=frame.viewer,
            style=style,
            outline_bright_bodies=str(style.bright_bodies_mode) == "outline",
            dark_contrast_enabled=float(style.sky_disc_alpha) > 0.0,
            label_candidates=local_label_candidates,
        )
    if defer_clouds and draw_deferred_cloud_layers:
        render_deferred_cloud_layers_into_painter(
            painter,
            frame=frame,
            scene=scene,
            style=style,
            hud=hud,
            compositor=compositor,
            terrain_foreground_image=terrain_foreground_image,
            draw_direction_labels=draw_direction_labels,
        )
    if draw_labels:
        painter.save()
        painter.setOpacity(
            painter.opacity() * shared._landscape_annotation_opacity(hud)
        )
        shared.render_text._draw_label_candidates(
            painter,
            local_label_candidates,
            style.text_font,
        )
        painter.restore()


def _draw_background_layer(
    painter: QPainter,
    *,
    geometry: ScreenGeometry,
    viewport_rect: QRect,
    viewer: ViewerData,
    style: RenderStyle,
    landscape_mode: bool = False,
    draw_menu_button: bool = True,
) -> None:
    if not style.show_background_gradient:
        return
    shared.render_background.draw_radial_background(
        painter,
        QRectF(viewport_rect),
        geometry,
        theme=style.theme,
        edge_fov_deg=float(viewer.edge_fov_deg),
        content_fov_deg=float(viewer.content_fov_deg),
        opaque=(
            not style.show_custom_window_frame
            if style.opaque_background is None
            else style.opaque_background
        ),
        altaz_rings_mode=("off" if landscape_mode else style.sky_disc_altaz_rings),
        view_center=viewer.view_center,
    )
    if style.show_custom_window_frame:
        shared.render_background.draw_window_border(
            painter,
            QRectF(viewport_rect),
            theme=style.theme,
            draw_menu_button=draw_menu_button,
        )


def _clear_background_layer(painter: QPainter, viewport_rect: QRect) -> None:
    painter.save()
    painter.setCompositionMode(QPainter.CompositionMode.CompositionMode_Clear)
    painter.fillRect(viewport_rect, Qt.GlobalColor.transparent)
    painter.setCompositionMode(QPainter.CompositionMode.CompositionMode_SourceOver)
    painter.restore()


def _artificial_light_attenuation_enabled(
    scene: RenderSceneData,
    style: RenderStyle,
    *,
    simplified_view_active: bool,
) -> bool:
    if simplified_view_active:
        return False
    night_lights_visible = (
        float(style.night_light_opacity) > 0.0
        and scene.night_light_glow_profile is not None
    )
    road_lights_visible = (
        float(style.road_night_lights_opacity) > 0.0
        and bool(scene.road_night_light_polylines)
    )
    urban_roofs_visible = (
        style.show_urban_outline_layer
        and float(style.urban_outline_opacity) > 0.0
        and bool(scene.urban_outlines)
    )
    return night_lights_visible or road_lights_visible or urban_roofs_visible


def _draw_sky_cloud_layers(
    painter: QPainter,
    *,
    geometry: ScreenGeometry,
    scene: RenderSceneData,
    viewer: ViewerData,
    style: RenderStyle,
    compositor: SkyCompositorCache,
    simplified_view_active: bool = False,
    landscape_mode: bool = False,
    fast_mode: bool = False,
    draw_sky_disc: bool = True,
    time_obj: Any | None = None,
) -> None:
    sun_alt_deg = shared._sun_alt_deg(scene.celestial_data)
    solar_night_light_factor = (
        1.0
        if sun_alt_deg is None
        else night_light_strength_factor(float(sun_alt_deg))
    )
    target_night_light_factor = shared.scene_night_light_opacity_factor(scene, viewer)
    # The compositor applies the solar-altitude factor. Divide it out here so
    # its final result is the roof-fill factor with the 0.05 floor removed.
    pre_solar_night_light_factor = (
        target_night_light_factor / solar_night_light_factor
        if solar_night_light_factor > 0.0
        else 0.0
    )
    effective_night_light_opacity = (
        0.0
        if simplified_view_active
        else float(style.night_light_opacity) * pre_solar_night_light_factor
    )
    effective_diffuse_sky_opacity = shared.scene_diffuse_sky_opacity_factor(
        scene,
        viewer,
        base_opacity=float(style.akari_ir_bands_opacity),
        artificial_lights_enabled=_artificial_light_attenuation_enabled(
            scene,
            style,
            simplified_view_active=simplified_view_active,
        ),
    )
    sun_altaz = shared._sun_altaz(scene.celestial_data)
    compositor.draw(
        painter,
        geometry,
        scene.sky_disc_image,
        viewer_data=viewer,
        show_guidelines=style.show_guidelines and not landscape_mode,
        terrain_profile_altaz=(
            scene.terrain_horizon_profile
            if style.terrain_horizon_opacity > 0.0
            else None
        ),
        terrain_profile_distances_m=(
            scene.terrain_horizon_profile_distances_m
            if style.terrain_horizon_opacity > 0.0
            else None
        ),
        terrain_secondary_ridges_altaz_layers=(
            scene.terrain_secondary_ridges_altaz_layers
            if style.terrain_horizon_opacity > 0.0
            else None
        ),
        terrain_secondary_ridges_distances_m_layers=(
            scene.terrain_secondary_ridges_distances_m_layers
            if style.terrain_horizon_opacity > 0.0
            else None
        ),
        night_light_glow_profile=(
            None if simplified_view_active else scene.night_light_glow_profile
        ),
        earth_guide_opacity=style.earth_guide_opacity,
        earth_guide_visibility_boost=style.earth_guide_visibility_boost,
        night_light_opacity=effective_night_light_opacity,
        ridge_glow_opacity=(
            0.0 if simplified_view_active else float(style.ridge_glow_opacity)
        ),
        sun_altaz=sun_altaz,
        molecular_cloud_overlay=render_molecular_cloud_overlay.render_molecular_cloud_overlay(
            width=int(
                painter.viewport().width()
                if callable(getattr(painter, "viewport", None))
                else geometry.radius * 2
            ),
            height=int(
                painter.viewport().height()
                if callable(getattr(painter, "viewport", None))
                else geometry.radius * 2
            ),
            geometry=geometry,
            projection=ViewProjection(
                view_center=viewer.view_center,
                edge_fov_deg=viewer.edge_fov_deg,
                content_fov_deg=viewer.content_fov_deg,
            ),
            sun_alt_deg=shared._sun_alt_deg(scene.celestial_data),
            time_obj=time_obj,
            observer_lat_deg=viewer.location[0],
            observer_lon_deg=viewer.location[1],
            source=str(style.diffuse_sky_source),
            opacity=effective_diffuse_sky_opacity,
        ),
        ground_reset_rgba=shared._ground_reset_rgba_for_theme(style.theme),
        theme=style.theme,
        fast_mode=bool(fast_mode),
        draw_sky_disc=bool(draw_sky_disc),
        sky_disc_altaz_rings=(
            "off" if landscape_mode else str(style.sky_disc_altaz_rings)
        ),
    )
    _draw_cloud_voxel_layer(
        painter,
        geometry=geometry,
        scene=scene,
        viewer=viewer,
        cloud_alpha=float(style.cloud_disc_alpha),
        compositor=compositor,
    )


def _draw_guide_layer(
    painter: QPainter,
    *,
    frame: FrameContext,
    style: RenderStyle,
    hud: RenderHudState,
    draw_direction_labels: bool,
) -> None:
    shared._draw_guide_layer(
        painter,
        geometry=frame.geometry,
        viewport_rect=frame.viewport_rect,
        viewer=frame.viewer,
        style=style,
        draw_direction_labels=draw_direction_labels,
        landscape_mode=(
            shared._landscape_mode(hud)
            and shared._landscape_annotation_opacity(hud) <= 0.0
        ),
        opacity=shared._landscape_annotation_opacity(hud),
    )


def _draw_cloud_voxel_layer(
    painter: QPainter,
    *,
    geometry: ScreenGeometry,
    scene: RenderSceneData,
    viewer: ViewerData,
    cloud_alpha: float,
    compositor: SkyCompositorCache,
    in_front_of_stars: bool = False,
) -> None:
    if float(cloud_alpha) <= 0.0:
        return
    sun_alt_deg = shared._sun_alt_deg(scene.celestial_data)
    display_opacity = cloud_display_opacity(float(cloud_alpha), sun_alt_deg)
    compositor.draw_cloud_voxel_overlay(
        painter,
        geometry=geometry,
        projection=ViewProjection(
            view_center=viewer.view_center,
            edge_fov_deg=viewer.edge_fov_deg,
            content_fov_deg=viewer.content_fov_deg,
        ),
        cloud_rgba=scene.cloud_voxel_image,
        cloud_alpha=display_opacity,
        star_dimming=(
            cloud_star_dimming(float(cloud_alpha))
            if in_front_of_stars
            else None
        ),
    )


def render_deferred_cloud_layers_into_painter(
    painter: QPainter,
    *,
    frame: FrameContext,
    scene: RenderSceneData,
    style: RenderStyle,
    hud: RenderHudState,
    compositor: SkyCompositorCache,
    terrain_foreground_image: QImage | None = None,
    draw_direction_labels: bool = True,
) -> None:
    """Draw the clouds over stars and planets, then guides and terrain.

    Used when ``style.clouds_in_front_of_stars`` is true.  The clouds use the
    same SourceOver compositing as the in-front-of-sky order, so a cloud dims
    the stars and planets behind it by its displayed opacity.  The guide
    annotations (direction labels, grid, zenith and pole markers) stay above
    the clouds, as in the other order.
    """
    if hud.viewport_interaction_mode:
        return
    simplified_view_active = shared._simplified_view_active(hud)
    if not simplified_view_active:
        _draw_cloud_voxel_layer(
            painter,
            geometry=frame.geometry,
            scene=scene,
            viewer=frame.viewer,
            cloud_alpha=float(style.cloud_disc_alpha),
            compositor=compositor,
            in_front_of_stars=True,
        )
    _draw_guide_layer(
        painter,
        frame=frame,
        style=style,
        hud=hud,
        draw_direction_labels=draw_direction_labels,
    )
    if terrain_foreground_image is not None:
        painter.drawImage(0, 0, terrain_foreground_image)
    else:
        _draw_terrain_foreground_layers(
            painter,
            geometry=frame.geometry,
            scene=scene,
            viewer=frame.viewer,
            style=style,
            simplified_view_active=simplified_view_active,
            line_width_scale=shared.compute_star_render_upscale_factor(
                frame.geometry.radius * 2,
                style.star_render_expected_width,
            ),
        )


def _draw_terrain_layers(
    painter: QPainter,
    *,
    geometry: ScreenGeometry,
    scene: RenderSceneData,
    viewer: ViewerData,
    style: RenderStyle,
    simplified_view_active: bool = False,
    landscape_mode: bool = False,
    highlighted_object: tuple[CelestialObject, QPointF] | None,
    label_reservations: list[QRectF],
    label_candidates: list[dict[str, Any]],
    draw_asterisms: bool = True,
    landscape_annotation_opacity: float = 1.0,
    terrain_foreground_image: QImage | None = None,
    draw_terrain_foreground: bool = True,
) -> None:
    content_fov_deg = float(viewer.content_fov_deg)
    line_width_scale = shared.compute_star_render_upscale_factor(
        geometry.radius * 2,
        style.star_render_expected_width,
    )
    simplified_view_content_alpha_scale = 0.4 if simplified_view_active else 1.0
    if style.show_dso:
        shared.render_deep_sky_objects.draw_deep_sky_shapes(
            painter,
            geometry,
            viewer,
            scene.celestial_data,
            opacity_scale=simplified_view_content_alpha_scale,
        )
    annotation_opacity = (
        float(landscape_annotation_opacity) if landscape_mode else 1.0
    )
    if (
        draw_asterisms
        and annotation_opacity > 0.0
        and style.show_asterisms
        and (style.asterism_opacity is None or style.asterism_opacity > 0.0)
    ):
        painter.save()
        painter.setOpacity(painter.opacity() * annotation_opacity)
        shared.render_asterisms.draw_asterisms(
            painter,
            geometry,
            viewer,
            scene.celestial_data,
            highlighted_object,
            style.text_font,
            label_reservations,
            label_candidates=label_candidates,
            theme=style.theme,
            line_width_scale=line_width_scale,
            base_line_width_scale=line_width_scale
            * float(style.asterism_visibility_boost),
            base_line_alpha_scale=float(style.asterism_visibility_boost)
            * simplified_view_content_alpha_scale,
            opacity=style.asterism_opacity,
            content_fov_deg=content_fov_deg,
            draw_base=True,
            draw_highlight=False,
        )
        painter.restore()
    if style.show_guidelines and annotation_opacity > 0.0:
        painter.save()
        painter.setOpacity(painter.opacity() * annotation_opacity)
        shared.render_guides.draw_sky_reference_lines(
            painter,
            geometry,
            viewer,
            scene.celestial_data,
            theme=style.theme,
        )
        painter.restore()
    if not draw_terrain_foreground:
        return
    if terrain_foreground_image is not None:
        painter.drawImage(0, 0, terrain_foreground_image)
    else:
        _draw_terrain_foreground_layers(
            painter,
            geometry=geometry,
            scene=scene,
            viewer=viewer,
            style=style,
            simplified_view_active=simplified_view_active,
            line_width_scale=line_width_scale,
        )


def render_terrain_foreground_into_painter(
    painter: QPainter,
    *,
    frame: FrameContext,
    scene: RenderSceneData,
    style: RenderStyle,
    hud: RenderHudState,
    draw_urban_outlines: bool = True,
) -> None:
    """Draw the terrain/water/road/precipitation/urban layers of the base scene.

    These layers do not depend on the sky-colour disc or clouds and draw only
    with SourceOver, so drawing them onto a transparent image and compositing
    that image matches drawing them directly onto the base scene.
    """
    _draw_terrain_foreground_layers(
        painter,
        geometry=frame.geometry,
        scene=scene,
        viewer=frame.viewer,
        style=style,
        simplified_view_active=shared._simplified_view_active(hud),
        line_width_scale=shared.compute_star_render_upscale_factor(
            frame.geometry.radius * 2,
            style.star_render_expected_width,
        ),
        draw_urban_outlines=draw_urban_outlines,
    )


def _draw_terrain_foreground_layers(
    painter: QPainter,
    *,
    geometry: ScreenGeometry,
    scene: RenderSceneData,
    viewer: ViewerData,
    style: RenderStyle,
    simplified_view_active: bool,
    line_width_scale: float,
    draw_urban_outlines: bool = True,
) -> None:
    if simplified_view_active:
        shared._draw_main_terrain_profile_layer(
            painter,
            geometry=geometry,
            scene=scene,
            viewer=viewer,
            style=style,
            line_width_scale=line_width_scale,
            fast_mode=True,
        )
    if not simplified_view_active:
        if scene.terrain_secondary_ridges_image is not None:
            painter.drawImage(0, 0, scene.terrain_secondary_ridges_image)
        else:
            shared.render_terrain.draw_terrain_secondary_ridges(
                painter,
                geometry,
                viewer,
                scene.terrain_secondary_ridges_altaz_layers,
                scene.terrain_secondary_ridges_distances_m_layers,
                opacity=max(0.0, float(style.terrain_horizon_opacity) * 0.72),
                line_width_scale=line_width_scale,
                layer_style=style.theme.overlays.terrain_horizon,
            )
        if shared._should_draw_water_overlay(scene, style):
            shared.render_terrain.draw_water_overlay_polylines(
                painter,
                geometry,
                viewer,
                list(scene.water_overlay_polylines)
                if scene.water_overlay_polylines
                else None,
                opacity=style.water_overlay_opacity * 0.85,
                line_width_scale=line_width_scale,
                layer_style=style.theme.overlays.water,
                terrain_profile_altaz=scene.terrain_horizon_profile,
                terrain_profile_distances_m=scene.terrain_horizon_profile_distances_m,
            )
        if scene.road_night_light_polylines:
            sun_alt_deg = shared._sun_alt_deg(scene.celestial_data)
            sun_factor = (
                1.0
                if sun_alt_deg is None
                else night_light_strength_factor(float(sun_alt_deg))
            )
            lamp_sun_factor = (
                1.0
                if sun_alt_deg is None
                else road_night_light_lamp_strength_factor(float(sun_alt_deg))
            )
            point_opacity = float(style.road_night_lights_opacity) * 0.8 * lamp_sun_factor
            shared.render_terrain.draw_road_night_lights(
                painter,
                geometry,
                viewer,
                scene.road_night_light_polylines,
                opacity=float(style.road_night_lights_opacity)
                * shared.scene_post_solar_midnight_activity_factor(scene, viewer)
                * sun_factor,
                point_opacity=point_opacity,
                line_width_scale=line_width_scale,
            )
        draw_precipitation_columns(
            painter,
            geometry,
            viewer,
            scene.precipitation_columns,
            opacity=float(style.precipitation_opacity),
            line_width_scale=line_width_scale,
        )
        if draw_urban_outlines:
            shared._draw_urban_outline_layer(
                painter,
                geometry=geometry,
                scene=scene,
                viewer=viewer,
                style=style,
            )


def _draw_viewport_interaction_layers(
    painter: QPainter,
    *,
    geometry: ScreenGeometry,
    viewport_rect: QRect,
    scene: RenderSceneData,
    viewer: ViewerData,
    style: RenderStyle,
    hud: RenderHudState,
    draw_planets: bool = True,
) -> None:
    """Render the reduced scenic frame used while the viewport is moving."""
    line_width_scale = shared.compute_star_render_upscale_factor(
        geometry.radius * 2,
        style.star_render_expected_width,
    )
    interaction_celestial_data = scene.celestial_data
    if hud.viewport_interaction_stars is not None:
        interaction_celestial_data = replace(
            scene.celestial_data,
            stars=hud.viewport_interaction_stars,
        )
    if style.show_guidelines and not shared._landscape_mode(hud):
        shared.render_guides.draw_sky_reference_lines(
            painter,
            geometry,
            viewer,
            scene.celestial_data,
            theme=style.theme,
        )
    shared._draw_star_layer(
        painter,
        geometry=geometry,
        viewport_rect=viewport_rect,
        scene=replace(scene, celestial_data=interaction_celestial_data),
        viewer=viewer,
        style=style,
        star_render_surface_size=None,
        draw_vmag_limit=ORIENTATION_INTERACTION_STAR_VMAG_LIMIT,
        fast_mode=True,
    )
    if draw_planets:
        shared._draw_planet_layer(
            painter,
            geometry=geometry,
            scene=scene,
            viewer=viewer,
            style=style,
            outline_bright_bodies=str(style.bright_bodies_mode) == "outline",
            dark_contrast_enabled=float(style.sky_disc_alpha) > 0.0,
            label_candidates=[],
            draw_labels=False,
        )
    shared.render_terrain._draw_terrain_profile_layer(
        painter,
        geometry,
        viewer,
        scene.terrain_horizon_profile,
        scene.terrain_horizon_profile_distances_m,
        spec=shared.render_terrain.TerrainHorizonRenderSpec(
            opacity=style.terrain_horizon_opacity,
            base_width=shared.render_terrain.TERRAIN_HORIZON_FAST_WIDTH,
            far_base_width=shared.render_terrain.TERRAIN_HORIZON_FAR_BASE_WIDTH,
            fg_alpha=shared.render_terrain.terrain_horizon_line_alpha(
                style.terrain_horizon_opacity
                * style.theme.overlays.terrain_horizon.alpha_scale
            ),
            line_width_scale=(
                line_width_scale * style.theme.overlays.terrain_horizon.width_scale
            ),
            color_rgb=style.theme.overlays.terrain_horizon.rgb,
            fast_mode=True,
            distance_widths=True,
        ),
        is_in_fov_func=shared.render_terrain.is_in_fov,
        altaz_to_normalized_xy_func=shared.render_terrain.altaz_to_normalized_xy,
        normalized_to_screen_xy_func=shared.render_terrain.normalized_to_screen_xy,
        split_by_gaps_func=shared.render_terrain.split_by_gaps,
    )
    if shared._should_draw_water_overlay(scene, style):
        water_surface_rings = [
            polyline
            for polyline in (scene.water_overlay_polylines or ())
            if polyline.points
            and all(point.scan_distance_m is not None for point in polyline.points)
        ]
        shared.render_terrain.draw_water_overlay_polylines(
            painter,
            geometry,
            viewer,
            water_surface_rings or None,
            opacity=style.water_overlay_opacity * 0.85,
            line_width_scale=line_width_scale,
            fast_mode=True,
            layer_style=style.theme.overlays.water,
            apply_terrain_occlusion=False,
        )
