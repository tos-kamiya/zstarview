from __future__ import annotations

from types import SimpleNamespace
from typing import TypeVar

import pytest
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QDoubleSpinBox,
    QFormLayout,
    QLabel,
    QSpinBox,
)

import zstarview.gui.startup_dialog as startup_dialog_module
import zstarview.search.places as search_places_module
from zstarview.gui.startup_dialog import (
    StartupDialog,
    _coerce_float_value,
    _coerce_int_value,
)
from zstarview.location_resolver import PlaceSearchCandidate, ResolvedLocation
from zstarview.search.models import SearchJumpTarget

_app = QApplication.instance() or QApplication([])

_T = TypeVar("_T")


def _req(value: _T | None) -> _T:
    assert value is not None
    return value


def _form_labels(layout: QFormLayout) -> list[str]:
    labels: list[str] = []
    for index in range(layout.rowCount()):
        item = layout.itemAt(index, QFormLayout.ItemRole.LabelRole)
        assert item is not None
        widget = item.widget()
        assert isinstance(widget, QLabel)
        labels.append(widget.text())
    return labels


def test_startup_dialog_numeric_coercion_uses_fallbacks() -> None:
    assert _coerce_float_value("observer_height_m", None, 0.0) == 1.7
    assert _coerce_float_value("other", None, 2.5) == 2.5
    assert _coerce_int_value("other", None, 7) == 7


def test_startup_dialog_wall_radius_is_restored_and_applied() -> None:
    from zstarview.cli.args import parse_args
    from zstarview.gui.viewer import _apply_gui_profile_to_args

    dialog = StartupDialog(profile={"urban_outline_wall_radius_km": 0.2})
    assert "Building wall radius km" in _form_labels(dialog._overlay_layouts["Urban Outline"])
    widget = dialog._widgets["urban_outline_wall_radius_km"]
    assert isinstance(widget, QDoubleSpinBox)
    assert widget.value() == pytest.approx(0.2)

    widget.setValue(0.0)
    profile = dialog.selected_profile()
    dialog._validate_profile(profile)
    args = parse_args([])
    _apply_gui_profile_to_args(args, profile)
    assert args.urban_outline_wall_radius_km == 0.0

    dialog.reset_to_defaults()
    assert widget.value() == pytest.approx(0.5)


@pytest.mark.parametrize(
    ("saved_value", "expected"),
    [
        (None, "holes,3"),
        (("cutout", 16, 1.0), "cutout,16"),
        (["cutout", 24, 1.0], "cutout,24"),
        (("holes", 6, 1.0), "holes,6"),
    ],
)
def test_startup_dialog_cloud_mark_profile_can_be_validated(saved_value, expected) -> None:
    profile = {} if saved_value is None else {"cloud_stripe": saved_value}
    dialog = StartupDialog(profile=profile)

    selected = dialog.selected_profile()
    assert selected["cloud_stripe"] == expected
    dialog._validate_profile(selected)

    dialog.reset_to_defaults()
    selected = dialog.selected_profile()
    assert selected["cloud_stripe"] == "holes,3"
    dialog._validate_profile(selected)


def test_startup_dialog_tabs_follow_requested_order() -> None:
    dialog = StartupDialog()

    assert dialog.width() >= 680
    assert dialog.height() == 520
    assert dialog._tabs.count() == 6
    assert dialog._tabs.tabText(0) == "Observing Conditions"
    assert dialog._tabs.tabText(1) == "Search"
    assert dialog._tabs.tabText(2) == "Celestial"
    assert dialog._tabs.tabText(3) == "Atmosphere"
    assert dialog._tabs.tabText(4) == "Ground"
    assert dialog._tabs.tabText(5) == "General"
    assert list(dialog._observing_sections) == ["Location", "View", "Time"]
    assert all(section.is_expanded() for section in dialog._observing_sections.values())
    dialog._observing_sections["Location"]._button.setChecked(False)
    assert dialog._observing_sections["Location"].is_expanded() is False
    assert _req(dialog._location_auto_radio).text() == "Current location"
    assert _req(dialog._location_last_radio).text() == "Last location"
    assert _req(dialog._location_city_radio).text() == "City"
    assert _req(dialog._location_place_radio).text() == "Search results"
    # The default matches the CLI: an omitted location means auto.
    assert _req(dialog._location_auto_radio).isChecked() is True
    assert _req(dialog._location_city_radio).isChecked() is False
    assert _req(dialog._location_place_radio).isChecked() is False
    assert dialog._widgets["city"].isEnabled() is False
    _req(dialog._location_city_radio).setChecked(True)
    assert dialog._widgets["city"].isEnabled() is True
    city_widget = dialog._widgets["city"]
    expected_city_height = city_widget.fontMetrics().lineSpacing() * 3 + 12
    assert city_widget.minimumHeight() == expected_city_height
    assert city_widget.maximumHeight() == expected_city_height
    assert "place" not in dialog._widgets
    assert "place_countrycode" not in dialog._widgets
    assert "place_lang" not in dialog._widgets
    assert _req(dialog._city_auto_button).text() == "Auto Search"
    assert _req(dialog._city_search_button).text() == "Search ..."
    assert _req(dialog._city_search_button).isEnabled() is False
    assert dialog._widgets["view_center_alt"].isEnabled() is True
    assert isinstance(dialog._widgets["twinkle_count"], QSpinBox)
    assert isinstance(dialog._widgets["meteor_trails_max_candidates"], QSpinBox)
    assert dialog._widgets["twinkle_count"].value() == 30
    celestial_layout = dialog._tab_layouts["Celestial"]
    celestial_labels = _form_labels(celestial_layout)
    assert celestial_labels.index("Diffuse sky opacity") < celestial_labels.index(
        "Twinkle count"
    ) < celestial_labels.index("Guidelines visibility")
    assert dialog._widgets["meteor_trails_opacity"].value() == pytest.approx(0.5)
    assert dialog._widgets["meteor_trails_max_candidates"].value() == 150
    assert _req(dialog._view_center_alt_hint_label).text() == "Alt value: 0 is horizontal, 90 is zenith."
    assert dialog._widgets["edge_fov_deg"].isEnabled() is True
    assert set(dialog._view_center_az_buttons) == {"N", "E", "S", "W"}
    assert all(button.width() == 28 for button in dialog._view_center_az_buttons.values())
    assert _req(dialog._time_current_radio).text() == "Current time"
    assert _req(dialog._time_relative_radio).text() == "Relative time"
    assert _req(dialog._time_absolute_radio).text() == "Absolute time"
    assert _req(dialog._time_current_radio).isChecked() is True
    assert _req(dialog._time_relative_radio).isChecked() is False
    assert _req(dialog._time_absolute_radio).isChecked() is False
    assert dialog._widgets["hours"].isEnabled() is False
    assert dialog._widgets["datetime"].isEnabled() is False
    assert list(dialog._overlay_sections) == [
        "Sky",
        "Clouds",
        "Forecast Precipitation",
        "Tropical Cyclone",
        "Aircraft and Satellites",
        "Meteor Trails",
        "Ground and Guides",
        "Urban Outline",
    ]


def test_startup_dialog_overlay_sections_and_general_fields() -> None:
    dialog = StartupDialog()

    assert "twinkle_count" in dialog._widgets
    assert "meteor_trails_opacity" in dialog._widgets
    assert "urban_outline_feature_type" not in dialog._widgets
    assert "urban_outline_min_height_m" not in dialog._widgets
    assert dialog._overlay_sections["Sky"].is_expanded() is True
    assert "tropical_cyclone_opacity" in dialog._widgets
    assert "precipitation_opacity" in dialog._widgets
    assert (
        dialog._overlay_section_by_key["precipitation_opacity"]
        == "Forecast Precipitation"
    )
    assert dialog._overlay_section_by_key["tropical_cyclone_opacity"] == "Tropical Cyclone"
    geo_widget = dialog._widgets["geo_satellite"]
    assert isinstance(geo_widget, QCheckBox)
    assert geo_widget.isChecked() is False
    clouds_layout = dialog._overlay_layouts["Clouds"]
    assert _form_labels(clouds_layout) == [
        "Cloud opacity",
        "Geo-satellite",
        "Cloud stripe",
    ]
    general_layout = dialog._tab_layouts["General"]
    assert _form_labels(general_layout) == [
        "Offline",
        "Theme",
        "Window geometry",
        "Window frame",
        "Observation info",
        "Visibility boost",
        "Display tone curve",
        "Cache history retention (hours)",
        "Overlay font size",
    ]
    dialog._overlay_sections["Sky"]._button.setChecked(False)
    assert dialog._overlay_sections["Sky"].is_expanded() is False
    assert "overlay_font_size" in dialog._widgets
    assert "overlay_font_size" not in dialog._overlay_section_by_key
    assert dialog._reset_button.text() == "Reset to Default Values"
    terrain_widget = dialog._widgets["terrain_horizon_opacity"]
    assert isinstance(terrain_widget, QDoubleSpinBox)
    assert terrain_widget.decimals() == 3
    assert terrain_widget.value() == 0.003
    ground_layout = dialog._overlay_layouts["Ground and Guides"]
    assert isinstance(ground_layout, QFormLayout)
    assert _form_labels(ground_layout) == [
        "Terrain horizon opacity",
        "Earth guide opacity",
        "Water surface opacity",
        "Night light opacity",
        "Road light opacity",
    ]
    cyclone_widget = dialog._widgets["tropical_cyclone_opacity"]
    assert isinstance(cyclone_widget, QDoubleSpinBox)
    assert 0.0 <= cyclone_widget.value() <= 1.0


def test_startup_dialog_location_mode_checkboxes_are_exclusive() -> None:
    dialog = StartupDialog()

    _req(dialog._location_place_radio).setChecked(True)

    assert _req(dialog._location_place_radio).isChecked() is True
    assert _req(dialog._location_city_radio).isChecked() is False
    assert dialog._widgets["city"].isEnabled() is False
    assert _req(dialog._city_auto_button).isEnabled() is False
    assert _req(dialog._city_search_button).isEnabled() is True

    _req(dialog._location_city_radio).setChecked(True)

    assert _req(dialog._location_city_radio).isChecked() is True
    assert _req(dialog._location_place_radio).isChecked() is False
    assert dialog._widgets["city"].isEnabled() is True
    assert _req(dialog._city_auto_button).isEnabled() is True
    assert _req(dialog._city_search_button).isEnabled() is False


def test_startup_dialog_view_center_az_buttons_set_cardinal_angles() -> None:
    dialog = StartupDialog()
    az_widget = dialog._widgets["view_center_az"]

    dialog._view_center_az_buttons["N"].click()
    assert az_widget.value() == 0.0

    dialog._view_center_az_buttons["E"].click()
    assert az_widget.value() == 90.0

    dialog._view_center_az_buttons["S"].click()
    assert az_widget.value() == 180.0

    dialog._view_center_az_buttons["W"].click()
    assert az_widget.value() == 270.0


def test_startup_dialog_time_source_radios_are_exclusive() -> None:
    dialog = StartupDialog()

    _req(dialog._time_relative_radio).setChecked(True)

    assert _req(dialog._time_current_radio).isChecked() is False
    assert _req(dialog._time_relative_radio).isChecked() is True
    assert _req(dialog._time_absolute_radio).isChecked() is False
    assert dialog._widgets["hours"].isEnabled() is True
    assert dialog._widgets["days"].isEnabled() is True
    assert dialog._widgets["datetime"].isEnabled() is False
    assert dialog._widgets["timezone"].isEnabled() is False

    _req(dialog._time_absolute_radio).setChecked(True)

    assert _req(dialog._time_current_radio).isChecked() is False
    assert _req(dialog._time_relative_radio).isChecked() is False
    assert _req(dialog._time_absolute_radio).isChecked() is True
    assert dialog._widgets["hours"].isEnabled() is False
    assert dialog._widgets["days"].isEnabled() is False
    assert dialog._widgets["datetime"].isEnabled() is True
    assert dialog._widgets["timezone"].isEnabled() is True

    _req(dialog._time_current_radio).setChecked(True)

    assert _req(dialog._time_current_radio).isChecked() is True
    assert _req(dialog._time_relative_radio).isChecked() is False
    assert _req(dialog._time_absolute_radio).isChecked() is False
    assert dialog._widgets["hours"].isEnabled() is False
    assert dialog._widgets["days"].isEnabled() is False
    assert dialog._widgets["datetime"].isEnabled() is False
    assert dialog._widgets["timezone"].isEnabled() is False


def test_startup_dialog_absolute_time_requires_datetime() -> None:
    dialog = StartupDialog()
    base_profile = {
        "window_geometry": "restore",
        "cloud_stripe": "cutout,16",
    }

    _req(dialog._time_absolute_radio).setChecked(True)
    with pytest.raises(ValueError, match="Date/time is required when Absolute time is selected"):
        dialog._validate_profile(
            {
                **base_profile,
                "timezone": "Asia/Tokyo",
            }
        )


def test_startup_dialog_relative_time_requires_shift() -> None:
    dialog = StartupDialog()
    base_profile = {
        "window_geometry": "restore",
        "cloud_stripe": "cutout,16",
    }

    _req(dialog._time_relative_radio).setChecked(True)
    with pytest.raises(ValueError, match="Relative time requires Hours or Days"):
        dialog._validate_profile(base_profile)


def test_startup_dialog_city_auto_button_fills_city(monkeypatch) -> None:
    services = SimpleNamespace(
        submit=lambda target, *args, **kwargs: target(*args, **kwargs)
    )

    calls: list[str] = []

    def fake_auto_resolver() -> ResolvedLocation:
        calls.append("called")
        return ResolvedLocation(
            display_name="JP/Matsue",
            lat=35.4723,
            lon=133.0505,
            tz="Asia/Tokyo",
            persistence_key="auto:35.472300,133.050500",
            observer_height_m=1.7,
            kind="auto",
            cc="JP",
        )

    dialog = StartupDialog(
        auto_location_resolver=fake_auto_resolver, services=services
    )
    _req(dialog._location_city_radio).setChecked(True)
    city_widget = dialog._widgets["city"]
    city_widget.setPlainText("Tokyo")

    _req(dialog._city_auto_button).click()

    assert calls == ["called"]
    assert city_widget.toPlainText() == "JP/Matsue"
    assert _req(dialog._city_auto_button).isEnabled() is True


def test_startup_dialog_place_search_uses_search_dialog_and_saves_selection(monkeypatch) -> None:
    recorded_calls: list[tuple[str, str | None, str]] = []

    def fake_search_place_candidates(
        query: str,
        *,
        countrycode: str | None = None,
        language: str = "en",
        limit: int = 5,
        user_agent: str = "",
    ) -> tuple[PlaceSearchCandidate, ...]:
        recorded_calls.append((query, countrycode, language))
        del limit, user_agent
        return (
            PlaceSearchCandidate(
                name="Matsue Station",
                display_name="Matsue Station, Matsue, Shimane, Japan",
                latitude_deg=35.4641778,
                longitude_deg=133.0628539,
                category="railway",
                type_name="station",
                importance=0.9,
            ),
        )

    class FakePlaceSearchDialog:
        next_query = "Matsue Station"
        next_countrycode = None
        next_language = "en"

        def __init__(
            self,
            place_search_callback,
            parent=None,
            *,
            initial_query: str = "",
            initial_countrycode: str = "",
            initial_language: str = "en",
            show_keep_view_center_checkbox: bool = True,
            **_kwargs,
        ) -> None:
            del parent, initial_query, initial_countrycode, initial_language, show_keep_view_center_checkbox
            self._place_search_callback = place_search_callback
            self._targets: list[SearchJumpTarget] = []

        def setWindowTitle(self, _title: str) -> None:
            pass

        def exec(self) -> int:
            self._targets = list(
                self._place_search_callback(
                    self.next_query,
                    self.next_countrycode,
                    self.next_language,
                )
            )
            return 1

        def selected_target(self) -> SearchJumpTarget | None:
            return self._targets[0] if self._targets else None

        def search_query(self) -> str:
            return self.next_query

        def search_countrycode(self) -> str | None:
            return self.next_countrycode

        def search_language(self) -> str:
            return self.next_language

    monkeypatch.setattr(startup_dialog_module, "PlaceSearchDialog", FakePlaceSearchDialog)
    monkeypatch.setattr(search_places_module, "search_place_candidates", fake_search_place_candidates)

    dialog = StartupDialog(
        profile={
            "window_geometry": "restore",
            "cloud_stripe": "cutout,16",
        }
    )
    _req(dialog._location_place_radio).setChecked(True)

    _req(dialog._city_search_button).click()

    assert recorded_calls == [("Matsue Station", None, "en")]
    assert dialog._widgets["city"].toPlainText() == "Matsue Station, Matsue, Shimane, Japan"
    profile = dialog.selected_profile()
    assert isinstance(profile["city"], dict)
    assert profile["city"]["resolver"] == "nominatim"
    assert profile["city"]["query"] == "Matsue Station"
    assert dialog._place_selected_payload is not None


def test_startup_dialog_preserves_tropical_cyclone_opacity_in_profile() -> None:
    dialog = StartupDialog(
        profile={
            "window_geometry": "restore",
            "cloud_stripe": "cutout,16",
            "tropical_cyclone_opacity": 0.27,
        }
    )

    cyclone_widget = dialog._widgets["tropical_cyclone_opacity"]
    assert isinstance(cyclone_widget, QDoubleSpinBox)
    assert cyclone_widget.value() == pytest.approx(0.27)

    profile = dialog.selected_profile()
    assert profile["tropical_cyclone_opacity"] == pytest.approx(0.27)


def test_startup_dialog_restores_geo_satellite_checkbox_from_profile() -> None:
    dialog = StartupDialog(
        profile={
            "window_geometry": "restore",
            "cloud_stripe": "cutout,16",
            "geo_satellite": True,
        }
    )

    geo_widget = dialog._widgets["geo_satellite"]
    assert isinstance(geo_widget, QCheckBox)
    assert geo_widget.isChecked() is True

    profile = dialog.selected_profile()
    assert profile["geo_satellite"] is True


def test_vertical_fov_profile_defaults_to_auto_and_accepts_degrees() -> None:
    dialog = StartupDialog()
    field = dialog._widgets["vertical_fov_deg"]
    assert field.text() == "auto"
    assert dialog.selected_profile()["vertical_fov_deg"] is None

    field.setText("60")
    profile = dialog.selected_profile()
    assert profile["vertical_fov_deg"] == 60.0
    dialog._validate_profile(profile)

    field.setText("100")
    with pytest.raises(ValueError, match="less than or equal to Edge FOV"):
        dialog._validate_profile(dialog.selected_profile())


def test_search_tab_restores_and_saves_place_query() -> None:
    from zstarview.cli.args import parse_args
    from zstarview.gui.viewer import _apply_gui_profile_to_args

    dialog = StartupDialog(profile={"search_place": "Tokyo Station", "search_place_countrycode": "jp", "search_place_lang": "ja"})
    assert dialog._search_mode.currentText() == "Place"
    assert dialog._search_query.text() == "Tokyo Station"
    assert dialog._search_place_countrycode.isEnabled()
    profile = dialog.selected_profile()
    dialog._validate_profile(profile)
    args = parse_args([])
    _apply_gui_profile_to_args(args, profile)
    assert (args.search, args.search_place, args.search_place_countrycode, args.search_place_lang) == (None, "Tokyo Station", "jp", "ja")
    dialog._search_mode.setCurrentText("Object")
    dialog._search_query.setText("Sirius")
    assert not dialog._search_place_countrycode.isEnabled()
    profile = dialog.selected_profile()
    assert profile["search"] == "Sirius"
    assert profile["search_place"] is None
    assert profile["search_place_lang"] is None
    dialog.reset_to_defaults()
    assert dialog._search_mode.currentText() == "None"
    assert not dialog._search_query.isEnabled()


def test_search_tab_requires_a_query_for_selected_mode() -> None:
    dialog = StartupDialog()
    dialog._search_mode.setCurrentText("Object")
    with pytest.raises(ValueError, match="search query"):
        dialog._validate_profile(dialog.selected_profile())


def test_explicit_cli_search_overrides_opposite_profile_search() -> None:
    from zstarview.cli.args import parse_args
    from zstarview.gui.viewer import _apply_gui_profile_to_args

    args = parse_args(["--search-object", "Sirius"])
    _apply_gui_profile_to_args(args, {"search_place": "Tokyo", "search_place_countrycode": "jp"})
    assert args.search == "Sirius"
    assert args.search_place is None
    args = parse_args(["--search-place", "Tokyo", "--search-place-lang", "ja"])
    _apply_gui_profile_to_args(args, {"search": "Sirius"})
    assert args.search is None
    assert args.search_place == "Tokyo"
    assert args.search_place_lang == "ja"
