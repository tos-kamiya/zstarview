from __future__ import annotations

import datetime as dt
import io
import threading
from collections.abc import Callable
from concurrent.futures import Future
from pathlib import Path
from types import SimpleNamespace
from typing import Any, TypeVar

import numpy as np
import pytest
from PIL import Image

from zstarview.geosatellite.cache import (
    raw_metadata_path,
    raw_png_path,
    read_raw_cache,
    write_raw_cache,
)
from zstarview.geosatellite.mask import (
    build_common_mask,
    build_palette_overlay_mask,
    fill_masked_regions,
)
from zstarview.geosatellite.pipeline import (
    is_within_europe_band,
    run_geo_satellite_pipeline,
)
from zstarview.geosatellite.projection import (
    project_gray_image_to_disc,
)
from zstarview.geosatellite.proxy import build_cloud_proxy
from zstarview.geosatellite.types import GeoSatelliteDownloadResult

_T = TypeVar("_T")


def _append_and_return(items: list[Any], item: object, result: _T) -> _T:
    items.append(item)
    return result


def test_is_within_europe_band() -> None:
    assert is_within_europe_band(51.5, -0.1)
    assert not is_within_europe_band(10.0, 0.0)
    assert not is_within_europe_band(51.5, 120.0)


def test_build_cloud_proxy_masks_logo_area() -> None:
    rgb = np.zeros((20, 20, 3), dtype=np.uint8)
    rgb[..., 0] = 180
    rgb[..., 1] = 175
    rgb[..., 2] = 170
    rgb[:4, :4] = (255, 255, 255)
    proxy = build_cloud_proxy(
        Image.fromarray(rgb, mode="RGB"),
        contrast_low=0.0,
        contrast_high=100.0,
    )
    proxy_arr = np.asarray(proxy, dtype=np.uint8)
    assert proxy.mode == "L"
    assert proxy_arr.shape == (20, 20)
    assert int(proxy_arr[0, 0]) == 0
    assert int(proxy_arr[10, 10]) > 0


def test_build_common_mask_keeps_gray_pixels() -> None:
    base = np.full((10, 10, 3), 120, dtype=np.uint8)
    base[0, 0] = (0, 0, 255)
    other = np.full((10, 10, 3), 125, dtype=np.uint8)
    other[0, 0] = (0, 255, 0)
    mask = build_common_mask([Image.fromarray(base, mode="RGB"), Image.fromarray(other, mode="RGB")])
    mask_arr = np.asarray(mask, dtype=np.uint8)
    assert mask.mode == "L"
    assert int(mask_arr[0, 0]) == 0
    assert int(mask_arr[5, 5]) == 255


def test_build_palette_overlay_mask_detects_lines_and_fixed_ui() -> None:
    # Build 4 synthetic frames with two moving sea/land/cloud palette colors,
    # a 1px static alpha-blended coastline, a top-left logo box on white,
    # a top border-connected white out-of-view strip, and a bottom-right dark bar.
    height, width = 60, 80
    sea = np.array([3, 53, 130], dtype=np.uint8)
    land = np.array([59, 126, 3], dtype=np.uint8)
    cloud = np.array([230, 230, 230], dtype=np.uint8)
    line_color = np.array([82.0, 82.0, 107.0], dtype=np.float32)

    frames: list[Image.Image] = []
    for idx in range(4):
        img = np.zeros((height, width, 3), dtype=np.uint8)
        img[:, :40] = sea
        img[:, 40:] = land
        # Moving cloud stripe so interior pixels vary across frames and enter the flat palette.
        cloud_y0 = 12 + idx * 8
        img[cloud_y0 : cloud_y0 + 10, 8:72] = cloud
        # Top border-connected out-of-view white strip.
        img[:3, :] = (255, 255, 255)
        # Top-left white box with static blue logo pixels.
        img[:6, :10] = (255, 255, 255)
        img[2:4, 2:7] = (20, 90, 170)
        # Bottom-right timestamp bar with varying width and white text.
        bar_x0 = 58 + (idx % 2) * 3
        img[55:, bar_x0:] = (1, 1, 1)
        img[57, bar_x0 + 2 : bar_x0 + 6] = (255, 255, 255)
        # Static 1px alpha-blended coastline at x=40 (even when cloud crosses it).
        img[8:52, 40] = np.rint(0.5 * img[8:52, 40].astype(np.float32) + 0.5 * line_color).astype(np.uint8)
        frames.append(Image.fromarray(img, mode="RGB"))

    mask = build_palette_overlay_mask(
        frames,
        min_palette_count=20,
        off_palette_ratio=0.70,
        timestamp_left_pad_px=4,
    )
    mask_arr = np.asarray(mask, dtype=np.uint8)
    assert mask.mode == "L"
    assert mask_arr.shape == (height, width)
    # Coastline masked even where cloud passed over it.
    assert np.all(mask_arr[8:52, 40] == 255)
    # Border-connected white band, top-left logo box, and padded bottom-right bar masked.
    assert int(mask_arr[0, 50]) == 255
    assert int(mask_arr[3, 4]) == 255
    assert int(mask_arr[57, 56]) == 255
    assert int(mask_arr[57, 62]) == 255
    # Open sea and interior land remain unmasked.
    assert int(mask_arr[30, 15]) == 0
    assert int(mask_arr[30, 60]) == 0


def test_fill_masked_regions_propagates_neighbors() -> None:
    image = np.array(
        [
            [10, 10, 10],
            [10, 0, 30],
            [40, 40, 40],
        ],
        dtype=np.float32,
    )
    mask = np.array(
        [
            [False, False, False],
            [False, True, False],
            [False, False, False],
        ],
        dtype=bool,
    )
    filled = fill_masked_regions(image, mask, radius=1, max_iterations=8)
    assert filled.shape == image.shape
    assert float(filled[1, 1]) > 0.0


def test_run_geo_satellite_pipeline_separates_mask_digest(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    from zstarview.geosatellite import cache as geo_cache

    cache_root = tmp_path / "geo-cache"
    monkeypatch.setattr(geo_cache, "GEOSATELLITE_CACHE_ROOT_DIR", str(cache_root))

    raw_image = Image.new("RGB", (64, 64), (128, 128, 128))
    raw_buffer = io.BytesIO()
    raw_image.save(raw_buffer, format="PNG")
    raw_png = raw_buffer.getvalue()

    mask_a = tmp_path / "mask-a.png"
    Image.new("L", (64, 64), 255).save(mask_a)
    mask_b = tmp_path / "mask-b.png"
    mask_img_b = np.zeros((64, 64), dtype=np.uint8)
    mask_img_b[16:48, 16:48] = 255
    Image.fromarray(mask_img_b, mode="L").save(mask_b)

    result_a = run_geo_satellite_pipeline(
        observer_lat=51.5,
        observer_lon=-0.1,
        alt=10.0,
        az=180.0,
        fov_deg=60.0,
        raw_png=raw_png,
        mask_path=mask_a,
        grid_npz=Path("src/zstarview/data/geosatellite/eqdc_lonlat.npz"),
    )
    result_b = run_geo_satellite_pipeline(
        observer_lat=51.5,
        observer_lon=-0.1,
        alt=10.0,
        az=180.0,
        fov_deg=60.0,
        raw_png=raw_png,
        mask_path=mask_b,
        grid_npz=Path("src/zstarview/data/geosatellite/eqdc_lonlat.npz"),
    )

    assert result_a.disc_gray.shape == result_b.disc_gray.shape
    assert result_a.altaz_grid.amount.shape == result_b.altaz_grid.amount.shape
    assert result_a.altaz_grid.missing_mask.shape == result_b.altaz_grid.missing_mask.shape
    assert result_a.intermediate.manifest is not None
    assert result_b.intermediate.manifest is not None
    assert result_a.intermediate.manifest["mask_digest"] != result_b.intermediate.manifest["mask_digest"]
    assert result_a.intermediate.proxy_path is None
    assert result_b.intermediate.proxy_path is None
    assert result_a.intermediate.inpainted_path is None
    assert result_b.intermediate.inpainted_path is None
    assert not (cache_root / "intermediate").exists()


def test_run_geo_satellite_pipeline_uses_raw_cache_hit(monkeypatch: pytest.MonkeyPatch, tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    from zstarview.geosatellite import cache as geo_cache
    from zstarview.geosatellite import pipeline as geo_pipeline

    cache_root = tmp_path / "geo-cache"
    monkeypatch.setattr(geo_cache, "GEOSATELLITE_CACHE_ROOT_DIR", str(cache_root))
    monkeypatch.setattr(
        geo_pipeline,
        "download_latest_image",
        lambda **_kwargs: (_ for _ in ()).throw(AssertionError("download should not run on cache hit")),
    )
    monkeypatch.setattr(
        geo_pipeline,
        "read_raw_cache",
        lambda **_kwargs: GeoSatelliteDownloadResult(
            fetched_at_utc=dt.datetime(2026, 5, 26, 9, 31, tzinfo=dt.timezone.utc),
            captured_at_utc=dt.datetime(2026, 5, 26, 9, 30, tzinfo=dt.timezone.utc),
            kind="infrared",
            source_url="cache",
            png_bytes=raw_png,
            content_type="image/png",
            cache_path=raw_png_path(),
            metadata_path=raw_metadata_path(),
        ),
    )
    monkeypatch.setattr(geo_pipeline, "build_proxy_image", lambda image, **_kwargs: Image.fromarray(np.full((64, 64), 128, dtype=np.uint8), mode="L"))
    monkeypatch.setattr(geo_pipeline, "build_inpainted_image", lambda proxy_image, mask_image, **_kwargs: proxy_image)
    monkeypatch.setattr(geo_pipeline, "project_gray_image_to_disc", lambda *_args, **_kwargs: np.zeros((8, 8), dtype=np.uint8))

    raw_image = Image.new("RGB", (64, 64), (128, 128, 128))
    raw_buffer = io.BytesIO()
    raw_image.save(raw_buffer, format="PNG")
    raw_png: bytes = raw_buffer.getvalue()

    with caplog.at_level("INFO", logger="zstarview.geosatellite.pipeline"):
        result = run_geo_satellite_pipeline(
            observer_lat=51.5,
            observer_lon=-0.1,
            alt=10.0,
            az=180.0,
            fov_deg=60.0,
            download_time_utc=dt.datetime(2026, 5, 26, 9, 30, tzinfo=dt.timezone.utc),
            grid_npz=Path("src/zstarview/data/geosatellite/eqdc_lonlat.npz"),
        )

    assert result.download.source_url == "cache"
    assert "Geo-sat raw cache hit: infrared 20260526T0930Z" in caplog.text
    assert result.download.captured_at_utc == dt.datetime(2026, 5, 26, 9, 30, tzinfo=dt.timezone.utc)


def test_run_geo_satellite_pipeline_uses_available_latest_time(monkeypatch: pytest.MonkeyPatch, tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    from zstarview.geosatellite import cache as geo_cache
    from zstarview.geosatellite import pipeline as geo_pipeline

    cache_root = tmp_path / "geo-cache"
    monkeypatch.setattr(geo_cache, "GEOSATELLITE_CACHE_ROOT_DIR", str(cache_root))
    monkeypatch.setattr(geo_pipeline, "read_latest_available_cache", lambda **_kwargs: None)
    monkeypatch.setattr(
        geo_pipeline,
        "fetch_latest_available_image_time",
        lambda **_kwargs: (
            dt.datetime(2026, 5, 26, 13, 15, tzinfo=dt.timezone.utc),
            42,
            "https://api.met.no/weatherapi/geosatellite/1.4/available.json",
        ),
    )
    written_slots: list[str] = []
    monkeypatch.setattr(
        geo_pipeline,
        "write_latest_available_cache",
        lambda **kwargs: _append_and_return(
            written_slots,
            kwargs["available_time_utc"].isoformat(),
            cache_root / "latest.json",
        ),
    )
    monkeypatch.setattr(
        geo_pipeline,
        "download_latest_image",
        lambda **_kwargs: (_ for _ in ()).throw(AssertionError("download should not run when available time is cached")),
    )
    monkeypatch.setattr(
        geo_pipeline,
        "read_raw_cache",
        lambda **kwargs: GeoSatelliteDownloadResult(
            fetched_at_utc=dt.datetime(2026, 5, 26, 13, 16, tzinfo=dt.timezone.utc),
            captured_at_utc=kwargs["image_time_utc"],
            kind="infrared",
            source_url="cache",
            png_bytes=raw_png,
            content_type="image/png",
            cache_path=raw_png_path(),
            metadata_path=raw_metadata_path(),
        ),
    )
    monkeypatch.setattr(geo_pipeline, "build_proxy_image", lambda image, **_kwargs: Image.fromarray(np.full((64, 64), 128, dtype=np.uint8), mode="L"))
    monkeypatch.setattr(geo_pipeline, "build_inpainted_image", lambda proxy_image, mask_image, **_kwargs: proxy_image)
    monkeypatch.setattr(geo_pipeline, "project_gray_image_to_disc", lambda *_args, **_kwargs: np.zeros((8, 8), dtype=np.uint8))

    raw_image = Image.new("RGB", (64, 64), (128, 128, 128))
    raw_buffer = io.BytesIO()
    raw_image.save(raw_buffer, format="PNG")
    raw_png: bytes = raw_buffer.getvalue()

    with caplog.at_level("INFO", logger="zstarview.geosatellite.pipeline"):
        result = run_geo_satellite_pipeline(
            observer_lat=51.5,
            observer_lon=-0.1,
            alt=10.0,
            az=180.0,
            fov_deg=60.0,
            grid_npz=Path("src/zstarview/data/geosatellite/eqdc_lonlat.npz"),
        )

    assert result.download.captured_at_utc == dt.datetime(2026, 5, 26, 13, 15, tzinfo=dt.timezone.utc)
    assert written_slots == [dt.datetime(2026, 5, 26, 13, 15, tzinfo=dt.timezone.utc).isoformat()]
    assert "Geo-sat raw cache hit: infrared 20260526T1315Z" in caplog.text


def test_raw_cache_uses_fixed_latest_files(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    from zstarview.geosatellite import cache as geo_cache

    cache_root = tmp_path / "geo-cache"
    monkeypatch.setattr(geo_cache, "GEOSATELLITE_CACHE_ROOT_DIR", str(cache_root))

    stamp = dt.datetime(2026, 5, 26, 9, 30, tzinfo=dt.timezone.utc)
    raw_image = Image.new("RGB", (64, 64), (128, 128, 128))
    raw_buffer = io.BytesIO()
    raw_image.save(raw_buffer, format="PNG")
    raw_png = raw_buffer.getvalue()
    result = GeoSatelliteDownloadResult(
        fetched_at_utc=dt.datetime(2026, 5, 26, 9, 31, tzinfo=dt.timezone.utc),
        captured_at_utc=stamp,
        kind="infrared",
        source_url="cache",
        png_bytes=raw_png,
        content_type="image/png",
    )

    png_path, metadata_path = write_raw_cache(result)
    cached = read_raw_cache(image_time_utc=stamp, kind="infrared")

    assert png_path == raw_png_path()
    assert metadata_path == raw_metadata_path()
    assert png_path.name == "latest.png"
    assert metadata_path.name == "latest.json"
    assert cached is not None
    assert cached.captured_at_utc == stamp
    assert cached.fetched_at_utc == dt.datetime(2026, 5, 26, 9, 31, tzinfo=dt.timezone.utc)


def test_project_gray_image_to_disc_reuses_cached_projection(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    from zstarview.geosatellite import cache as geo_cache
    from zstarview.geosatellite import projection as geo_projection

    cache_root = tmp_path / "geo-cache"
    monkeypatch.setattr(geo_cache, "GEOSATELLITE_CACHE_ROOT_DIR", str(cache_root))

    source = np.arange(9, dtype=np.uint8).reshape(3, 3)
    x_src = np.array([[0.0, 1.0], [0.0, 1.0]], dtype=np.float32)
    y_src = np.array([[0.0, 0.0], [1.0, 1.0]], dtype=np.float32)
    valid = np.ones((2, 2), dtype=bool)
    calls = {"count": 0}

    def fake_build_projection_sample(*_args, **_kwargs):
        calls["count"] += 1
        return x_src, y_src, valid

    monkeypatch.setattr(geo_projection, "_build_projection_sample", fake_build_projection_sample)

    first = project_gray_image_to_disc(
        source,
        observer_lat=51.5,
        observer_lon=-0.1,
        alt=10.0,
        az=180.0,
        fov_deg=60.0,
        grid_npz=Path("src/zstarview/data/geosatellite/eqdc_lonlat.npz"),
        cloud_height_km=5.0,
        radius_px=1,
    )
    second = project_gray_image_to_disc(
        source,
        observer_lat=51.5,
        observer_lon=-0.1,
        alt=10.0,
        az=180.0,
        fov_deg=60.0,
        grid_npz=Path("src/zstarview/data/geosatellite/eqdc_lonlat.npz"),
        cloud_height_km=5.0,
        radius_px=1,
    )

    assert calls["count"] == 1
    assert np.array_equal(first, second)
    assert (cache_root / "projection" / "latest.npz").exists()
    assert (cache_root / "projection" / "latest.json").exists()


@pytest.mark.parametrize("pause_during_fetch", [False, True])
def test_geosatellite_controller_emits_progress_and_result(
    monkeypatch: pytest.MonkeyPatch, pause_during_fetch: bool
) -> None:
    from zstarview.gui import geosatellite_controller as geo_ctl

    def fake_submit_gui_work(
        target: Callable[..., object], /, *args: object, **kwargs: object
    ) -> Future[None]:
        target(*args, **kwargs)
        future: Future[None] = Future()
        future.set_result(None)
        return future

    services = SimpleNamespace(
        submit=fake_submit_gui_work,
        native_work_lock=threading.Lock(),
    )
    controller = geo_ctl.GeoSatelliteController(services=services)
    events: list[tuple[str, dict[str, object]]] = []
    controller.geo_started.connect(lambda payload: events.append(("started", payload)))
    controller.geo_source_ready.connect(lambda payload: events.append(("source", payload)))
    controller.geo_ready.connect(lambda payload: events.append(("ready", payload)))
    controller.geo_failed.connect(lambda payload: events.append(("failed", payload)))

    def fake_fetch(**_kwargs):
        assert not services.native_work_lock.locked()
        if pause_during_fetch:
            controller.set_projection_paused(True)
        return SimpleNamespace(
            captured_at_utc=dt.datetime(2026, 5, 26, 9, 30, tzinfo=dt.timezone.utc),
            fetched_at_utc=dt.datetime(2026, 5, 26, 9, 31, tzinfo=dt.timezone.utc),
            kind="infrared",
        )

    def fake_projection(download, **_kwargs):
        assert services.native_work_lock.locked()
        assert [name for name, _payload in events] == ["started", "source"]
        return SimpleNamespace(
            download=download,
            intermediate=SimpleNamespace(raw_digest="ab" * 32),
            disc_gray=np.array([[1, 2], [3, 4]], dtype=np.uint8),
            altaz_grid=SimpleNamespace(tag="grid"),
            voxel_source=SimpleNamespace(
                valid_mask=np.array([[True, True], [True, False]])
            ),
        )

    monkeypatch.setattr(geo_ctl, "fetch_geo_satellite_source", fake_fetch)
    monkeypatch.setattr(geo_ctl, "project_geo_satellite_source", fake_projection)
    monkeypatch.setattr(
        geo_ctl,
        "render_cloud_voxel_image",
        lambda *_args, **_kwargs: np.zeros((2, 2, 4), dtype=np.uint8),
    )

    started = controller.update(
        observer_lat=51.5,
        observer_lon=-0.1,
        alt=10.0,
        az=180.0,
        fov_deg=60.0,
        render_generation=7,
        reason="manual",
    )

    assert started is True
    if pause_during_fetch:
        assert [name for name, _payload in events] == ["started", "source"]
        assert not controller.has_in_flight_update()
        controller.set_projection_paused(False)
        controller.set_projection_paused(False)

    assert [name for name, _payload in events] == ["started", "source", "ready"]
    assert events[0][1]["banner"] == "Geo-sat + Downloading"
    assert events[1][1]["banner"] == "Geo-sat + Projecting"
    ready_payload = events[2][1]
    assert ready_payload["render_generation"] == 7
    assert ready_payload["meta"].satellite == "Geo-sat"
    assert ready_payload["image"].shape == (2, 2, 4)
    assert ready_payload["coverage_ratio"] == pytest.approx(0.75)
    assert ready_payload["altaz_grid"].tag == "grid"
    assert ready_payload["captured_at_utc"] == dt.datetime(
        2026, 5, 26, 9, 30, tzinfo=dt.timezone.utc
    )
    assert ready_payload["fetched_at_utc"] == dt.datetime(
        2026, 5, 26, 9, 31, tzinfo=dt.timezone.utc
    )


def _reuse_controller(monkeypatch: pytest.MonkeyPatch):
    """Controller whose worker queue runs only when the test drains it."""
    from zstarview.gui import geosatellite_controller as geo_ctl

    queued: list[Callable[[], object]] = []

    def submit(target: Callable[..., object], /, *args: object) -> Future[None]:
        queued.append(lambda: target(*args))
        return Future()

    services = SimpleNamespace(submit=submit, native_work_lock=threading.Lock())
    controller = geo_ctl.GeoSatelliteController(services=services)
    events: list[str] = []
    fetches: list[bool] = []
    controller.geo_started.connect(lambda _payload: events.append("started"))
    controller.geo_source_ready.connect(lambda _payload: events.append("source"))
    controller.geo_ready.connect(lambda _payload: events.append("ready"))
    controller.geo_failed.connect(lambda _payload: events.append("failed"))

    def fake_fetch(*, historical: bool, **_kwargs: object) -> object:
        fetches.append(historical)
        return SimpleNamespace(
            captured_at_utc=dt.datetime(2026, 5, 26, 9, 30, tzinfo=dt.timezone.utc),
            fetched_at_utc=dt.datetime(2026, 5, 26, 9, 31, tzinfo=dt.timezone.utc),
            kind="infrared",
        )

    def fake_projection(download: object, **_kwargs: object) -> object:
        return SimpleNamespace(
            download=download,
            altaz_grid=None,
            voxel_source=SimpleNamespace(valid_mask=np.array([True])),
        )

    monkeypatch.setattr(geo_ctl, "fetch_geo_satellite_source", fake_fetch)
    monkeypatch.setattr(geo_ctl, "project_geo_satellite_source", fake_projection)
    monkeypatch.setattr(
        geo_ctl,
        "render_cloud_voxel_image",
        lambda *_args, **_kwargs: np.zeros((1, 1, 4), dtype=np.uint8),
    )

    def request(*, reuse_source: bool, target: dt.datetime | None = None) -> bool:
        return controller.update(
            observer_lat=51.5,
            observer_lon=-0.1,
            alt=10.0,
            az=180.0,
            fov_deg=60.0,
            target_time_utc=target,
            reuse_source=reuse_source,
        )

    def drain() -> None:
        while queued:
            queued.pop(0)()

    return request, drain, events, fetches


def test_geosatellite_reprojection_reuses_published_source(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    request, drain, events, fetches = _reuse_controller(monkeypatch)

    request(reuse_source=False)
    drain()
    request(reuse_source=True)
    drain()

    assert fetches == [False]
    assert events == ["started", "source", "ready", "ready"]


def test_geosatellite_refresh_and_mode_change_fetch_again(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    request, drain, events, fetches = _reuse_controller(monkeypatch)
    past = dt.datetime.now(dt.timezone.utc) - dt.timedelta(hours=1)

    request(reuse_source=False)
    drain()
    request(reuse_source=False)
    drain()
    request(reuse_source=True, target=past)
    drain()

    assert fetches == [False, False, True]
    assert events.count("source") == 3


def test_geosatellite_queued_reprojection_uses_source_fetched_meanwhile(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    request, drain, events, fetches = _reuse_controller(monkeypatch)

    request(reuse_source=False)
    request(reuse_source=True)  # queued while the fetch is running
    drain()

    assert fetches == [False]
    # The superseded fetch still publishes its source for the queued request;
    # its own projection is dropped as stale.
    assert events == ["started", "source", "ready"]
