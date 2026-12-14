# タイムラプス・プレビュー リファクタリング・最適化 引き継ぎ書

最終更新: 2026-12-15
対象バージョン: `2.7.0` 以降（リファクタリング 3 件完了済み：`cb79103d` 時点）

## 現状サマリ

`F` キー長押しによる 500 倍速タイムラプス・プレビュー（透明残像バッファ方式、半減期 8.0 秒、`vmag <= 6.0` 上限）の初回リリース（`2.7.0`）後、既存レンダラ・予算ガード・入力判定の**リファクタリング 3 件はすべて完了済み**。

残る次ステップとして、**大画面ウィンドウ（1080p〜4K）でのさらなる軽量化**に向けた最適化候補を以下にまとめる。

---

## 最適化候補（大画面での効果が高い順）

### 1. 恒星スタイル情報のセッション内 1 回前計算（効果大・実装軽）
- **現状**：`TimelapseTrailBuffer._stamp_motion_segments()` と `draw_timelapse_star_bodies()` が、毎フレーム視野内の約 2,200 星に対して `_star_rgb_to_qcolor()`・量子化キー生成・`QColor` 生成・太さ帯判定を Python ループで繰り返している（`src/zstarview/render/timelapse_preview.py`）。
- **改善案**：恒星ごとの `size_px`・色（`QColor`）・量子化 RGBA キー・太さ帯・ひし形サイズ係数はタイムラプスセッション中に変化しないため、`TimelapseRenderState`（または `TimelapsePreviewSession` 起動時）に 1 回だけ前計算してキャッシュする。

### 2. 残像バッファ（`TimelapseTrailBuffer`）の解像度上限キャップ（大画面・4K で効果絶大・実装軽）
- **現状**：残像バッファ `QImage` をウィンドウの実解像度そのまま（例：1920×1080 で約 8.3 MB）で確保し、0.20 秒ごとに全画素 LUT 減衰（`arr[:] = lut[arr]`）を走らせている（1080p で約 15 ms、4K だと約 60 ms 規模）。
- **改善案**：`TimelapsePreviewConfig` に残像バッファ長辺上限（例：`trail_buffer_max_dim_px = 1024` または `1280`）を導入し、上限超過時はスケール済みジオメトリで残像バッファへ焼き込み・減衰させ、画面合成時に `SmoothPixmapTransform` で拡大描画する。減衰コスト・メモリとも 1/4 以下になる。

### 3. 1 フレーム内の恒星投影（3 回 → 1 回）の共有（効果中・実装軽）
- **現状**：1 フレームの中で同じ `current_stars`（最大約 4,560 星）を以下の 3 箇所で個別に再投影している：
  1. `TimelapseTrailBuffer._stamp_motion_segments()`（前回分＋今回分）
  2. `draw_timelapse_star_bodies()`（今回分）
  3. `render_stars.draw_bright_star_underlay()`（`vmag <= 4.0` の今回分）
- **改善案**：
  - `TimelapseTrailBuffer` は前回焼き込み時の画面座標 `(prev_px, prev_py, prev_in_fov)` を保持する（残像バッファ解像度と同一座標系）。
  - 今フレームの投影 `(cur_px, cur_py, cur_in_fov)` を 1 回だけ計算し、`TimelapseTrailBuffer`、`draw_timelapse_star_bodies()`、`draw_bright_star_underlay(screen_positions=...)`（既存引数対応済み）の間で使い回す。

### 4. `F` 押下初回フレームの地上前景キャッシュ引き継ぎ（立ち上がり体感改善・実装軽）
- **現状**：`F` キーを押した最初の 1 フレーム目で `TimelapseGroundForegroundCache` が空から地上前景（地形・水面・建物・道路光）を描き直す。
- **改善案**：通常表示側がすでに有効な `_terrain_foreground_cache_image` を持っており、かつ降水レイヤーが無効（`precipitation_opacity <= 0`）であれば、`t_start` 時点の初期画像としてそのまま引き継ぐ。建物・道路が多い都心部でも押下直後の引っかかりを抑えられる。

### 5. `time_of_day_marker` の色計算キャッシュ（小改善）
- **現状**：`render_timelapse_scene_into_painter()` 内で毎フレーム `sky_color_near_solar_horizon()` を呼んでいる。
- **改善案**：太陽高度・方位がしきい値（例：`sky_disc_sun_alt_step_deg`）未満しか動いていない間は直前の RGBA 色を再利用する。

---

## リファクタリング候補（完了済み）

- [x] **1. 既存レンダラとの共通化・プライベート依存解消**（`3fcd228e`）
  - `project_altaz_arrays_to_screen()` を `src/zstarview/render/geometry.py` へ移動（`render/timelapse_preview.py` からも再公開）。
  - `src/zstarview/render/stars.py` に公開 API `compute_star_style_arrays()` および `STAR_OUTLINE_DIAMOND_SCALE` / `STAR_DIAMOND_OVERLAY_SCALE` / `STAR_OUTLINE_DIAMOND_GAIN` / `STAR_DIAMOND_OVERLAY_GAIN` を追加。
  - `src/zstarview/render/molecular_cloud_overlay.py` に公開 API `load_diffuse_sky_asset()` / `sample_diffuse_sky_rgb_from_matrix()` / `apply_diffuse_sky_tone_mapping()` を追加。
  - `src/zstarview/render/timelapse_preview.py` を上記公開ヘルパー経由へ切り替え（約 100 行削減）。
- [x] **2. 適応フォールバック（予算監視）の共通化**（`3ac439df`）
  - `src/zstarview/render/timelapse_preview.py` に `_AdaptiveBudgetGuard` を抽出し、`TimelapseSkyDiscCache` と `TimelapseGroundForegroundCache` の時間計測＋連続超過判定を統合。
- [x] **3. `F` キー入力判定の一本化**（`cb79103d`）
  - `src/zstarview/gui/window_input.py` に `_handle_timelapse_key_event()` を抽出し、`eventFilter()`・`_handle_client_key_press()`・`_handle_client_key_release()` の重複を解消。`eventFilter()` の単体テストも追加。

---

## 推奨する着手順（残タスク）

1. **最適化 1〜3**（前計算・残像バッファ解像度キャップ・投影共有）をまとめて実装し、1920×1080 および 3840×2160（4K 相当）でオフスクリーン実測ベンチマークを取る。
2. **最適化 4〜5**（初回地上前景引き継ぎ、`time_of_day_marker` キャッシュ）を追加する。
3. 既存の設計・パラメータ方針（マジックナンバーを避け `TimelapsePreviewConfig` に集約する方針）を維持し、全テスト・`mypy`・`ruff` で検証する。
