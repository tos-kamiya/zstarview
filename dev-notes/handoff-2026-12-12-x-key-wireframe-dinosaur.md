# X キーによるワイヤーフレーム恐竜ワンショット演出の引き継ぎ

作成日: 2026-12-12。状態: 仕様確定・詳細設計完了（未実装）。
この資料作成時点でアプリケーションの実装コードは変更していない。

## 目的

クリスマス向けのちょっとしたジョーク機能（イースターエッグ）として、GUI で `X` キーを押すと白いワイヤーフレームの恐竜が現れて歩きながら建物を破壊していき、去った後に街が元へ戻るワンショット演出を追加する。

既存の `Inverted City` モードと同様に GUI 専用の一時的な演出にとどめ、通常機能・設定保存・画像エクスポート・建物キャッシュには一切影響させない。

---

## 確定仕様

### 1. トリガー・ライフサイクル
- **起動キー**: GUI で `X`（修飾キーなし単押し、オートリピート無視）。
  - 補足: 当初検討した `D` は DSO トグル（`window_actions.py:140`）、`K` は Diffuse sky トグル（`window_actions.py:157`）で既に使用中のため、完全未使用キーの中から `X` を採用した。
  - 起動スプラッシュ表示中、入力ブロック中、ポップアップメニュー表示中は無効。
- **演出中の再押下**: 歩行中・余韻中を問わず `X` を再度押すと即座に中断し、恐竜および崩壊状態をクリアして建物を即時元に戻す。
- **自動終了・即時復帰**:
  - 恐竜が画面外（経路終端）へ完全に抜け切った後、**約 3 秒の余韻**を置く（その間に進行中の建物崩壊アニメーションがあればそのまま継続する）。
  - 余韻終了と同時に、破壊された建物を**即時リセット**して元の表示へ戻す。
- **HUD / ステータス表示**: テキストやバナーは表示しない（無言で現れ、無言で去る）。

### 2. 恐竜の表現とランダム移動ルート
- **外観**:
  - 都市アウトラインと同系統の**白いワイヤーフレームのみ**（`(230, 237, 244)` 系、装飾・着色なし）。
  - 外部 3D モデルは使わず、コード内定義のローポリ 3D 線分モデル（頭・開閉する顎・首・胴体・尻尾・左右の脚・小さな前脚）で構成する。
- **サイズ**:
  - 周囲の建物サイズによらず、**恐竜の物理サイズは常に一定**とする（体高 58 m 固定）。
- **ランダムルート（ローカル 3D ENU 平面上の直線歩行）**:
  - 発動のたびに乱数で次を決定する:
    - 左右の進行方向（左→右 / 右→左）
    - 進行角度（真横だけでなく斜め接近・斜め離脱を含む角度変化）
    - 最接近距離および通過点（発動時の視線方位 `view_az ± 15°` 以内を最接近距離 180〜320 m 程度で必ず通過するよう制約）
  - 物理サイズ一定のまま斜めに歩くことで自然な遠近感を持たせる。
  - 足元は地表レベル（`up = -observer_height_m`）に合わせ、既存の `(Alt, Az)` → スクリーン投影を使う。
  - 視線方向は自動で変更しない。
  - 歩行所要時間は約 20〜26 秒程度とする。
- **アニメーション・省電力**:
  - 20 fps（50 ms 間隔）程度の `QTimer` で歩行サイクル・顎・尻尾を更新する。
  - ウィンドウ非表示・最小化中、視線操作中、リサイズ中はタイマーの進行を一時停止する（2.4.1 の省電力・簡易描画方針と整合）。

### 3. 建物破壊の挙動
- **対象と確実な破壊判定**:
  - 表示中の `UrbanOutlinePolyline` を `building_id` 単位（ID がない場合はポリライン単位）でまとめる。
  - **建物の方が恐竜より大きくても確実に破壊する**ため、建物の高さや細かな距離差、および `source`（`base` / `skyscraper` / `nearby_wall`）では除外しない。
  - 恐竜の 3D 位置から得られる方位角の掃引区間（前フレーム方位 → 現フレーム方位）が建物の代表方位を通過したタイミングで崩壊を開始する。
  - 建物がない場所（`-u 0`、海上、山頂、読み込み前など）では、恐竜だけがランダムルートで地平線を横断して去る。
- **高さに応じた崩壊アニメーション**:
  - 低い建物が速すぎず・高層ビルがミニチュアに見えないよう、建物の高さ `height_m` に応じて崩壊時間を可変にする。
  - `duration_s = clamp(0.8 + 0.35 * sqrt(max(height_m, 0.0)), 1.5, 6.5)`
    - 10 m ≒ 1.9 秒、40 m ≒ 3.0 秒、100 m ≒ 4.3 秒、200 m ≒ 5.7 秒、300 m 以上 = 6.5 秒。
  - 序盤ゆっくり・後半加速のイージングで頂点高度（`alt_deg`）を地表方向へ沈み込ませ、わずかな横揺れを加えつつ不透明度を 0 にして消滅させる。
  - 破片パーティクル・瓦礫残し・画面揺れ・再生フェードは入れない。

### 4. 非スコープ・ドキュメント方針
- **非スコープ**:
  - メニュー項目・CLI オプションは追加しない。
  - 設定ファイル・起動プロファイルには保存しない。
  - `zstarview-export-image` / `zstarview-export-replay` には影響させない。
  - Overture Maps / PLATEAU の派生キャッシュ・共有シーンデータは変更しない。
- **ドキュメント更新先**:
  - `README.md`: `* **X**: Reserved for future extensions`
  - `README_ja-JP.md`: `* **X**: 将来的な機能拡張のためにリザーブされています`
  - `docs/specification.md`: `X` キーが将来的な機能拡張のためにリザーブされている旨のみ記載
  - `docs/design.md` および `dev-notes/session-YYYY-MM-DD.md`: 内部設計・アルゴリズム・決定経緯を記載

---

## 詳細設計

### 1. モジュール構成（純ロジックと Qt 描画の分離）

テスト容易性（`AGENTS.md` の PySide6 非依存ユニットテスト方針）と既存モジュール配置に合わせ、責務を 2 ファイルへ分離する。

1. `src/zstarview/gui/dinosaur_mode.py`（**PySide6 非依存**、`math` / `random` / `dataclasses` のみ）
   - 状態機械（`DinosaurEasterEggSession`）
   - ランダム直線ルート生成（`DinosaurRoute`, `build_random_dinosaur_route`）
   - ローポリ 3D ワイヤーフレーム恐竜の骨格・線分生成（`build_dinosaur_wireframe_segments`）
   - 建物グルーピング、方位角掃引による接触判定、高さ比例崩壊カーブ（`BuildingDestructionGroup`, `CollapsingBuildingState`, `collapse_duration_seconds`）
   - 残存建物リストの生成（`intact_outlines` + `intact_revision`）
2. `src/zstarview/render/dinosaur.py`（**Qt 描画専用**）
   - 3D 恐竜線分の `(Alt, Az)` → スクリーン投影・白線描画（`draw_wireframe_dinosaur`）
   - 崩壊中建物の屋根・壁ポリライン沈下＋横揺れ＋フェード描画（`draw_collapsing_buildings`）
   - `Inverted City` 用の高度反転（`render.terrain._urban_outline_display_altitude` と同一規則 `alt -> -abs(alt)`）を共通適用

### 2. 座標系とランダムルート生成数式

#### ローカル 3D ENU 座標系
- 原点: 観測者の水平位置 `(E=0, N=0)`、高さ基準は観測者アイレベル `U=0`（地表レベルは `U_ground = -observer_height_m`）。
- 任意の 3D 点 `(e, n, u)` から地平座標 `(alt_deg, az_deg)` への変換:
  - `horiz = math.hypot(e, n)`
  - `alt_deg = math.degrees(math.atan2(u, max(horiz, 1e-3)))`
  - `az_deg = math.degrees(math.atan2(e, n)) % 360.0`（`0°=N, 90°=E` で `zstarview` 全体と一致）

#### ルートパラメータ（シード注入可能な `random.Random` で決定）
- `direction_sign`: `rng.choice((-1, +1))`（`+1`: 左→右 / `az` 増加方向、`-1`: 右→左 / `az` 減少方向）
- `pass_az_deg`: `(view_az_deg + rng.uniform(-15.0, 15.0)) % 360.0`
- `closest_dist_m`: `rng.uniform(180.0, 320.0)`
- `heading_skew_deg`: `rng.uniform(-32.0, 32.0)`（接線からの斜め角度。`0°` が真横、±32° で斜め接近・離脱）
- `walk_duration_s`: `rng.uniform(20.0, 26.0)`
- `afterglow_duration_s`: `3.0`（固定）

#### 開始点・終了点の決定と安全制約
- 基準通過点:
  - 動径単位ベクトル $\hat{r} = (\sin\psi, \cos\psi)$（$\psi = \text{pass\_az\_deg}$）
  - 右向き接線単位ベクトル $\hat{t} = (\cos\psi, -\sin\psi)$
  - 基準点 $P_0 = d \cdot \hat{r}$（$d = \text{closest\_dist\_m}$）
- 進行方向単位ベクトル:
  - $\hat{v} = \text{direction\_sign} \cdot (\cos\alpha \cdot \hat{t} + \sin\alpha \cdot \hat{r})$（$\alpha = \text{heading\_skew\_deg}$）
- 経路長（`P_0` から前後の距離 $s_{\text{before}}, s_{\text{after}}$）:
  - 発動時の水平半視野 `exit_half_az_deg = min(80.0, max(55.0, edge_fov_deg * 0.65))` を目標方位差とし、`P(s) = P_0 + s * v_hat` 上で `abs(angular_diff(az(P(s)), pass_az_deg)) >= exit_half_az_deg` となる最小の $|s|$ を前後それぞれ探索する（下限 260 m、上限 850 m）。
  - 安全ガード: 経路上（$s \in [-s_{\text{before}}, s_{\text{after}}]$）での観測者からの最小距離は `d * cos(alpha)`（端点側でさらに近づく場合もあるため最小距離を検証）とし、最小距離が `100.0 m` 未満になる場合は `heading_skew_deg` を縮小して再計算し、観測者の頭上を踏み抜いて画面が線だらけになる事故を防ぐ。
- 時刻進捗 $u = \operatorname{clamp}(t / T_{\text{walk}}, 0, 1)$ での恐竜位置:
  - `pos_en(u) = start_en + (end_en - start_en) * u`
  - 恐竜の前向き単位ベクトルは常に $\hat{v}$。

### 3. ローポリ 3D ワイヤーフレーム恐竜モデル

- **固定物理サイズ**:
  - 体高 `DINO_HEIGHT_M = 58.0`（地面 `Z=0` から頭頂までの標準高さ）
  - 全長約 `115.0 m`、胴幅約 `18.0 m`、1 歩ストライド長 `STRIDE_LENGTH_M = 42.0`
- **モデルローカル座標系**:
  - 原点 = 両脚中央の接地点（`Z=0`）、`+X` = 前方、`+Y` = 左側面、`+Z` = 上方。
  - ローカル点 `(lx, ly, lz)` から世界 ENU 座標への変換:
    - 前向きベクトル `fx, fn = v_hat`、左向きベクトル `lx_e, lx_n = (-fn, fx)`（確認: 東向き `(1,0)` のとき左向きは北 `(0,1)`、右手系 ENU と一致）
    - `e = pos_e + lx * fx + ly * (-fn)`
    - `n = pos_n + lx * fn + ly * fx`
    - `u = ground_u + lz`
- **パーツ構成（合計約 95〜110 本の 3D 線分）**:
  - **胴体（Torso）**: 腰〜胸にかけて前傾するテーパー四角柱（16 辺）＋背中のシルエット稜線（控えめな背びれ線 6〜8 辺）
  - **首（Neck）**: 胸前端から斜め上前へ伸びるテーパー四角柱（8 辺）
  - **頭部・上顎（Head）**: T-Rex らしい角張った大きめの頭蓋＋鼻先テーパー四角柱（14 辺）
  - **下顎（Jaw）**: 顎関節を軸に歩行位相に連動して `5°〜22°` で開閉するフレーム（6 辺）
  - **尻尾（Tail）**: 4 節の細長テーパー四角柱（20 辺）。歩行位相 $\phi$ に従い、節 $k$ が $Y$ 方向に $A_k \sin(\phi - 0.65 k)$ でうねる
  - **左右の後ろ脚（Legs）**: 大腿・下腿・足先（3 本指または足甲フレーム）の 2 関節構造（片脚約 14 辺 × 2）。左右逆位相（$\phi$ と $\phi + \pi$）で、接地相は足先が `Z=0` を保ち、遊脚相は持ち上がって前方へ振り出す
  - **左右の前脚（Arms）**: 胸下から小さく突き出た 2 節＋爪（片腕 3 辺 × 2）
- **歩行バウンス**:
  - 歩行位相 $\phi = 2\pi \cdot (\text{walked\_distance\_m} / \text{STRIDE\_LENGTH\_M})$ に対し、胴体・首・頭・尾・腕に `bounce_z = 2.4 * abs(sin(phi))` の上下動とわずかなピッチ揺れを与える。
- **描画スタイル**:
  - 線色: `URBAN_OUTLINE_LAYER_LINE_COLOR = (230, 237, 244)`、不透明度 `0.85`（背景・建物に対して明瞭に視認できつつ白ワイヤーフレームの世界観を統一）。
  - 線幅: 距離に応じたコスメティック幅 `clamp(1.1 + 180.0 / max(dist_m, 100.0), 1.0, 2.4)` px。
  - 各線分は両端が視野内（`is_in_fov(..., fov_deg=min(175.0, content_fov_deg + 10.0))`）のものを `altaz_to_normalized_xy` → `normalized_to_screen_xy` で投影して `QPainter.drawLine` で描く。

### 4. 建物グルーピング・接触判定・崩壊アルゴリズム

#### グルーピング
- `urban_outlines: list[UrbanOutlinePolyline]` の各要素を以下でグルーピング:
  - `key = f"id:{entry.building_id}"`（`entry.building_id` が非空文字列のとき）
  - `key = f"poly:{index}"`（`entry.building_id is None` または空のとき）
- 同一 `building_id` の屋根ポリラインと `nearby_wall` ポリラインが 1 グループにまとまるため、破壊時に屋根と壁が同時に崩れ、壁だけ取り残されることがない。
- 各グループのメタ情報:
  - `representative_az_deg`: 全構成ポリライン頂点の円周平均方位角 `[0, 360)`
  - `height_m`: 構成ポリライン中の最大 `height_m`
  - `base_alt_deg`:
    - `source == "nearby_wall"` ポリラインがある場合は、その頂点の最小 `alt_deg`
    - 屋根ポリラインのみの場合は、`min_alt = min(alt for all points)` と代表距離 `dist_m = max(min(distance_km) * 1000.0, 10.0)` から見かけの高さ `ang_h = degrees(atan2(max(height_m, 3.0), dist_m))` を求め、`base_alt_deg = min_alt - max(0.6, ang_h)` とする
  - `shake_phase`: `key` の安定ハッシュから決定する初期位相 `[0, 2π)`

#### 方位角掃引による確実な破壊判定
- 毎フレーム（`walking` フェーズ中のみ）:
  - 前フレーム恐竜方位 `prev_az` → 現フレーム恐竜方位 `curr_az` の最短有向角差 $\Delta\text{az} \in (-180, 180]$ を求める。
  - 進行方向に応じたマージン `HIT_MARGIN_DEG = 1.5` を含めた掃引区間に `group.representative_az_deg` が含まれる未崩壊グループをすべて `collapsing` へ移行する。
  - 0° / 360° 境界跨ぎは有向角差 `signed_az_diff(target_az, prev_az)` を使って安全に判定する:
    - $\Delta\text{az} > 0$ のとき: `0.0 <= signed_az_diff(az_b, prev_az) <= delta_az + HIT_MARGIN_DEG`（または `prev_az` 側の直前マージン `-HIT_MARGIN_DEG` も許容し初回以降の取りこぼしを防止）
    - $\Delta\text{az} < 0$ のとき: `delta_az - HIT_MARGIN_DEG <= signed_az_diff(az_b, prev_az) <= 0.0`
  - 新たに 1 棟以上が `collapsing` へ移った場合のみ、`intact_outlines` を再構築して `intact_revision += 1` とする。

#### 高さに応じた崩壊アニメーション
- 崩壊時間:
  - `duration_s = max(1.5, min(6.5, 0.8 + 0.35 * math.sqrt(max(height_m, 0.0))))`
- 経過時間 $t \in [0, T]$ における進捗 $p = \operatorname{clamp}(t / T, 0, 1)$:
  - 沈下係数: `sink = p ** 1.8`
  - 横揺れ（方位角オフセット）:
    - `shake_az = 0.18 * (1.0 - p) * math.sin(2.0 * math.pi * 5.0 * t + group.shake_phase)`
  - 各頂点 `(alt, az)` の変換:
    - `alt_now = alt - (alt - group.base_alt_deg) * sink`
    - `az_now = (az + shake_az) % 360.0`
  - 不透明度係数: `alpha_scale = max(0.0, 1.0 - (p ** 1.4))`
- 描画:
  - 屋根ポリライン（`source != "nearby_wall"`）は通常の都市アウトライン色・線幅に `alpha_scale` を掛けて描画。
  - 壁ポリライン（`source == "nearby_wall"`）は多角形の外周または半透明塗り（通常壁の `alpha_scale` 倍）として一緒に沈み込ませて描画。
- $p \ge 1.0$ で `collapsing` から `destroyed` へ移行。

#### 3 秒の余韻と即時リセット
- 歩行進捗が `u >= 1.0` に到達したら、フェーズを `walking` → `afterglow` へ移行し、`afterglow_elapsed_s = 0.0` とする（恐竜は描画対象から外れる）。
- `afterglow` 中も進行中の `collapsing` 建物の更新・描画はそのまま継続する。
- `afterglow_elapsed_s >= 3.0` になったフレームでセッション完了（`finished = True`）を返し、GUI 側が即座に `dinosaur_session = None`・タイマー停止・再描画を行って元の街へ復帰する。

### 5. GUI 描画パイプライン・キャッシュ・省電力との統合設計

#### 既存パイプラインへの最小介入（通常時ゼロオーバーヘッド）
現在の `SkyWindowRenderMixin._render_present_frame_image()`（`src/zstarview/gui/window_render.py:187-210`）では、地形・水面・道路灯・降水・建物をまとめて `terrain_foreground_image` としてキャッシュしている。

1. **`render_terrain_foreground_into_painter` に `draw_urban_outlines: bool = True` を追加**（`src/zstarview/render/zstarview_pipeline.py`）:
   - 通常時（`dinosaur_active == False`）は既定値 `True` のまま一切挙動が変わらない。
   - 演出中（`dinosaur_active == True`）のみ `draw_urban_outlines=False` で呼び、地形・水面・道路灯・降水だけを `terrain_foreground_image` にキャッシュする（背景の `_artificial_light_attenuation_enabled` は元の `scene.urban_outlines` を見るため拡散光レベルも変わらない）。
   - `window_render_cache.py` の `terrain-foreground` キーに `bool(dinosaur_active)` を含める（`include_sky_layers=False` の前景キーのみ分岐）。
2. **揮発オーバーレイ層（`_draw_volatile_overlay_layers`、`window_render.py:611`）で演出レイヤーを描画**:
   - `display_frame`（空・星・雲・地形・水面・道路灯）の上、かつ twinkle / planet / HUD ラベルの下に、演出中のみ以下を順に描画する:
     1. **残存建物キャッシュ画像（`_dinosaur_intact_urban_cache_image`）**:
        - 対象: `session.intact_outlines`（未崩壊の建物のみ）
        - 描画条件: `not simplified_view_active and style.show_urban_outline_layer and style.urban_outline_opacity > 0.0`
        - キャッシュキー: `(client_size, geometry, view_center, edge_fov, content_fov, urban_outline_opacity, inverted_city, roof_night_factor, roof_fill_factor, wall_fill_factor, id(session), session.intact_revision)`
        - 効果: 毎フレーム（20 fps）で再描画されず、新たな建物が崩壊開始した瞬間だけ残存建物のみを再描画する。地形・雲・星・空色のキャッシュは一切無効化されない。
     2. **崩壊中の建物**: `draw_collapsing_buildings(...)` を揮発レイヤーへ直接描画（数棟〜十数棟の線・面のみなので極めて軽量）。
     3. **白いワイヤーフレーム恐竜**: `walking` フェーズ中のみ `draw_wireframe_dinosaur(...)` を直接描画。
3. **演出終了時のキャッシュ復帰**:
   - `dinosaur_session = None` と同時に `_dinosaur_intact_urban_cache_key = None` / `_dinosaur_intact_urban_cache_image = None` をクリア。
   - 元の `self.state.urban_outlines` 自体は一度も変更されないため、通常パスへ戻った瞬間に元の街がそのまま復帰する。

#### 入力・タイマー・省電力フック
- **`window_input.py`**:
  - `_handle_client_key_press` に `Qt.Key.Key_X` ハンドラを追加:
    - `modifiers == Qt.KeyboardModifier.NoModifier` かつ `not event.isAutoRepeat()` のとき `self.toggle_dinosaur_easter_egg()` を呼び `event.accept()`。
- **`window_state.py` / `window_shared_state.py`**:
  - `SkyWindowState.dinosaur_session: DinosaurEasterEggSession | None = None` を追加。
- **`window.py`**:
  - `self._dinosaur_timer = QTimer(self)`（間隔 `50 ms`、演出中のみ `start()`）。
  - `self._dinosaur_last_tick_monotonic: float | None = None` を保持し、タイマーティック時に:
    - `self.state.display_updates_paused` または `self.state.viewport_interaction_mode` の場合は `self._dinosaur_last_tick_monotonic = now` のみ更新して進行をスキップ（復帰時のワープ防止）。
    - 通常時は `dt = min(0.25, max(0.0, now - last_tick))` を `session.advance(dt)` に渡し、完了したら `self._stop_dinosaur_easter_egg()`、継続中なら `self.request_client_update()`。
  - `_sync_display_updates_paused()` で `paused=True` なら `self._dinosaur_timer.stop()`、`paused=False` かつ `dinosaur_session is not None` なら基準時刻をリセットして `self._dinosaur_timer.start()`。
  - `closeEvent`（シャットダウン処理）で `self._dinosaur_timer.stop()`。
  - バックグラウンドから新しい `urban_outlines` が到着したとき（`window_update_overlays.py`）に `dinosaur_session` がアクティブであれば `session.sync_outlines(outlines)` を呼んで追従する。

### 6. エッジケース整理

- **建物データがない場所（`-u 0`、海上、山頂、初期ロード完了前）**: `intact_outlines` が空のまま恐竜だけがランダムルートで地平線を横断し、3 秒余韻の後に正常終了する。
- **演出中に `Space` で `Inverted City` へ切替**: 残存建物・崩壊中建物・恐竜のいずれも `inverted_city` に応じて `_urban_outline_display_altitude` を適用するため整合する。
- **演出中に `Simplified` モードや `U`（Urban Outline OFF）へ切替**: 残存建物・崩壊中建物の描画は抑止されるが、恐竜の歩行自体は継続し正常終了する。
- **視線が天頂（`Alt=90°`）付近**: 視線は強制移動しない。全天視野なら視野端（地平線付近）を歩き、矢印キーで下を向くと正面に見える。
- **観測者がタワーなど高所（`observer_height_m > 100 m`）**: 恐竜の足元は `U = -observer_height_m`（地表）に配置されるため、ビル群と同じ地表面上を歩く。

---

## 変更予定ファイル一覧

### 新規作成
- `src/zstarview/gui/dinosaur_mode.py`: 純ロジック（ルート生成・3D ワイヤーフレーム生成・接触/崩壊状態機械）
- `src/zstarview/render/dinosaur.py`: Qt 描画（恐竜ワイヤーフレーム・崩壊中建物）
- `tests/test_dinosaur_mode.py`: 純ロジックおよび GUI 統合の自動テスト

### 既存ファイルの更新
- `src/zstarview/gui/window_state.py`: `dinosaur_session` フィールド追加
- `src/zstarview/gui/window_shared_state.py`: 型宣言（プロトコル）追加
- `src/zstarview/gui/window_input.py`: `Key_X` ハンドラ追加
- `src/zstarview/gui/window.py`: `toggle_dinosaur_easter_egg`、`_dinosaur_timer`、省電力一時停止・終了時停止フック追加
- `src/zstarview/gui/window_render.py`: 演出中の前景建物分離、残存建物キャッシュ、揮発オーバーレイ描画フック追加
- `src/zstarview/gui/window_render_cache.py`: `terrain-foreground` キャッシュキーへ `dinosaur_active` フラグ追加
- `src/zstarview/gui/window_update_overlays.py`: 演出中の `urban_outlines` 更新同期
- `src/zstarview/render/zstarview_pipeline.py`: `render_terrain_foreground_into_painter` に `draw_urban_outlines: bool = True` 追加
- `README.md`, `README_ja-JP.md`, `docs/specification.md`: `X` キーのリザーブ表記 1 行追加
- `docs/design.md`, `dev-notes/session-YYYY-MM-DD.md`: 設計詳細と決定ログの追記

---

## テスト・検証計画

### 自動テスト（`tests/test_dinosaur_mode.py`）
1. **ルート生成**:
   - 複数シードで左右両方向（`direction_sign` が `-1` / `+1`）および斜め角度が生成されること
   - 通過点が `view_az ± 15°` 以内、最接近距離が安全下限（`>= 100 m`）を満たすこと
   - 開始点・終了点の方位角が視界外に出ること
2. **3D モデル**:
   - 物理サイズ（体高）が建物高さに依存せず固定値であること
   - 歩行位相の変化により脚・尻尾・顎の座標が変化し、すべての座標が有限値であること
3. **接触判定・崩壊カーブ**:
   - `building_id` 単位で屋根と `nearby_wall` が 1 グループにまとまり、`building_id=None` はポリライン単位になること
   - `0° / 360°` 跨ぎでも方位掃引判定が正しく発火すること
   - 恐竜より高い建物（例: `height_m=300.0`、`source="skyscraper"`）も確実に崩壊開始すること
   - `collapse_duration_seconds` が高さに応じて単調増加し `[1.5, 6.5]` 秒にクランプされること
4. **ライフサイクル**:
   - `walking` → `afterglow`（3.0 秒間維持・崩壊継続）→ 3.0 秒到達で完了
   - 途中中断で即座にリセットされ、元の `urban_outlines` が無傷であること
5. **GUI キー入力**:
   - `X` 単押しで開始・再押下で中断すること、`Shift+X` やオートリピート・起動ブロック中は無視されること
   - `D`（DSO）・`K`（Diffuse sky）など既存ショートカットに干渉しないこと

### 品質チェックコマンド
- `uv run -p .venv/bin/python pytest`
- `uv run -p .venv/bin/python mypy --install-types --non-interactive src/zstarview tests`
- `uv run -p .venv/bin/python ruff check src/zstarview tests`
