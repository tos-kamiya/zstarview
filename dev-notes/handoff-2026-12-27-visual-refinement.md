# Visual Refinement Plan & Handoff (Phase 1 & Phase 2)

Date: 2026-12-27
Status: Phase 1 in progress / Phase 2 queued

## 1. コンセプトと守るべき美意識

zstarview の見た目洗練は、「ガラスでできた地球の上に立つ」透視的な世界観を壊さず、**実測データと物理モデルを重ねた精密観測機器（天球儀）**としての品格・可読性・造形統一を高めることを目的とする。

守るべき核:
1. **透視的・静謐な天球儀の佇まい**: フォトリアル化や過剰な装飾（派手な発光、重いUIカード、不透明パネル）を避け、データ構造の美しさを主役にする。
2. **フレームレスな円盤主体ビュー**: 四隅や辺のUIクロームは極力静かに控え、必要なときだけ反応する。
3. **色相によるレイヤー識別**: 黄道・地平線・アステリズム・水面・都市・人工物・地球裏面の色相分担を維持する。
4. **既存のデータ契約・テキスト契約との両立**: `format_overlay_info_lines` やステータス文字列の既存仕様・テスト契約を不必要に壊さず、描画層の表現力で洗練する。

---

## 2. フェーズ1: HUD・ステータス行・四隅クローム・周辺オーバーレイの洗練

最小限の安全な変更で画面全体の印象と可読性を一段引き上げるフェーズ。

### 1-A. 左下HUD（観測情報）のタイポグラフィ階層化と極薄ビネット
- 対象:
  - `src/zstarview/render/overlay_info.py`
  - `src/zstarview/render/text.py`
- 設計:
  - 同梱 `Noto Sans` のウェイト差・サイズ差・明度差を使い、観測情報ブロックに視覚的階層を付ける。
    - **主行（地点名）**: やや明るく、`DemiBold`（または `Medium`）、基準サイズ。
    - **時刻行 / 視線行（`Alt ... Az ...`）**: 基準サイズ〜やや小、読みやすい中明度（時刻は標準〜Medium）。
    - **座標・高度行（`Lat: ...`, `Height: ...`）**: 基準サイズより 1pt ほど小さく、わずかに抑えた明度で副情報として整理。
  - **枠なし極薄ビネット座布団**: 矩形の枠やベタ塗りは置かず、HUD テキスト群の背後だけに境界が完全に溶ける放射／楕円グラデーションの暗色ウォッシュを薄く敷き、密集した街明かりや昼空の上での可読性を確保する（`draw_static_info=True` かつ実際に `QPainter` で描画する経路のみ、ダミー painter テストにも安全）。
  - 既存の `format_overlay_info_lines` の出力順序・文字列と、上下左右マージンの配置規約は維持する。

### 1-B. ステータス行のベクターアイコン統一と静かな区切り
- 対象:
  - `src/zstarview/render/text.py`（`_draw_status_line_text`）
- 設計:
  - `SkyWindowStatusUpdatesMixin._status_line_message()` が返す既存のステータス文字列フォーマット（`\u23ae` 区切り、先頭アイコン記号 `△`, `W`, `R`, `🂓`, `☁`, `☂`, `TC`, `🛰`, `✈`, `M`）は後方互換のため維持しつつ、描画側（`_draw_status_line_text`）でセグメントを解釈して美しく描画する。
  - **統一ベクターマイクロアイコン**: 絵文字・ドミノ文字（`🂓`）・英字の混在によるフォント依存の崩れを解消するため、同一線幅（~1.0px）・同一光学サイズ（~8–9px）の極小モノトーン線画アイコンを `QPainter` で描画する。
    - `△` (Terrain): 稜線・山アイコン
    - `W` (Water): 波線アイコン
    - `R` (Road lights): 道路／街灯アイコン
    - `🂓` (Urban): 建物シルエットアイコン
    - `☁` (Clouds): ミニマルな雲アイコン
    - `☂` (Precipitation): 雨粒／傘アイコン
    - `TC` (Tropical Cyclone): 渦巻きアイコン
    - `🛰` (Satellites): 衛星パネルアイコン
    - `✈` (Aircraft): 航空機アイコン
    - `M` (Meteors): 流星ストリークアイコン
  - **区切り記号と状態別コントラスト**:
    - 両端の縦棒 `\u23ae` を外し、項目間を控えめな中黒ドット（`·`）と適切な余白で繋ぐ。
    - 通常項目は落ち着いた低〜中コントラスト、非表示（`---`）はさらに控えめ、処理中（`downloading` / `loading` / `projecting`）は涼やかな明色、エラー系（`failed` / `unavailable` / `error` / `not cached`）は落ち着いた暖色アンバー寄りで静かに視認させる。
    - ステータス行の背後にも輪郭のないごく薄い下部グラデーションを敷く。

### 1-C. 四隅クロームと天球盤ベゼルの造形統一
- 対象:
  - `src/zstarview/render/time_of_day_marker.py`
  - `src/zstarview/render/background.py`
  - `src/zstarview/gui/window_widgets.py`
  - `src/zstarview/render/zstarview_pipeline.py`
  - `src/zstarview/render/timelapse_preview.py`
- 設計:
  - **天球盤外周の極細ヘアライン・ベゼル** (`background.py`):
    - `draw_radial_background` で描く天球盤の外周円に、極細（`1.0px` 相当、低アルファの寒色寄りの白〜銀）のヘアライン円を添え、円盤と四隅余白の境界を意図的な光学ベゼルとして引き締める。
  - **時刻マーカーの再造形** (`time_of_day_marker.py`):
    - ベタ塗りの直角三角形（31px）をやめ、コーナーの内向き円弧（扇形／アーク）＋極細の縁取りラインによる**コーナー・アーク型インジケータ**に改める。空色サンプリング（`TIME_OF_DAY_MARKER_SKY_ALT_DEG = 0.0`）の仕様は維持し、「昼／薄明／夜」が一目で分かる計器アクセントにする。
  - **メニューボタンとリサイズグリップの静かな統一** (`window_widgets.py`, `background.py`):
    - 右上のメニューボタンは角丸・極細枠（低アルファ）・繊細な 1.5px の3本線（幅にわずかなリズムをつけるか均等細線）にし、通常時は控えめに沈み、ホバー／押下時に滑らかに明瞭化する。
    - 右下のリサイズグリップは 1本の太い斜め線から、**繊細な平行2本の短い斜め線（1.25px、低コントラスト＋ホバー時強調）**へ整える。
    - `draw_window_border`（静的フレーム側）と `MenuButtonWidget`（ライブGUI側）の見た目を一致させる。

### 1-D. モード切替インジケータのピル化とダーク計器メニュー（＋レイヤー色凡例）
- 対象:
  - `src/zstarview/render/text.py`（`_draw_mode_status_line_text`）
  - `src/zstarview/gui/window_actions.py`
  - `src/zstarview/gui/window.py`
  - `src/zstarview/gui/window_widgets.py`（`ShutdownMessageOverlay` の枠線微調整も含む）
- 設計:
  - **モード切替インジケータのピル化**:
    - 従来のベタ塗り直角反転矩形を、**角丸カプセル（半透明ダーク背景＋極細ボーダー＋明るい文字＋小さなアクセントドット）**に変更し、計器UIとして統一する。
  - **ハンバーガーメニュー（`QMenu`）のダーク計器スタイル**:
    - `night` / `transparent` テーマに馴染むダーク QSS（深い暗色背景、極細の寒色グレー枠、ゆとりのある項目パディング、洗練されたホバー強調、控えめなセパレータ、無効項目の落ち着いた色）を適用する。
  - **Layers メニューのレイヤー色ドット凡例**:
    - `Layers` サブメニューの色を持つ各レイヤー項目（DSO, Asterisms, Sky Guides, Aircraft, Satellites, Terrain Horizon, Earth Guide, Water Surface, Night Lights, Road Lights, Urban Outline など）に、テーマ定義の色を使った小さな丸ドットアイコン（`QIcon`）を付与し、チェック状態と両立する形で「画面上の色とレイヤーの対応」を直感化する（ただし Qt の `checkable` アクションでアイコンがチェックマークを隠さないよう、チェックマークと色ドットが共存する描画またはテキスト側／スタイル側で衝突しない設計を確認すること）。

---

## 3. フェーズ2: 星図・計器としての完成度向上（次フェーズ向けハンドオフ）

フェーズ1完了後に取り組む、キャンバス上のガイド・記号・ラベル・色彩の緻密な磨き込み。

### 2-A. 方位ラベルの主／副強弱とオフセット整理
- 対象: `src/zstarview/render/guides.py`（`draw_direction_labels`）
- 内容:
  - 主方位（`N, E, S, W`）と中間方位（`NE, SE, SW, NW`）でフォントサイズ・ウェイト・不透明度に差を付ける（中間方位をやや小さく・控えめに）。
  - 目盛り棒（tick）と文字が重ならないよう、地平線の法線方向（地平線下側）へのオフセット計算を整理する。
  - ごく薄い暗色アウトライン／ソフトハローを添え、明るい街明かりや昼空の上でも文字が飛ばないようにする。

### 2-B. 流星ラベルの衝突回避・共通フォント化
- 対象: `src/zstarview/render/meteors.py`, `src/zstarview/render/pipeline.py`
- 内容:
  - `QFont("Sans Serif")` の直指定をやめ、アプリ共通の `Noto Sans` 系フォントを使う。
  - `label_candidates` へ参加させる（低優先度・`hide_on_overlap=True`）ことで、密集した流星群で `-27h`, `-28h`, `-30h` が重なり合って判読不能になる問題を解消する。

### 2-C. 天頂／天の極／ホバー照準のレティクル統一と高度リング細線化
- 対象: `src/zstarview/render/guides.py`, `src/zstarview/render/overlay_info.py`, `src/zstarview/render/background.py`
- 内容:
  - **天頂・天底マーカー**: 単純な `×` から中心を抜いた繊細な十字レティクル（観測者軸）へ変更。
  - **天の北極・南極マーカー**: 小さな点＋極細円（または星図風の極記号）にし、天頂と形状で明確に区別する。
  - **ホバー強調マーカー**（`overlay_info.py` の `drawEllipse(pos, 10, 10)`）: 2px のベタ円から、四隅が途切れた繊細な照準リング（コーナーアーク・レティクル）へ変更し、太陽・月・惑星のゲージと語彙を統一する。
  - **高度リング**（`background.py` の `ALT_RING_PEN_WIDTH = 2.0`）: `0.8〜1.0px` の繊細なヘアラインへ見直し、星野の視認性を高める。

### 2-D. レイヤー間の彩度バランス調整（色相維持）
- 対象: `src/zstarview/paths.py`（`PALETTE_*`, `DEFAULT_GUIDE_STYLE`, `DEFAULT_OVERLAY_STYLES`）
- 内容:
  - 既存のテスト（`tests/test_color_palette.py` など）を確認しつつ、突出して彩度の高いアクセント色（`PALETTE_AIRCRAFT_AND_SATELLITE_RGB`, `PALETTE_HORIZON_AND_LABEL_RGB`, `ECLIPTIC_COLOR` など）を色相を保ったまま 15〜25% ほど落ち着いた光学発光トーンへ微調整し、地球裏面・地形・都市との調和を高める。
  - 昼・薄明・夜・都市密集・山岳の複数シーンで視覚比較を行って最終値を決定する。

---

## 4. 検証方針（フェーズ1・2共通）

- 各サブステップごとに視覚サンプル画像をレンダリングし、目視確認を行ってからコミットする。
  - 通常夜景・都市密集（HUD背景に街明かりや建物が重なるケース）
  - 昼間・薄明（時刻マーカー色・空色上でのHUD視認性確認）
  - モード切替ピル・ハンバーガーメニュー（`Layers` サブメニュー展開状態）のレンダリング確認
  - `night` テーマおよび `transparent` テーマの双方を確認
- 各コミット前に関連 `pytest`、最終的に全テスト・`mypy`・`ruff` を実行して回帰がないことを確認する。
