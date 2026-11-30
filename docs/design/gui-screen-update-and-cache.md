# GUI 画面更新とキャッシュ

この文書は、`zstarview` GUI における「いつ画面を更新するか」と「何をキャッシュして再利用するか」をまとめる。

対象は主に `src/zstarview/gui/window.py`、`src/zstarview/gui/window_updates.py`、
`src/zstarview/gui/window_update_*.py`、`src/zstarview/gui/window_render.py`、
`src/zstarview/gui/composite.py` である。
更新ハンドラの公開入口は `window_updates.py` のままにし、HUD 状態、天空データ、
雲、その他オーバーレイの mixin は `window_update_status.py`、
`window_update_sky.py`、`window_update_cloud.py`、`window_update_overlays.py`
に分ける。

## 1. 基本方針

- UI スレッドは入力受付、状態反映、再描画要求だけを担う。
- 重い計算や外部 I/O は worker へ逃がす。
- 画面更新は「状態が変わったので再描画を要求する」と「背景処理の結果が届いたので再描画する」の 2 系統で進む。
- キャッシュは 1 枚の画像だけでなく、レイヤー単位の中間結果にも置く。
- 古い結果は `render_generation` や現在の視点条件で弾き、最新状態だけを残す。
- 更新経路はできるだけ少ない種類にまとめる。
- 可能であれば、1 回の描画に使う sky / cloud / terrain / stars / overlays の入力を同じ世代としてまとめて publish する。
- ただし atomic 化が単純化と衝突する場合は、単純化を優先し、atomic 化は optional の将来改善として扱う。

## 2. 画面更新の流れ

GUI の更新はおおむね次の順で進む。

1. ユーザー操作や定期 tick が入る。
2. `window_updates.py` 経由の各ハンドラが UI state を更新する。
3. 必要なら `_compositor.invalidate()` で合成キャッシュを無効化する。
4. `request_client_update()` で Qt の再描画を予約する。
5. `paintEvent()` が走り、`window_render.py` のキャッシュ付き描画に入る。
6. `QImage` の再利用が可能なら既存キャッシュを返し、条件が変わっていれば再生成する。

このため、画面のちらつきを避けたい場合でも、状態更新後に必ず即時 repaint するのではなく、無効化と再描画要求を分けて扱う。

## 3. どこで更新が起こるか

### 入力イベント

- マウス、キーボード、メニュー、ダイアログ確定は UI スレッドで受ける。
- それらはその場で重い処理をせず、`SkyWindowState` の更新と background task の起動に変換する。

### 背景処理の完了

- sky data、cloud、terrain horizon、water overlay、urban outline、satellite、aircraft、tropical cyclone などの worker 結果は、完了時に UI state へ反映される。
- 反映後は必要なキャッシュを無効化し、`request_client_update()` を呼ぶ。
- 可能なら、これらの結果は個別に即時反映せず、同じ描画世代に属する入力を揃えてからまとめて publish してよい。

### サイズ変更

- client widget の resize では `self._disc_generation` を進め、古い描画結果を捨てる。
- sky disc、cloud image、missing mask などの古い描画資産を明示的に消し、`_compositor.invalidate()` を呼ぶ。
- resize 中は view 更新を先に進めず、新しいサイズで再計算し直す。
- `Square Window` はワンショットのリサイズ処理として扱う。利用者がメニュー項目を選んだ時点で、クライアント領域の短辺に合わせて 1 回だけ正方形へ補正してよい。
- 補正処理の成立条件は、その呼び出しで `square_client_area()` を実行したかどうかだけにする。継続監視や pending 状態は持たない。
- 補正後は通常の resize と同じ更新・再配置経路に戻してよい。

### 視点変更

- viewport interaction mode 中は重い再計算を抑え、fast-mode の軽量描画を使う。
- 交互に発生する視点変更では、古い cloud / satellite / aircraft の投影結果を残し続けない。
- ただし表示上の buffer を一時保持する場合は、`preserve_cloud_buffers` のように明示的に分ける。

### 単純化した更新ポリシー

以下のように更新イベントを絞ると、描画入力の食い違いを減らしやすい。

- 常時周期処理は、700msのポーリングではなく、カレンダー秒境界に同期する1秒tickへまとめる。繰り返しタイマーの遅延を累積させず、各tick後に次の秒境界までのdelayを再計算するsingle-shot方式を基本とする。
- tickの識別には現在のカレンダー秒bucketを使う。イベントループの遅延やサスペンドで秒が飛んだ場合は最新bucketへ直接進み、欠落したtickを再生しない。
- フレームキャッシュにかかる描画リクエストは、ユーザー操作、視線変更、ウィンドウサイズ変更、偶数秒の表示更新、15秒ごとの恒星位置更新、1 分ごとの再描画に限定する。
- 航空機と人工衛星の2秒周期更新は、フレームキャッシュとは別の短命レイヤーとして扱い、偶数秒tickで同時にpublishする。
- 恒星はsky snapshotで計算された離散的な位置を表示し、偶数秒tickで位置補間や恒星行列更新を行わない。sky workerの重いsnapshot計算と、惑星・航空機・人工衛星・瞬きの軽量更新は分離する。
- 恒星位置だけは、snapshot更新（既定60秒）の間に15秒ごとに再計算する（`STAR_POSITION_REFRESH_INTERVAL_SECONDS`）。`--sky-update-interval` が15秒以下ならsnapshot更新だけで足りるため行わない（`_star_refresh_enabled()`）。スケジューラは `star_next_refresh_utc` が来たら sky worker の空色ディスク要求（`update_sky_disc`）を `include_sky_disc=False` と `StarRefreshRequest` 付きで出す。恒星再計算が有効な場合、空色ディスクが期限を迎えた要求、または1秒以内に期限を迎える要求には恒星再計算を同乗させ、両方のタイマーを同じ時刻から再開する。薄明時は空色ディスクも15秒周期なので、両者は1つの要求と1回の再描画にまとまる。
- 恒星再計算は表示中の恒星表と同じ `star_index` の行について高度・方位だけを求め直し（worker上で7等まで約3ms、10.5等まで約51ms）、`dataclasses.replace` で `CelestialData` の `stars` / `star_time` だけを差し替える。要求時の `CelestialData` を `star_refresh_source` に記録し、結果到着時に表示中のsnapshotと同一でなければ（新しいsnapshotが届いた、または視点ドラッグ中）破棄する。表示時刻は、snapshot更新・恒星再計算とも計算時刻に恒星再計算間隔の半分（既定では7.5秒。恒星再計算が無効なら `--sky-update-interval` の半分）を加えた中央時刻とし、snapshotから再計算へ移るときに逆戻りしないようにする。
- 惑星、太陽、月は次の偶数秒tickを対象時刻として専用workerで先行計算する。結果は対象時刻とgenerationを持つ準備済みフレームとして保持し、対象tickでのみpublishする。空色ディスク、雲の色、夜間光のキャッシュはこの更新で無効化しない。
- 惑星workerの完了signalは結果を保存するだけとし、それ単独ではrepaintを要求しない。計算が対象tickに間に合わない場合は前回の惑星位置を維持し、遅れて届いた期限切れ結果は破棄する。
- 偶数秒tickでは、準備済み惑星位置、航空機、人工衛星、瞬きを同じ対象時刻で更新した後、`request_client_update()`を1回だけ呼ぶ。
- 検索ターゲット、マウスホバー、ラベル、HUD は 2 秒周期レイヤーとは別の、即応 UI オーバーレイとして扱う。
- これらの UI オーバーレイは、マウス位置、検索ターゲット、選択状態、視線変更に対して直ちに再描画されてよい。
- 視線変更と resize は fast-mode への遷移を伴う。
- fast-modeの復帰はカレンダー秒tickへ統合せず、最後のviewport操作から1000msの独立したsingle-shot settleタイマーで扱う。再びfast-mode遷移が起きたら既存タイマーを破棄して新しいタイマーに差し替える。
- cloud は 10 分ごとに source を再取得し、alt/az の 2D サーフェイスへの変換が終わったら静かに差し替える。
- cloud の差し替えは単独で repaint を起こさず、次の 1 分再描画で自然に使われるようにしてよい。

このポリシーは、画面を更新するタイミングを少数の基準に寄せることで、視線変更と背景更新が競合する余地を減らすためのものである。

## 4. 主要なキャッシュ層

### 4.1 ウィンドウ内のフレームキャッシュ

`src/zstarview/gui/window_render.py` では、次の層を持つ。

- `_terrain_foreground_cache_key` / `_terrain_foreground_cache_image`
  - base scene のうち、地形の副稜線、水面、道路夜景、降水、建物アウトラインを透明画像に描いた結果を保持する（`render_terrain_foreground_into_painter`）。
  - キーは base scene のキーから空色ディスクと雲の画像識別子を除いたもの（`_render_frame_cache_key(include_sky_layers=False)`）とする。空色ディスクや雲だけが更新されたときは再描画せず、base scene の再生成時にこの画像を合成する。snapshot更新では太陽高度に依存する建物の塗りや道路夜景の係数が変わるため、`CelestialData` の識別子が変わって再描画される。
  - 使うのは通常表示の present 経路だけである。fast-mode の縮小 base scene と `render_current_image()` はこれらの層を直接描く。
  - これらの層は SourceOver だけで描くため、透明画像へ描いてから合成しても直接描画と一致する。4K の実データでは、99% 以上の画素が一致し、2/255 を超える差は水平線付近の約0.02%の画素（最大14/255）にとどまる。半透明の線が重なる箇所の8bit丸め差である。
- `_frame_cache_key` / `_frame_cache_image`
  - base scene の描画結果を保持する。
  - sky disc、terrain、water、urban outline などの条件が変わると無効になる。
  - `CelestialData` は恒星以外の要素（時刻、惑星、DSO、ガイド線の点列など）の識別子だけをキーに含める（`_celestial_scene_cache_stamp`）。base scene は恒星を描かないため、15秒ごとの恒星再計算で `stars` / `star_time` だけが変わっても、4K で数秒かかる base scene を再描画しない。
- `_star_surface_cache_key` / `_star_surface_cache_image`
  - 暗い恒星（`vmag > 4.0`）を縮小サーフェイスに描いた画像を保持する（`_render_cached_star_surface_image`）。キーは恒星表を含む `CelestialData` の識別子、視線中心、geometry、サーフェイスサイズ、恒星の表示設定である。
- `_present_frame_cache_key` / `_present_frame_cache_image`
  - base scene に、航空機、人工衛星、台風・サイクロンなどの通常オーバーレイを重ねた表示を保持する。
  - 恒星、星座線、恒星ラベルをこの層で描くため、キーに恒星表の識別子（`_star_table_cache_stamp`）を含める。fast-mode の base / present キャッシュも恒星を描くので同様にする。
  - この層は、volatile な HUD / status line / mouse hover / search marker を含めない。
  - ラベル候補はこの段階で集約・保持するが、hover や persistent search などの一時表示は paint 時に重ねる。
- `_display_frame_cache_key` / `_display_frame_cache_image`
  - display tone curveが有効な場合だけ、補正済みのpresent frameを保持する。
  - キーには元のpresent frameの画像識別子、`BLACK,WHITE`、LUT生成規則のversionを
    含める。
  - tone curveが`off`へ変わったら両方を`None`にし、present frameを直接表示する。
  - HUD、status line、mouse hover、search markerはこの画像へ焼き込まない。
- `_fast_frame_base_cache_key` / `_fast_frame_base_cache_image`
  - viewport interaction 中に使う縮小版 base scene を保持する。
- `_fast_frame_cache_key` / `_fast_frame_cache_image`
  - fast-mode の base scene に、軽量ガイドや fast overlay を重ねた表示を保持する。
  - 通常表示と同じく、HUD / status line / mouse hover / search marker は含めない。

これらは `frame_key` が一致する限り再利用される。`frame_key` には次のような条件が入る。

- ウィンドウサイズ
- 視点中心
- 時刻
- テーマ
- 補助レイヤーの ON/OFF
- `QImage.cacheKey()` 相当の画像識別子
- cloud / terrain / water / urban / night light の中間状態

通常のフレームキャッシュキーは、HUD の表示位置、status line の文言、マウス位置、
hover 対象、search highlight のような volatile UI 状態を含めない。これらは
`paintEvent()` の最後に `_draw_volatile_overlay_layers()` で毎回描画する。つまり、
重い base/present frame は安定した描画入力だけで再利用し、即応 UI オーバーレイは
キャッシュを汚さずに現在状態を反映する。

display tone curveが有効な場合は、present frameの生成後に表示用キャッシュを
解決してからウィンドウへ描画し、その後でvolatile UI overlayを直接重ねる。
present frameが変わらず、tone curve設定も同じなら、hoverやstatus lineの更新だけで
全画面LUT変換を再実行しない。tone curveが無効な通常環境では、表示用キャッシュを
割り当てない。

### 4.2 合成キャッシュ

`src/zstarview/gui/composite.py` の `SkyCompositorCache` は、sky image と cloud / terrain / glow の合成をまとめて再利用する。

- `invalidate()` で合成結果、glow mask、下位の恒星画像キャッシュ（`star_render_cache`）を捨てる。
- 空色ディスクの単独更新では `invalidate()` を呼ばない。合成キーに空色ディスク画像の `cacheKey()` が入っているため合成結果は自然に作り直され、空色に依存しない glow mask は保持される。snapshot更新、雲の更新、サイズ変更などでは従来どおり `invalidate()` を呼ぶため、glow mask も作り直される。
- glow mask の生成では、方位補間した各列を画素ごとの高度で補間する処理を `searchsorted` によるベクトル化で行う（`_interp_columns_along_altitude`）。以前は画素ごとに `np.interp` を呼んでおり、4K では2枚のマスクで約3.6秒かかっていた（画面なし環境。変更後は約0.4秒）。
- `_glow_mask_cache` は夜間光の通常成分を保持する。
- `_edge_glow_mask_cache` は ridge glow 用の別マスクを保持する。
- `draw()` は合成キー `comp_key` を作り、同じ条件なら前回の合成結果を使う。

ここで重要なのは、合成キャッシュは「1 枚の完成画像」だけでなく、「夜間光のマスク」や「境界付近の補助マスク」も再利用する点である。

### 4.2.1 恒星レイヤーキャッシュ

恒星位置は天体データ更新時の離散スナップショットとして扱い、表示tick間の
カメラ空間補間は行わない。恒星レイヤーは次の状態を別々に管理する。

- `dark_star_surface`
  - `vmag > 4.0` の暗い恒星を含む透明サーフェイス。
  - sky snapshotの生成時と15秒ごとの恒星位置再計算時に更新し、表示tickでは画像を再生成しない。
- `bright_star_state`
  - `vmag <= 4.0` の恒星位置、サイズ、色、下敷き、ひし形描画に必要な入力。
  - 恒星サーフェイスはスナップショット時に生成してキャッシュし、表示時に
    viewportへ合成する。瞬きや簡易表示の恒星ラベルは、現在のsnapshotの
    画面座標へ直接描画する。

合成順は、空色ディスクの後に、恒星下敷きを `SourceOver` で置き、その後に暗い恒星サーフェイスと
明るい恒星本体・ひし形を適切な合成モードで重ねる。暗色下敷きを加算用画像へ混ぜてから
`Plus` で合成すると黒が暗くならないため、下敷きと発光成分は少なくとも合成モード上は分離する。

### 4.2.2 下位の恒星画像キャッシュ (`StarRenderCache`)

`render/stars.py` の `StarRenderCache` は、所有者（通常は `SkyCompositorCache.star_render_cache`）ごとに
直近1枚の恒星画像を保持する。上位の star-surface / frame / present-frame キャッシュが外れても、
恒星入力が同じなら投影と画像生成を省略するための2段目である。scenic表示では、アイドル時の
present-frame 再生成ごとに明るい恒星パス（`vmag <= 4.0`）がこのキャッシュに命中する。

- 契約: キーが同じなら、描画結果は新規生成と画素単位で一致する。
- キーは、選別前の恒星配列（`star_index`, `alt`, `az`, `vmag`, `bv`, `size_factor`,
  `color_factor_base`）、恒星時刻、視線中心、`edge_fov_deg`、geometry、描画サイズ、
  等級の上限・下限、サイズ・明るさ・輪郭・高速モード、瞬き対象から作る。
  命中判定は等級選別・投影・BV色変換より前に行う。
- 恒星配列は `calculate_visible_stars` が読み取り専用にした不変スナップショットとして扱う。
  読み取り専用かつデータを所有する配列は同一オブジェクトかどうかで比較し、キャッシュ側が
  参照を保持するため `id` の再利用は起きない。書き込み可能な配列やビューは内容のMD5で比較する。
  生成側は書き込み可能へ戻して変更してはならない。
- `screen_positions` を指定した描画はキーに位置を含まないため、参照も保存もしない。
- 再生成時の画素書き込みとRGBA変換は Numba カーネル（`_numba_kernels.py` の `add_star_points_numba`、
  `add_star_2x2_numba`、`add_star_rects_numba`、`star_canvas_to_rgba_numba`）で行う。各カーネルは
  初めて書いた画素の番号を `touched` 配列へ記録し、RGBA変換はその画素だけを処理する。全画面の
  float32 配列を毎回なめる処理（0埋め、層の加算、クリップ、8bit化、α計算、非ゼロ探索）をなくし、
  手間を光る画素の数に比例させるためである。作業配列は `np.zeros` / `np.empty` で確保し、星が
  触れたページだけが実際に確保される。
- 加算は `float32(float64(canvas) + colour)` とし、従来の `np.add.at` と `canvas[...] += colour`
  （float32 の canvas に float64 の色）の丸めを再現する。2x2 の星は従来どおり4つのオフセットごとに
  別の作業層へ集計してから canvas へ足す。輪郭とひし形は従来の NumPy 処理のままとし、
  描いた範囲の矩形を `mark_star_rect_numba` で記録する。瞬きは既存画素を暗くするだけなので
  記録しない。旧実装との比較（通常・高速・輪郭表示・瞬き・画面端で切れる大きな星・10.5等の
  53万星）で出力はバイト単位で一致する。
- 4K の明るい星パスは約96ms→約19ms、7等の暗い星サーフェイスは約47ms→約12ms、10.5等は
  約360ms→約200msになった（画面なし環境）。下記の位置に依存しない入力の保持を加えた後、
  10.5等の位置更新ごとの描画は約170msである。残る時間の大半は全星の投影（約70ms）と、
  画素位置への丸め・はみ出し判定・大きさ別の振り分けといった位置に依存する NumPy 処理である。
- Numba の初回コンパイル（キャッシュなしで約1.1秒）が最初の描画で GUI を止めないよう、
  ウィンドウ初期化時に `warm_up_star_kernels()` をワーカーで実行する。
- 位置に依存しない描画入力（等級による選択、B−V色、描画サイズ、明るさ、面積比）は
  `_star_style_arrays` が保持する（パラメータの組ごとに最大3件。通常は暗い星と明るい星の2件）。入力は星表の
  `star_index`・`vmag`・`bv`・`size_factor`・`color_factor_base` と、基準サイズ・明るさ倍率・
  輪郭表示と拡大率・等級の上下限である。15秒ごとの位置更新では星表の配列オブジェクトが
  作り直されるため、同一性ではなく内容（`np.array_equal`、B−V の NaN は等しいとみなす）で比較する。
  等級の上限・星の大きさ・明るさは CLI 指定だけで実行中に変わらないため、再計算は起動後の
  最初の描画と、輪郭表示モードでのウィンドウサイズ変更時に限られる（輪郭の拡大率が円の大きさに
  従うため）。キャッシュは比較用に入力配列への参照も持つ。10.5等で位置更新1回あたり約27ms短縮した。

表示tickや表示位置を持つ軽量オーバーレイの再描画要求では、`request_client_update()` を使って Qt の repaint を予約する。
これは worker の sky snapshot 完了通知とは別の経路であり、Qt のイベントループによる要求の
集約を許容する。現在の `present-frame` cache を再利用する場合は、表示時刻や表示状態を表す既存のcache keyを使い、古いオーバーレイ画像を返さないようにする。

### 4.3 レイヤー状態キャッシュ

各 overlay state は、描画に必要な最新データを保持する。

- `CloudImageState`
  - cloud image、missing mask、alt/az grid、coverage ratio、banner を保持する。
- `TerrainHorizonState`
  - 地形地平線の profile、二次稜線、サンプル列、ground elevation を保持する。
- `WaterOverlayState`
  - sea-level / DEM の点列、現在の active dots、banner を保持する。
- `SatelliteState`
  - 軌道要素由来の records と更新時刻を保持する。
- `AircraftState`
  - 短命な航空機 snapshots と時刻を保持する。
- `TropicalCycloneState`
  - ストーム snapshot 群、更新期限、ソース情報を保持する。

これらの state は、次の描画時に再利用される「入力キャッシュ」であり、毎回ゼロから描画するための中間結果ではない。

### 4.4 原子的 publish を狙う入力束ね

将来的に atomic 化を採る場合は、次の考え方が自然である。

- 1 回の描画で使う入力を `render_generation` あるいは同等の単一世代 ID に束ねる。
- sky disc、cloud projection、terrain horizon、water overlay、urban outline、star table のような base frame 入力は、その世代で揃った時点でまとめて publish する。
- 検索ターゲット、ホバー、ラベルのような即応 UI オーバーレイは、base frame と別の publish 単位としてよい。
- publish 後の repaint は、その世代の入力が揃ったことを前提に 1 回だけ起こす。

ただし、この束ね方が更新ポリシーの単純化を難しくするなら、無理に導入しない。  
その場合は、単純化した更新トリガーを優先し、atomic 化は保留でよい。

## 5. cloud の更新と部分再描画

cloud はこのアプリで最も「2 段階」に分かれた更新対象である。

1. source 取得
2. 現在の視点への projection

`window_updates.py` では、source が届いた時点と projection が届いた時点を別イベントとして扱う。

- source が届いたら `cloud_state.set_source_ready(...)` を呼ぶ。
- projection が届いたら `cloud_state.set_result(...)` を呼ぶ。
- source だけある状態では、再投影のために `_request_cloud_projection_update()` を呼んでよい。
- source ready 自体は repaint の直接トリガーにしない。GUI は source 更新を state と投影要求に反映し、実際の再描画は projection 完了時または別の更新契機に任せてよい。
- すでに別の視点条件に変わっている結果は `render_generation` を見て破棄する。

Geo-satellite も同じ 2 段階を使い、source ready は raw 画像の復元や投影準備に留め、最終的な再描画は ready 側で起こしてよい。

この分離により、通信待ちと投影計算を別のキャッシュ単位で扱える。

## 6. 起動時 warm-up とキャッシュ

起動時は splash 表示中に静的レイヤーを warm-up してよい。

- DEM
- terrain horizon
- night light / ridge glow
- water overlay
- urban outline

ここでの狙いは、最初の本描画時に必要な重いキャッシュを先に埋めておくことにある。

一方で、雲、Geo-satellite 雲、航空機、人工衛星、台風・サイクロンのような動的レイヤーは、GUI 表示後に遅延開始してよい。

## 7. 失敗時の扱い

- 補助レイヤーの失敗で本体の空表示まで消さない。
- 失敗しても stale な cache が読めるなら、そのまま表示に使ってよい。
- 壊れた cache は invalid とみなし、再生成へ回す。
- 画面上の status line は、取得中、投影中、失敗、部分欠損を区別してよい。

## 8. 読み方の目安

この文書だけで全体像を追うより、次の順で読むと把握しやすい。

1. `docs/design/runtime.md`
2. `docs/design/gui-screen-update-and-cache.md`
3. `src/zstarview/gui/window_updates.py`（公開入口とスケジューラ）
4. `src/zstarview/gui/window_update_sky.py` / `window_update_cloud.py` / `window_update_overlays.py` / `window_update_status.py`
5. `src/zstarview/gui/window_render.py`
6. `src/zstarview/gui/composite.py`

## 9. 関連ファイル

- [`src/zstarview/gui/window.py`](../../src/zstarview/gui/window.py)
- [`src/zstarview/gui/window_updates.py`](../../src/zstarview/gui/window_updates.py)
- [`src/zstarview/gui/window_update_status.py`](../../src/zstarview/gui/window_update_status.py)
- [`src/zstarview/gui/window_update_sky.py`](../../src/zstarview/gui/window_update_sky.py)
- [`src/zstarview/gui/window_update_cloud.py`](../../src/zstarview/gui/window_update_cloud.py)
- [`src/zstarview/gui/window_update_overlays.py`](../../src/zstarview/gui/window_update_overlays.py)
- [`src/zstarview/gui/window_render.py`](../../src/zstarview/gui/window_render.py)
- [`src/zstarview/gui/composite.py`](../../src/zstarview/gui/composite.py)
- [`src/zstarview/gui/window_state.py`](../../src/zstarview/gui/window_state.py)
- [`src/zstarview/gui/cloud_state.py`](../../src/zstarview/gui/cloud_state.py)
- [`src/zstarview/gui/terrain_state.py`](../../src/zstarview/gui/terrain_state.py)
- [`src/zstarview/gui/water_overlay_state.py`](../../src/zstarview/gui/water_overlay_state.py)
