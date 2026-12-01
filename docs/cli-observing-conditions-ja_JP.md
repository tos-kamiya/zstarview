# 観測条件

| オプション | 説明 | デフォルト |
| :--- | :--- | :--- |
| `-p`, `--place QUERY` | OpenStreetMap Nominatim で地名・駅名・施設名を検索し、最上位候補を観測地点として使います。位置引数 `location` とは併用できません。 | |
| `--place-countrycode CODE` | `--place` の検索対象国を ISO 3166-1 alpha-2 形式の国コード（例: `jp`）で制限します。 | |
| `--place-lang LANG` | `--place` の検索結果に対して Nominatim へ送る `Accept-Language` です。 | `en` |
| `--timezone TZ` | 解決された観測地点のタイムゾーンを上書きして、`--datetime` の既定タイムゾーンと画面表示に使います。`JST`、`Asia/Tokyo`、`UTC+9` などを受け付けます。 | |
| `-H`, `--hours HOURS` | 現在時刻に加算する時間数を指定します。※1 | `0` |
| `-D`, `--days DAYS` | 現在時刻に加算する日数を指定します。※1 | `0` |
| `--datetime "YYYY-MM-DD HH[:MM[:SS]] [TZ]"` | 絶対的な日時を指定します。時刻は `HH`、`HH:MM`、`HH:MM:SS` のいずれでも指定でき、タイムゾーン省略時は UTC 扱いです。※1 | |
| `-Z`, `--view-center-az VIEW_CENTER_AZ` | 表示中心の方位角を指定します（度数または方位記号）。 | `180` |
| `-A`, `--view-center-alt VIEW_CENTER_ALT` | 表示中心の高度角を指定します（90=天頂、0=地平線）。 | `5` |
| `--edge-fov-deg DEGREES` | 描画円の半径に対応する角距離です。指定範囲は 30°〜135° です。 | `90` |
| `-v`, `--vertical-fov-deg DEGREES\|auto` | 横長表示で、視線中心から上辺中央までの角距離です。数値は 30° 以上かつ `--edge-fov-deg` 以下です。`auto` は `--edge-fov-deg` と同じ値を使います。 | `auto` |
| `--content-fov-deg DEGREES` | 描画対象を保持する角距離です。指定範囲は 30°〜160° で、`--edge-fov-deg` 以上にします。一部の描画処理では 127° が上限です。 | `--edge-fov-deg` + 25° |
| `--height-add-m METERS` | 観測基準の上に追加する高さをメートルで指定します。既定の追加高さ `1.7` を置き換えます。この `1.7m` は、立っている観測者の目線高さの目安です。タワーや山のビューポイント自体の高さ・標高とは別に扱われます。 | `1.7` |
| `-B`, `--use-building-top` | 解決地点の約 5m 以内に建物が見つかった場合、その建物の最も高い頂部を観測基準として使います。 | off |


#### 表示中心オプションについて

`-Z`（方位角）と `-A`（高度角）のオプションで、画面の表示中心を指定できます。

デフォルトでは `-Z 180`（南向き）、`-A 5`（地平線から 5° 上）で、南の地平線付近の空を見る表示になります。`-A 90` を指定すると、画面下が南、画面左が東で、天頂を見上げたような円形の表示になります。

例えば、`-Z 90`（東向き）および `-A 25`（高度 25°、地平線から 25° 上）を指定すると、東の空を見上げる視野が生成されます。

方位角は度数または方位記号（大小区別なし）で指定できます。
例: `-Z E`, `-Z ne`, `-Z SSW`（202.5°）。
（対応表: 0=N, 90=E, 180=S, 270=W。N, NNE, NE, ENE, E, ESE, SE, SSE, S, SSW, SW, WSW, W, WNW, NW, NNW を受け付けます）

ウィンドウのサイズ変更中も、視点操作時と同じ簡略表示モードを使い、応答性を保ちます。

#### 縦画角とウィンドウの縦横比

例えば `zstarview -A 5 -v 60` では、横長表示の上辺中央が高度 65° に対応します。ウィンドウサイズを指定・復元しなければ、既定のエッジ画角 90° では初期ウィンドウが 600×400 になります。リサイズ後は **Restore Aspect Ratio** で画角に合った縦横比に戻せます。起動ダイアログの **View → Vertical FOV** からも設定できます。

#### `--place` の挙動

`--place` は、通常の offline-first な `location` 引数とは別の、明示的な online resolver 経路です。

- アプリは Nominatim へ 1 回だけ検索リクエストを送り、候補を importance 順で扱います。
- 起動時に対話選択は行わず、最上位候補を自動で使います。
- 候補が複数ある場合も最上位候補を使い、候補一覧はターミナルへ出力します。
- GUI の地点表示には、Nominatim が返した長い地名をそのまま表示します。
- 採用した結果は設定へ保存され、次回起動時は Nominatim へ再問い合わせせず再利用します。

#### タワー名入力

Wikidata 由来の同梱タワー/展望地点データから起動することもできます。

* 例:
  * `Tokyo Skytree`
  * `t/Tokyo Skytree`（タワー明示指定）
  * `Tsutenkaku`（`Tsūtenkaku` の ASCII 代替表記）
  * `Tokyo Tower`
  * `wikidata:Q57965`
* タワー名を使った場合、そのタワーの構造物高またはビューポイント高が基準観測点として使われます。
* `--height-add-m` は、その基準観測点に加える高さだけを指定します（既定値 `1.7m`）。タワー自体の高さは置き換えません。
* ダイアクリティカルマーク付き名称についても ASCII の代替表記で解決できます。
* 画面上の地点情報では、タワービューポイントに対して `Height: ground ..., building ..., add ...` を表示することがあります。

例:

```bash
zstarview "Tokyo Skytree"
zstarview "Tokyo Tower" --height-add-m 150
```

#### タワー名と `--place` の違い

* 同梱のタワー/展望地点データにある名前、たとえば `Tokyo Skytree` を指定すると、データに登録されたタワー高が使われます。現在のデータでは東京スカイツリーは 634m なので、既定の `1.7m` を足した最終表示は `635.7m` になります。
* `--place "東京スカイツリー"` は同じ文字列を Nominatim で地名検索するだけなので、タワーデータの高さは使われず、地表地点として扱われます。
* `--place` を使ったままタワー相当の見え方にしたい場合は、`--height-add-m` で高さを手動指定します。たとえば `--place "東京スカイツリー" --height-add-m 635.7` とすると、タワー指定に近い表示にできます。
* 同梱データにない建物でも、`--height-add-m` を使えば手動で見たい高さを指定できます。

<table>
  <tr>
    <td align="center" width="33%"><img src="images/screenshot-from-tokyoskytree.png" alt="同梱タワー名の例: 東京スカイツリー" width="100%" /></td>
    <td align="center" width="33%"><img src="images/screenshot-from-tokyoskytree-2.png" alt="地名検索の例: --place \"東京スカイツリー\"" width="100%" /></td>
    <td align="center" width="33%"><img src="images/screenshot-from-tokyoskytree-3.png" alt="手動高さの例: --place \"東京スカイツリー\" --height-add-m 635.7" width="100%" /></td>
  </tr>
  <tr>
    <td align="center">同梱タワー名</td>
    <td align="center">`--place` 検索</td>
    <td align="center">`--place` + 手動高さ</td>
  </tr>
</table>

#### 脚注

※1 `--hours`、`--days`、`--datetime` でリアルタイムではない星空を表示した場合、雲、航空機、人工衛星は描画されません。

#### 山名入力

同梱の山ビューポイントデータから起動することもできます。

* 例:
  * `Mount Fuji`
  * `m/Mount Fuji`（山明示指定）
  * `Aconcagua`
  * `Snezka`（`Sněžka` の ASCII 代替表記）
  * `wikidata:Q39231`
* 山名を使った場合、山頂ビューポイントが基準観測点として使われます。
* `--height-add-m` は、その山頂ビューポイントに加える高さだけを指定します（既定値 `1.7m`）。
* 山名についても ASCII の代替表記で解決できます。
* 画面上の地点情報では、山ビューポイントに対して `Height: ground ..., add ...` を表示することがあります。

例:

```bash
zstarview "Mount Fuji"
zstarview "Snezka"
```

#### 日時指定オプションについて

`--datetime "YYYY-MM-DD HH[:MM[:SS]] [TZ]"` で絶対的な日時を指定できます。
時刻部分は「時」だけ、「時:分」、「時:分:秒」のいずれも使用可能です。
タイムゾーン（TZ）を省略した場合は、解決された観測地点のタイムゾーンを使います。`--timezone TZ` を指定した場合はそちらを優先します。

タイムゾーンは以下のいずれかの形式で指定できます:

* よく使われる略称（JST, UTC, GMT, KST, HKT, AWST, ACST, AEST, NZST, NZDT, MSK, EAT）
* IANA タイムゾーン名（例: `Asia/Tokyo`, `Europe/Moscow`）
* UTC オフセット（例: `UTC+9`, `UTC-07:30`）

例:

```bash
zstarview --datetime "2025-08-17 21:00:00 JST" Tokyo
zstarview --datetime "2025-09-12 9" Tokyo         # 9時ちょうど
zstarview --datetime "2025-09-12 09:00" Tokyo     # 9:00
zstarview --datetime "2025-09-12 9:0:0 JST" Tokyo # 9:00:00 JST
```

#### 直接座標入力

都市名の代わりに、直接座標を指定できます。

* 形式:
  * `緯度;経度`（セミコロン区切り）
  * `@緯度,経度`
  * `maps.google.com/` または `www.google.com/maps/` で始まる対応 Google Maps 共有 URL
* 例:
  * `35.68;139.76`
  * `N35.68;E139.76`
  * `-35.68;139.76`
  * `S35.68;W139.76`
  * `@35.68,139.76`
  * `https://www.google.com/maps/@35.68,139.76,17z`
  * `maps.google.com/maps/@35.68,139.76`
  * `https://www.google.com/maps/place/...!3d35.68!4d139.76...`
* 緯度は -90〜90、経度は -180〜180 の範囲でなければなりません。
* `N/S/E/W` の方向記号を使えます（数値の負号がある場合はそちらを優先）。
* 対応する Google Maps URL は、現在広く観測される共有リンク形式として `maps.google.com/` または `www.google.com/maps/` で始まるものを受け付けます。`https://` は省略できます。
* Google Maps URL では、`!3dLAT!4dLON` があればその座標を優先し、なければ `@LAT,LON` を使います。
* zoom、擬似的な高度、heading、pitch などの後続 URL 情報は無視します。
* 直接座標で起動した場合、タイムゾーンは `--place` と同様に解決された地点座標から補完します。`--timezone TZ` を指定した場合はそちらを優先します。
* 追加高さは `--height-add-m` で指定します。Google Maps URL 内の高度らしき値は使いません。

例:

```bash
zstarview "35.68;139.76"
zstarview "@35.68,139.76"
zstarview "www.google.com/maps/@35.68,139.76,17z"
zstarview "N35.68;E139.76" --datetime "2025-09-12 21 JST"
zstarview "35.68;139.76" --height-add-m 120
```

#### 脚注

※1 `--hours`、`--days`、`--datetime` でリアルタイムではない星空を表示した場合、雲、航空機、人工衛星は描画されません。
