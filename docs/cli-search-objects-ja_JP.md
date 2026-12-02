# 起動時の対象検索

| オプション | 説明 | デフォルト |
| :--- | :--- | :--- |
| `--search QUERY` | 起動時に対象を解決します。GUI の `対象検索...` と同じ local-first 検索を使い、ISS はアプリ側の現在位置を優先し、ISS として認識されたのに現在位置を取得できない場合はエラーにして JPL へはフォールバックしません。JPL-backed spacecraft は JPL 経路を使い、CLI / export-image 側の JPL 解決は major body / small body を含めてもよいです。`=` がなければラベルまたは ID で検索します（例: `Ceres`, `2000001`）。 | |
| `--search-object QUERY` | `--search QUERY` の別名です。 | |
| `--search-place QUERY` | 観測地点を変えずに、表示する場所を検索します。 | |
| `--search-place-countrycode CODE` | 場所検索を国コードで制限します。 | |
| `--search-place-lang LANG` | 場所検索の言語です。 | en |
| `--search label=QUERY` | ラベルだけを検索します（例: `label=Ceres`）。 | |
| `--search id=QUERY` | ID だけを検索します（例: `id=2000001`）。 | |
| `--list` | `zstarview-export-image` 専用です。候補を表示して終了します。 | |

指定した視線の軸は固定し、未指定の軸は対象に最も近くなるように調整します。視線の高度は -45〜90 度に制限されます。GUI では検索結果のマーカーとラベルを3分間表示し、画像出力では画像に描画します。

GUI 起動時は先頭候補を選び、選択結果をログに表示します。画像出力では複数候補をエラーにし、どちらの検索でも `--list` で候補を確認できます。検索オプションは1つだけ指定できます。

一致する候補がない場合は `No search candidates found for 'QUERY'` と表示します。Nominatim や JPL Horizons に接続できず結果がわからない場合は、`Search for 'QUERY' could not be completed:` に続けて理由を表示します。
