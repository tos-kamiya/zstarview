# 画像エクスポートの水面データ取得エラー表示

実装済み（2026-12-24）。対象は `zstarview-export-image` が水面レイヤーに必要な内陸水域ポリゴンの取得に失敗し、画像出力を中止する場合。

## 背景

Jungfraujoch のスケジュール実行と手動実行の両方で、`Export layer unavailable: water (The read operation timed out)` が記録された。このメッセージからは、どの取得先に何を問い合わせたかを特定できなかった。

## 停止時の表示

| 項目 | 表示する値 |
| --- | --- |
| `Place` | `-p` に渡された地点名。例では `Jungfraujoch` |
| `API URL` | 実際にアクセスした API エンドポイントの URL。クエリ文字列は省く |
| `Data type` | `Inland water polygons (OpenStreetMap)` |
| `Query area (S, W, N, E)` | 実際のリクエストに含めた境界座標。南緯側、西経側、北緯側、東経側の順 |
| `Error` | 取得処理で発生したエラーの内容 |

表示例。境界座標は説明用のプレースホルダー。

```text
Could not fetch data required for image export.
  Place: Jungfraujoch
  API URL: https://overpass-api.de/api/interpreter
  Data type: Inland water polygons (OpenStreetMap)
  Query area (S, W, N, E): <actual bounding box>
  Error: The read operation timed out
Image export stopped.
```

端末・ログ向けの定型文は ASCII とする。URL や例外メッセージに認証情報が含まれる場合は表示前に除く。通常のエラー表示では Overpass クエリ全文を省く。

## 実装時の確認事項

- [水域ポリゴンの取得処理](../src/zstarview/water_overlay.py)で実際の URL と境界座標を取得エラーに紐付け、[画像出力側](../src/zstarview/cli/export_image.py)で地点引数とあわせて出力する。
- Overpass 応答の読み取りタイムアウトを再現し、出力停止時に上記の項目が揃うことを確認する。
- 水面レイヤーの別処理が失敗した場合は、その処理で確認できた情報を表示する。Overpass の取得情報は、実際にその通信で失敗した場合に限って表示する。
- キャッシュで復旧した場合は既存の処理を継続する。`--allow-partial-data` で画像を出力できる場合は停止メッセージを出さない。
