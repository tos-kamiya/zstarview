# Search Objects at Startup

| Option | Description | Default |
| :----- | :---------- | :------ |
| `--search QUERY` | Resolve a named object at startup. Uses the same local-first matching as GUI `Search Objects...`; ISS uses the app-side current position first and fails instead of falling back to JPL if its current position cannot be obtained, while JPL-backed spacecraft use the JPL path and CLI/export-image JPL lookup may include major bodies and small bodies; bare `QUERY` searches by label or ID (e.g. `Ceres`, `2000001`). | |
| `--search-object QUERY` | Alias for `--search QUERY`. | |
| `--search-place QUERY` | Search for a place to view without changing the observing location. | |
| `--search-place-countrycode CODE` | Restrict place search to a country. | |
| `--search-place-lang LANG` | Place search language. | en |
| `--search label=QUERY` | Search labels only (e.g. `label=Ceres`). | |
| `--search id=QUERY` | Search IDs only (e.g. `id=2000001`). | |
| `--list` | `zstarview-export-image` only. List candidates and exit without rendering. | |

The specified view axes remain fixed; unspecified axes move as close as possible to the target. The view altitude is limited to -45 to 90 degrees. In the GUI, the search marker and label remain for three minutes; in an exported image they are drawn in the image.

GUI startup selects the first match and logs the choice. Image export reports ambiguous searches and supports `--list` for both search types. Only one search option may be supplied.

When nothing matches, the error reads `No search candidates found for 'QUERY'`. When Nominatim or JPL Horizons cannot be reached and the result is unknown, it reads `Search for 'QUERY' could not be completed:` followed by the reason.
