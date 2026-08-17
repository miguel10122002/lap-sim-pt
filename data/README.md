# Data

## `raw/estoril_overpass.json`

Raw Overpass API response: every `highway=raceway` way in the bounding box
around the Autódromo do Estoril.

**© OpenStreetMap contributors**, licensed under the
[Open Database Licence (ODbL)](https://opendatacommons.org/licenses/odbl/).

Cached so the build is reproducible offline and so results do not silently
change when someone edits the map. Refresh with:

```bash
python scripts/build_track.py --circuit estoril --refetch
```

## `estoril_centerline.csv`

Derived: the centreline resampled to a uniform 1 m arc-length grid, with
curvature. Columns:

| column | meaning |
|---|---|
| `s_m` | arc length along the lap, m |
| `x_m`, `y_m` | local metric coordinates (x East, y North) |
| `lat`, `lon` | WGS84 |
| `kappa_1pm` | signed curvature, 1/m (positive = left) |
| `segment` | name of the OSM way the point came from |

Being a derivative of OSM data, this file is also ODbL.
