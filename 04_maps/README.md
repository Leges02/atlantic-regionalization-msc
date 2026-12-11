# Maps

All 13 maps of the thesis are made in two steps: **ArcGIS Pro** exports the map frames without legends,
**Affinity Publisher** adds legends, labels and panel letters and exports the final figure.

## 1. Map frames in ArcGIS Pro (`arcgis/`)

| File | Content |
|---|---|
| `make_mapframes_for_affinity.py` | Builds one layout per map and exports it as PNG (300 dpi) to `arcgis/exports/` |
| `thesis_maps_input_v2.gpkg` | Input layers (EBSAs, EEZ, grid cells, environmental classes, terrain classes, …) |
| `classes.json`, `arcgis_colors.csv` | Class limits, labels and colours |
| `prep_arcgis.py` | Prepares the GeoPackage from the R results |
| `exports/` | Current map frames (`MAP_<figure>.png`) |

Run in ArcGIS Pro (View → Python window):

```python
exec(open(r"<path>\04_maps\arcgis\make_mapframes_for_affinity.py", encoding="utf-8").read())
```

Set `BASE` at the top of the script to the repository folder. `NUR` (= "only") selects the maps to export;
`None` exports all maps. Further inputs (SBA shapefile, study area, GEBCO) are read from the `data/` folders
in `02_analysis` (see the main README). All maps use the same extent (92° W–25° E, 62° S–78° N, WGS 84) and a
20° graticule.

## 2. Layout in Affinity Publisher (`affinity/`)

The Affinity Publisher layout files (`Fig_*.afpub`) are not part of this repository.

| File | Content |
|---|---|
| `colours_thesis.ase` | Colour palette (SBA colours from the `ColCode` field of the SBA dataset, cluster and class colours) |
| `colour_preview.png` | Preview of the palette |
| `legends/` | Legends of all maps as SVG at print size, generated with `make_legends.py` |

To update a map: select the map frame and use **Replace Image** with the new file from `arcgis/exports/`
(position and size are kept). To update a legend: open the SVG with File → Open, copy it into the `.afpub`
and place it at the position below. Do not scale the legends.

Positions in the Transform panel (mm, reference point top left):

| Figure | Document (W × H) | Map frame X / Y / W × H | Legend X / Y |
|---|---|---|---|
| Single maps (`Fig_M1`, `Fig_R_bathymetry`, `Fig_R1_*`, `Fig_R2_richness_map`, `Fig_ES50_map`, `Fig_R3_cells_map`, `Fig_R3_geomorph_map`, `Fig_R4_cluster_map`, `Fig_R4_terrain_map`) | 160 × 210 | 6.6 / 2.0 / 146.8 × 172.0 | 6.6 / 177.5 |
| `Fig_M2_EBSA_SBA`, panel a / b | 160 × 113.5 | 2.0 or 81.0 / 2.0 / 77.0 × 88.5 | 2.0 or 81.0 / 93.0 |
| `Fig_A_cluster_maps_k5_k6`, panel a / b | 160 × 121.6 | 2.0 or 81.0 / 2.0 / 77.0 × 88.5 | 2.0 or 81.0 / 93.0 |
| `Fig_R3_env_maps`, panels a, c, e (left) | 160 × 176.6 | 1.0 / 1.0, 60.2, 119.5 / 50.0 × 56.1 | 52.0 / 1.0, 60.2, 119.5 |
| `Fig_R3_env_maps`, panels b, d, f (right) | 160 × 176.6 | 81.0 / 1.0, 60.2, 119.5 / 50.0 × 56.1 | 132.0 / 1.0, 60.2, 119.5 |

Export: File → Export → PNG, width **1890 px** (= 300 dpi at 16 cm), pixel format RGB 8 bit, ICC profile
sRGB, to `03_thesis/MA_Latex_final/figures/` with the same file name. The empty space below the legends is
trimmed in LaTeX (`trim` option of `\includegraphics`).

## Legend conventions

Unit in the title, numbers only in the classes ("Depth (m)", "500–1,000"); counts as "n = …"; titles 8 pt
regular, entries 7 pt, Arial; colour boxes 4.5 × 2.9 mm with a thin grey outline so that light classes stay
visible; black text.
