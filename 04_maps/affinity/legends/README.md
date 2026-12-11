# Map legends

Legends of all thesis maps as SVG at print size (mm), for use in the Affinity Publisher layouts
(`Fig_*.afpub`, not included in this repository). `legends_overview.png` shows all legends at a glance.

## Conventions

- **SBA colours** from the `ColCode` field of the SBA dataset (Schumacher et al. 2022); entries "SBA I" … "SBA IX",
  as in the R figures.
- **Cluster C1 brown** (#8C510A) in the cluster map and for k = 5/6.
- **Unit in the title, numbers only in the classes**: "Depth (m)", "Temperature (°C)", "Relief (m)", "Share … (%)",
  "log₁₀ POC flux (g C m⁻² d⁻¹)", "log(1 + slope) (slope in °)".
- **Counts as "n = …"**.
- **Titles 8 pt regular**, entries 7 pt, Arial.
- **All colour boxes with a thin grey outline**, so that light classes (SBA IX, "No eligible records") stay visible.

## Inserting a legend in Affinity Publisher

1. Open the `.afpub` of the map.
2. Delete the old legend.
3. Open the matching `Legend_<figure>.svg` with **File → Open** (not "Place", otherwise it cannot be edited),
   then Ctrl+A, Ctrl+C.
4. In the `.afpub`: Ctrl+V and enter X/Y from the table below in the Transform panel (reference point top left).
   **Do not scale** – the SVG already has print size.
5. Check that "₁₀", "⁻¹", "µ" and "°" are displayed correctly; otherwise set the font of these text frames to Arial.
6. Export as PNG, 1890 px wide, to `03_thesis/MA_Latex_final/figures/` with the same file name.

Fig_M2, Fig_A and Fig_R3_env_maps have one legend per panel (`_a`, `_b`, … `_f`).

## Positions (Transform panel, top left, mm)

| Layout | Legend | X | Y |
| --- | --- | --- | --- |
| Single maps (160 × 210) | all | 6.6 | 177.5 |
| Fig_M1_study_area | one-line legend | 6.6 | 177.5 |
| Fig_M2, Fig_A (2 panels) | a / b | 2.0 / 81.0 | 93.0 |
| Fig_R3_env_maps | left a, c, e / right b, d, f | 52.0 / 132.0 | 1.0 / 60.2 / 119.5 |

Rule: each legend is aligned with the left edge of its map frame. The full list of positions is in `04_maps/README.md`.

## Regenerating

If classes or labels change, edit the values in `make_legends.py` and run `python make_legends.py .`
(requires Python with Pillow and Arial or Liberation Sans).
