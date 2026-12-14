# Environmental and Geomorphological Regionalization of the Atlantic Ocean

Code and derived data for an MSc thesis (MSc Biology, University of Hamburg, 2026).

The thesis uses 472,626 deep-sea benthic occurrence records (≥ 500 m) from GBIF and OBIS to study how
environmental and geomorphological conditions structure benthic biodiversity in the Atlantic, and how well
existing and newly derived spatial units of the seafloor reflect it.

| | Research question |
|---|---|
| RQ1 | How well are the deep-sea portions (≥ 500 m) of Atlantic EBSAs beyond national jurisdiction represented by available benthic occurrence data, and how does species richness vary among them after accounting for differences in sampling effort and completeness? |
| RQ2 | How do benthic diversity and community composition differ among Atlantic Seabed Areas characterized by distinct environmental and geomorphological conditions? |
| RQ3 | Which environmental and geomorphological gradients are associated with Atlantic benthic diversity and community composition? |
| RQ4 | Which spatially coherent environmental and geomorphological regions emerge from multivariate clustering of the Atlantic seafloor, and how do these regions correspond to existing Seabed Areas and to observed patterns of benthic biodiversity? |

EBSA = Ecologically or Biologically Significant Marine Area; Seabed Areas (SBAs) after Schumacher et al. (2022).

This repository contains all scripts for data preparation, analysis and figures, the derived result tables
and the map layouts. The thesis text itself is not included. Input files larger than 100 MB are not included
(see [Input data](#input-data)).

## Repository structure

| Folder | Content |
|---|---|
| `01_data_preparation/` | Download and preparation of GBIF and OBIS records up to the final dataset (472,626 records) |
| `01_data_preparation/python/` | Parquet → MariaDB, benthic family filter, GEBCO depth check, WoRMS matching, merging, export; `WORKFLOW.md` describes the order of steps |
| `01_data_preparation/R/` | GBIF and OBIS queries, GEBCO depth plausibility check, duplicate check |
| `01_data_preparation/sql/` | MariaDB queries, including the counts for the filtering flowchart |
| `02_analysis/` | Analyses for RQ1–RQ4 and the geomorphology part (`RQ5_geomorphology`); `run_all_analyses.py` runs all steps in order (about 7.6 h) |
| `02_analysis/Rscripts/` | `RQ_final_figures.R` and `RQ_extra_figures.R` (all R figures and tables), `colours_R.R` (SBA and cluster colours) |
| `04_maps/arcgis/` | ArcGIS Pro script that exports the map frames, class definitions, colours and the input GeoPackage |
| `04_maps/affinity/` | Colour palette (`.ase`) and map legends (`legends/`); the Affinity Publisher layout files are not included |

## Running the analyses

1. **Data preparation** (`01_data_preparation`): see `python/WORKFLOW.md`
   (raw records → benthic families → ≥ 500 m and GEBCO check → WoRMS → removal of duplicates).
   The scripts use a local MariaDB database. Passwords are never stored in the code: they are requested at
   start-up (`getpass`) or read from the environment variable `BENTHOS_DB_PASSWORD`. GBIF credentials are read
   from the environment variables `GBIF_USER`, `GBIF_PWD` and `GBIF_EMAIL`.
2. Place the final dataset `atlantic_benthos.csv` and the input layers listed below in the `data/` folders of
   `02_analysis`.
3. Run `python 02_analysis/run_all_analyses.py`. The script checks that all RQ folders use the same dataset
   (472,626 rows) and writes one log file per step.
4. Run `02_analysis/Rscripts/RQ_final_figures.R`, then `RQ_extra_figures.R`. All figures and tables are
   written to `02_analysis/figures_final`.
   For the maps `Fig_R1_data_density_map`, `Fig_R3_cells_map` and `Fig_R4_cluster_map`, `RQ_final_figures.R`
   writes only drafts; the PNG versions in `figures_final` are the final layouts from ArcGIS Pro and Affinity
   Publisher (`04_maps`).

| Step | Script | Output |
|---|---|---|
| RQ1 | `RQ1/RQ1_EBSA_representation.R` | `RQ1/results/RQ1` |
| RQ2 | `RQ2/RQ2_H2_Benthic_Differentiation.R`, `RQ2_iNEXT_estimateD.R`, `RQ2_SBA_sensitivity_MIN1.R`, `RQ2_ES50_per_cell.R` | `RQ2/results/…` |
| RQ3 | `RQ3/RQ3_environment_biodiversity.R` (bottom-gap filter 500 m and 1000 m) | `RQ3/results/RQ3`, `RQ3/results/RQ3_gap1000` |
| RQ4 | `RQ4/RQ4_regions_validation.R` (bottom-gap filter 500 m and 1000 m) | `RQ4/results/RQ4`, `RQ4/results/RQ4_gap1000` |
| Geomorphology (part of RQ3 and RQ4) | `RQ5_geomorphology/RQ5_Geomorphology.R`, `RQ_export_for_GIS.R` | `RQ5_geomorphology/results`, `results_gap1000` |
| Figures | `Rscripts/RQ_final_figures.R`, `RQ_extra_figures.R` | `figures_final` |

**Software:** R 4.6.1 (main packages vegan 2.7-6, iNEXT 3.0.2, sf 1.1-3, MASS 7.3-65, ggplot2), Python 3 with
MariaDB and DuckDB, ArcGIS Pro 3 and Affinity Publisher. The exact package versions of each run are stored in
the `sessionInfo.txt` files in the result folders.

## Input data

These files are not part of the repository because of their size or licence. Download them from the original
sources and place them in the folders below `02_analysis`.

| Folder | Files | Source |
|---|---|---|
| `RQ1/data` | `atlantic_benthos.csv`, `GEBCO_2026.nc`, `EBSA_Atlantic_2026.*`, `EEZ_land_union_v4_202410.*` | own preparation (this repository); GEBCO Compilation Group 2026; CBD EBSA repository; Marine Regions |
| `RQ2/data` | `atlantic_benthos.csv`, `AtlanticSeabedAreas_WGS84.*` | own preparation; Schumacher et al. 2022, [doi:10.1594/PANGAEA.946690](https://doi.org/10.1594/PANGAEA.946690) |
| `RQ3/data` | `atlantic_benthos.csv`, `GEBCO_2026.nc`, `woa23_all_o00_01.nc`, `woa23_decav91C0_t00_01.nc`, `fluxglobdat.mat`, `atlantic_polygon.*`, `AtlanticSeabedAreas_WGS84.*` | GEBCO; World Ocean Atlas 2023 (temperature, oxygen); POC flux after Lutz et al. 2007; study area (IHO Sea Areas, dissolved); SBAs |
| `RQ4/data` | as `RQ3/data`, plus `RQ3_RQ4_environment_1deg.csv` | |
| `data/Harris2014` | all shapefiles of the global seafloor geomorphic features map | Harris et al. 2014 (GRID-Arendal / Blue Habitats) |

`*` means all files that belong to a shapefile (`.shp`, `.shx`, `.dbf`, `.prj`, `.cpg`, …).
The raw occurrence data come from a GBIF occurrence download of 19 October 2026
([doi:10.15468/dl.869baj](https://doi.org/10.15468/dl.869baj)) and the OBIS full occurrence export (AWS Open Data
Registry, bucket `obis-open-data`, accessed 30 October 2026).
The final occurrence dataset (`atlantic_benthos.csv`, about 200 MB) is available from the author on request.

## Citation

If you use this code or the derived data, please cite:

> Leges02 (2026). *Code and derived data for: Environmental and geomorphological regionalization of the
> Atlantic Ocean (MSc thesis)* (Version 1.0.0). GitHub. https://github.com/Leges02/atlantic-regionalization-msc

Citation metadata are also provided in `CITATION.cff`.

## Licence

The code is released under the MIT Licence (`LICENSE`). Third-party data keep the licences of their original
sources.
