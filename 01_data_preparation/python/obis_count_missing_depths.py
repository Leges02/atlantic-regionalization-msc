
from pathlib import Path

import duckdb
import geopandas as gpd
import numpy as np
from shapely import contains_xy

# --------------------------------------------------
# PFADE
# --------------------------------------------------

DATA_DIR = Path(
    r"Z:\temp\OBIS_Atlantik_complete\daten"
)

SHAPEFILE = Path.home() / "Documents/masterthesis/data/atlantic_ocean.shp"

BATCH_SIZE = 100_000

# --------------------------------------------------
# ATLANTIK-SHAPEFILE LADEN
# --------------------------------------------------

print("Loading Atlantic shapefile ...", flush=True)

atlantic = gpd.read_file(SHAPEFILE)

if atlantic.crs is None:
    raise ValueError(
        "The Atlantic shapefile has no defined CRS."
    )

atlantic = atlantic.to_crs("EPSG:4326")

# Merge all parts into one geometry
atlantic_geometry = atlantic.geometry.union_all()

print("Atlantik-Shapefile geladen.", flush=True)

# --------------------------------------------------
# FIND PARQUET FILES
# --------------------------------------------------

files = sorted(DATA_DIR.rglob("*.parquet"))

if not files:
    raise FileNotFoundError(
        f"No Parquet files found: {DATA_DIR}"
    )

print(f"Parquet files found: {len(files):,}")

# --------------------------------------------------
# ZAEHLER
# --------------------------------------------------

total_bbox = 0
missing_bbox = 0

total_atlantic = 0
missing_atlantic = 0

con = duckdb.connect()

# --------------------------------------------------
# PROCESS FILES ONE BY ONE
# --------------------------------------------------

try:
    for index, file in enumerate(files, start=1):

        reader = con.execute(
            """
            SELECT longitude, latitude, depth
            FROM read_parquet(?)
            """,
            [str(file)]
        ).to_arrow_reader(batch_size=BATCH_SIZE)

        for batch in reader:

            longitude = np.asarray(
                batch.column("longitude").to_pylist(),
                dtype=float
            )

            latitude = np.asarray(
                batch.column("latitude").to_pylist(),
                dtype=float
            )

            depth = np.asarray(
                batch.column("depth").to_pylist(),
                dtype=float
            )

            valid_coords = (
                np.isfinite(longitude)
                & np.isfinite(latitude)
            )

            missing_depth = np.isnan(depth)

            total_bbox += len(depth)
            missing_bbox += int(missing_depth.sum())

            # Check only valid coordinates
            lon_valid = longitude[valid_coords]
            lat_valid = latitude[valid_coords]

            # Points inside the Atlantic shapefile
            inside = contains_xy(
                atlantic_geometry,
                lon_valid,
                lat_valid
            )

            total_atlantic += int(inside.sum())

            missing_atlantic += int(
                missing_depth[valid_coords][inside].sum()
            )

        if index % 100 == 0 or index == len(files):
            print(
                f"{index:,}/{len(files):,} files | "
                f"Atlantik: {total_atlantic:,} | "
                f"without depth: {missing_atlantic:,}",
                flush=True
            )

finally:
    con.close()

# --------------------------------------------------
# RESULT
# --------------------------------------------------

print("\n========== RESULT ==========")

print(f"Bounding box total: {total_bbox:,}")
print(f"Bounding box without depth: {missing_bbox:,}")

print(f"Atlantic total:          {total_atlantic:,}")
print(f"Atlantic without depth:  {missing_atlantic:,}")

if total_atlantic:
    percentage = missing_atlantic / total_atlantic * 100
    print(f"Share without depth:     {percentage:.2f} %")

print("==============================")
