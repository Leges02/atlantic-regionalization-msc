"""GEBCO 2026: read-only source, resumable per-record bathymetry extraction.

Install: pip install mariadb rasterio numpy
The original atlantic_benthos_combined table is never modified.
"""
import getpass
import math
import time
from pathlib import Path

import mariadb
import rasterio

NC_PATH = Path.home() / "Documents/masterthesis/data/GEBCO_2026.nc"
DATABASE = "masterthesis"
SOURCE = "atlantic_benthos_combined"
TARGET = "atlantic_benthos_gebco_lookup"
BATCH_SIZE = 10000


def open_gebco(path):
    ds = rasterio.open(str(path))

    if ds.subdatasets:
        options = [
            s for s in ds.subdatasets
            if s.lower().split(':')[-1] in ('elevation', 'z')
        ]

        if not options:
            options = [
                s for s in ds.subdatasets
                if 'elevation' in s.lower()
            ]

        if not options:
            raise RuntimeError(
                f"GEBCO variable not found. Available: {ds.subdatasets}"
            )

        sub = options[0]
        ds.close()
        ds = rasterio.open(sub)

    # Check that there is exactly one raster band
    if ds.count != 1:
        ds.close()
        raise RuntimeError("Expected exactly one elevation band.")

    # GEBCO 2026 has a geographic CRS,
    # but no explicit EPSG:4326 code.
    if ds.crs is None or not ds.crs.is_geographic:
        ds.close()
        raise RuntimeError(
            "GEBCO raster does not use geographic coordinates."
        )

    # Check global raster limits
    bounds = ds.bounds

    if not (
        abs(bounds.left + 180) < 0.01
        and abs(bounds.right - 180) < 0.01
        and abs(bounds.bottom + 90) < 0.01
        and abs(bounds.top - 90) < 0.01
    ):
        ds.close()
        raise RuntimeError(
            f"Unexpected GEBCO raster bounds: {bounds}"
        )

    print("GEBCO raster validation successful.")
    print(f"Dimensions: {ds.width} x {ds.height}")
    print(f"Resolution: {ds.res}")
    print(f"Bounds: {ds.bounds}")
    print(f"NoData: {ds.nodata}")

    return ds


def create_target(cur):
    cur.execute(f"""
        CREATE TABLE IF NOT EXISTS `{TARGET}` (
            `record_id` BIGINT UNSIGNED NOT NULL PRIMARY KEY,
            `gebco_elevation_m` DOUBLE NULL,
            `seafloor_depth_m` DOUBLE NULL,
            `qc_status` VARCHAR(40) NOT NULL
        ) ENGINE=InnoDB DEFAULT CHARSET=utf8mb4
    """)


def extract_batch(ds, rows):
    unique = {}
    coords = []
    for record_id, lon_raw, lat_raw in rows:
        try:
            lon = float(lon_raw)
            lat = float(lat_raw)
            if not math.isfinite(lon) or not math.isfinite(lat) or not (-180 <= lon <= 180 and -90 <= lat <= 90):
                raise ValueError("Invalid coordinates")
            key = (lon, lat)
            if key not in unique:
                unique[key] = None
                coords.append(key)
        except (ValueError, TypeError):
            continue

    for xy, val in zip(coords, ds.sample(coords, masked=True)):
        pixel = val[0]
        if hasattr(pixel, 'mask') and bool(pixel.mask):
            unique[xy] = (None, None, 'nodata')
        else:
            z = float(pixel)
            if not math.isfinite(z) or (ds.nodata is not None and z == ds.nodata):
                unique[xy] = (None, None, 'nodata')
            elif z >= 0:
                unique[xy] = (z, None, 'land_or_sea_level')
            else:
                unique[xy] = (z, -z, 'ocean')

    output = []
    for record_id, lon_raw, lat_raw in rows:
        try:
            key = (float(lon_raw), float(lat_raw))
            z, depth, status = unique.get(key, (None, None, 'invalid_coordinates'))
        except (ValueError, TypeError):
            z, depth, status = None, None, 'invalid_coordinates'
        output.append((record_id, z, depth, status))
    return output


def main():
    if not NC_PATH.is_file():
        raise FileNotFoundError(NC_PATH)
    password = getpass.getpass('MariaDB password: ')
    conn = mariadb.connect(host='localhost', port=3306, user='root', password=password,
                           database=DATABASE, autocommit=False)
    cur = conn.cursor()
    try:
        cur.execute(f"SHOW COLUMNS FROM `{SOURCE}`")
        names = {row[0] for row in cur.fetchall()}
        if not {'id', 'longitude', 'latitude'} <= names:
            raise RuntimeError('Expected source columns: id, longitude, latitude')
        cur.execute(f"SHOW INDEX FROM `{SOURCE}` WHERE Key_name = 'PRIMARY'")
        if not cur.fetchone():
            raise RuntimeError('Source id must have a PRIMARY KEY for efficient pagination')
        create_target(cur)
        conn.commit()
        cur.execute(f"SELECT COALESCE(MAX(record_id),0) FROM `{TARGET}`")
        last_id = int(cur.fetchone()[0])
        print(f'Resuming after source id {last_id:,}')
        start = time.monotonic()
        with open_gebco(NC_PATH) as ds:
            while True:
                cur.execute(f"""SELECT `id`, `longitude`, `latitude`
                    FROM `{SOURCE}` WHERE `id` > ? ORDER BY `id` LIMIT ?""",
                    (last_id, BATCH_SIZE))
                rows = cur.fetchall()
                if not rows:
                    break
                output = extract_batch(ds, rows)
                cur.executemany(f"""INSERT INTO `{TARGET}`
                    (`record_id`, `gebco_elevation_m`, `seafloor_depth_m`, `qc_status`)
                    VALUES (?, ?, ?, ?)""", output)
                conn.commit()
                last_id = rows[-1][0]
                print(f'Committed through id {last_id:,}; elapsed {(time.monotonic()-start)/60:.1f} min', flush=True)
        print('Finished GEBCO extraction.')
    finally:
        cur.close()
        conn.close()


if __name__ == '__main__':
    main()
