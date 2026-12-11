import json
import os
import shutil
import sqlite3
import time
from datetime import UTC, datetime
from pathlib import Path

import boto3
import duckdb
import geopandas as gpd
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import shapely
from botocore import UNSIGNED
from botocore.config import Config

# ============================================================
# 1. SETTINGS
# ============================================================

BUCKET = "obis-open-data"
PREFIX = "occurrence/"

# Calculated automatically from the shapefile: 
LON_MIN = None
LON_MAX = None
LAT_MIN = None
LAT_MAX = None

# At most 100,000 records per Parquet file
BATCH_SIZE = 100_000

# New export folder on Z:

OUTPUT_DIR = Path(
    r"D:\OBIS\obis_atlantic_bentos_all"
)

DATA_DIR = OUTPUT_DIR / "daten"
TEMP_DIR = OUTPUT_DIR / "temp"

# New progress database on C:
STATUS_DIR = (
    Path.home()
    / "Documents"
    / "obis_atlantic_benthos_all"
)

DB_PATH = STATUS_DIR / "fortschritt.sqlite"
MANIFEST_PATH = STATUS_DIR / "quellen.json"

# DuckDB
MEMORY_LIMIT = "4GB"
THREADS = 4

# Test with 3 source files first
# Then set to None
MAX_SOURCE_FILES = None  # ZUERST TESTEN; danach None setzen

SHAPEFILE = Path.home() / "Documents/masterthesis/data/atlantic_polygon.shp"


# ============================================================
# 2. HILFSFUNKTIONEN
# ============================================================

def ausgabe(text):
    print(text, flush=True)


def zeitstempel():
    return datetime.now(UTC).isoformat()


def dauer_formatieren(sekunden):
    sekunden = int(sekunden)
    h, rest = divmod(sekunden, 3600)
    m, s = divmod(rest, 60)
    return f"{h:02d}:{m:02d}:{s:02d}"


def sql_string(value):
    return "'" + str(value).replace("'", "''") + "'"


def initialisiere_ordner():

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    TEMP_DIR.mkdir(parents=True, exist_ok=True)
    STATUS_DIR.mkdir(parents=True, exist_ok=True)

    ausgabe(f"Parquet location: {DATA_DIR}")
    ausgabe(f"Status location: {STATUS_DIR}")


# ============================================================
# 3. FORTSCHRITTSDATENBANK
# ============================================================

def initialisiere_status_db():

    db = sqlite3.connect(str(DB_PATH), timeout=30)

    db.execute("""
        CREATE TABLE IF NOT EXISTS completed_sources (
            source_key TEXT PRIMARY KEY,
            source_size INTEGER NOT NULL,
            source_etag TEXT,
            rows_saved INTEGER NOT NULL,
            batches_saved INTEGER NOT NULL,
            completed_at TEXT NOT NULL
        )
    """)

    db.commit()
    return db


def lade_abgeschlossene_quellen(db):

    rows = db.execute("""
        SELECT source_key, source_size, source_etag,
               rows_saved, batches_saved
        FROM completed_sources
    """).fetchall()

    return {
        row[0]: {
            "size": row[1],
            "etag": row[2],
            "rows": row[3],
            "batches": row[4]
        }
        for row in rows
    }


# ============================================================
# 4. S3-QUELLDATEIEN ERMITTELN
# ============================================================

def lade_quellenliste():

    if MANIFEST_PATH.exists():

        ausgabe("Loading existing S3 file list ...")

        with open(MANIFEST_PATH, "r", encoding="utf-8") as f:
            return json.load(f)

    ausgabe("Listing OBIS Parquet files on S3 ...")

    s3 = boto3.client(
        "s3",
        config=Config(signature_version=UNSIGNED)
    )

    paginator = s3.get_paginator("list_objects_v2")

    dateien = []

    for page in paginator.paginate(
        Bucket=BUCKET,
        Prefix=PREFIX
    ):

        for obj in page.get("Contents", []):

            key = obj["Key"]
            rest = key[len(PREFIX):]

            if "/" in rest:
                continue

            if not rest.endswith(".parquet"):
                continue

            dateien.append({
                "key": key,
                "size": obj["Size"],
                "etag": obj.get("ETag", "")
            })

    dateien.sort(key=lambda x: x["key"])

    temp_manifest = MANIFEST_PATH.with_suffix(".json.tmp")

    with open(temp_manifest, "w", encoding="utf-8") as f:
        json.dump(dateien, f, indent=2)

    os.replace(temp_manifest, MANIFEST_PATH)

    ausgabe(f"{len(dateien):,} source files found.")

    return dateien


# ============================================================
# 5. DUCKDB INITIALISIEREN
# ============================================================

def initialisiere_duckdb():

    con = duckdb.connect()

    con.execute("INSTALL httpfs")
    con.execute("LOAD httpfs")

    con.execute(
        f"SET memory_limit = {sql_string(MEMORY_LIMIT)}"
    )

    con.execute(f"SET threads = {THREADS}")

    con.execute("SET enable_progress_bar = true")
    con.execute("SET progress_bar_time = 1000")

    # Temporary DuckDB files on Z:
    duckdb_temp = TEMP_DIR / "duckdb"
    duckdb_temp.mkdir(parents=True, exist_ok=True)

    con.execute(
        f"SET temp_directory = "
        f"{sql_string(str(duckdb_temp))}"
    )

    # Anonymous access to public S3 data
    con.execute("""
        CREATE OR REPLACE SECRET obis_public (
            TYPE s3,
            PROVIDER config,
            KEY_ID '',
            SECRET '',
            REGION 'us-east-1'
        )
    """)

    return con


# ============================================================
# 6. SQL-ABFRAGE
# ============================================================

def lade_atlantik():
    global LON_MIN, LON_MAX, LAT_MIN, LAT_MAX

    if not SHAPEFILE.exists():
        raise FileNotFoundError(
            f"Shapefile missing: {SHAPEFILE}"
        )

    gdf = gpd.read_file(SHAPEFILE)

    if gdf.empty or gdf.crs is None:
        raise ValueError(
            "Shapefile is empty or has no CRS."
        )

    gdf = gdf.to_crs("EPSG:4326")

    def polygonteile(geom):
        if geom.is_empty:
            return []

        if geom.geom_type == "Polygon":
            return [geom]

        if geom.geom_type in ("MultiPolygon", "GeometryCollection"):
            teile = []
            for part in geom.geoms:
                teile.extend(polygonteile(part))
            return teile

        return []

    reparierte_polygone = []

    for i, geom in enumerate(gdf.geometry):
        if geom is None or geom.is_empty:
            continue

        if not geom.is_valid:
            print(f"Repariere Geometrie {i + 1} ...")
            geom = shapely.make_valid(geom)

        reparierte_polygone.extend(polygonteile(geom))

    if not reparierte_polygone:
        raise ValueError(
            "No polygon areas found in the shapefile."
        )

    geom = shapely.union_all(reparierte_polygone)

    if not geom.is_valid:
        geom = shapely.make_valid(geom)
        teile = polygonteile(geom)

        if not teile:
            raise ValueError(
                "Repair did not produce polygon areas."
            )

        geom = shapely.union_all(teile)

    if geom.is_empty or not geom.is_valid:
        raise ValueError(
            "Atlantic geometry could not be repaired."
        )

    # Automatische Bounding Box
    LON_MIN, LAT_MIN, LON_MAX, LAT_MAX = geom.bounds

    # Optimize for the repeated spatial filter
    shapely.prepare(geom)

    ausgabe(f"Shapefile geladen: {SHAPEFILE}")
    ausgabe(f"Geometrietyp: {geom.geom_type}")
    ausgabe(f"Geometry valid: {geom.is_valid}")
    ausgabe(
        f"Longitude: {LON_MIN:.5f} to {LON_MAX:.5f}"
    )
    ausgabe(
        f"Latitude: {LAT_MIN:.5f} to {LAT_MAX:.5f}"
    )

    return geom


def filtere_shapefile(table, geom):

    lon = np.asarray(
        table.column("longitude").to_pylist(),
        dtype=float
    )

    lat = np.asarray(
        table.column("latitude").to_pylist(),
        dtype=float
    )

    valid = np.isfinite(lon) & np.isfinite(lat)

    behalten = np.zeros(len(lon), dtype=bool)

    if valid.any():
        behalten[valid] = shapely.intersects_xy(
            geom,
            lon[valid],
            lat[valid]
        )

    return table.filter(pa.array(behalten))


def erstelle_sql(s3_url):
    return f"""
        SELECT
            interpreted.basisOfRecord AS basisOfRecord,
            interpreted.kingdom AS kingdom,
            interpreted.phylum AS phylum,
            interpreted.class AS "class",
            interpreted."order" AS "order",
            interpreted.family AS family,
            interpreted.genus AS genus,
            interpreted.species AS species,
            interpreted.scientificName AS scientificName,
            interpreted.aphiaID AS aphiaID,
            interpreted.taxonRank AS taxonRank,
            interpreted.coordinateUncertaintyInMeters AS coordinateUncertaintyInMeters,
            interpreted.depth AS depth,
            interpreted.individualCount AS individualCount,
            interpreted.maximumDepthInMeters AS maximumDepthInMeters,
            interpreted.minimumDepthInMeters AS minimumDepthInMeters,
            dataset_id AS dataset_id,
            interpreted.decimalLongitude AS longitude,
            interpreted.decimalLatitude AS latitude
        FROM read_parquet({sql_string(s3_url)})
        WHERE interpreted.decimalLongitude BETWEEN {LON_MIN} AND {LON_MAX}
          AND interpreted.decimalLatitude BETWEEN {LAT_MIN} AND {LAT_MAX}
          AND interpreted.kingdom = 'Animalia'
          AND (interpreted.basisOfRecord IS NULL
               OR interpreted.basisOfRecord != 'FOSSIL_SPECIMEN')
          AND (dropped IS NULL OR dropped = false)
          AND (absence IS NULL OR absence = false)
    """


# ============================================================
# 7. EINZELNE QUELLDATEI VERARBEITEN
# ============================================================

def verarbeite_quelle(
    con,
    quelle,
    index,
    gesamt_quellen,
    gesamt_zeilen_bisher,
    startzeit,
    atlantic_geometry
):

    key = quelle["key"]

    source_id = f"source_{index:07d}"

    final_dir = DATA_DIR / source_id
    work_dir = TEMP_DIR / source_id

    # Never silently overwrite
    # folders that were already released.
    if final_dir.exists():
        raise RuntimeError(
            f"Target folder exists without matching "
            f"Abschlussstatus: {final_dir}. "
            f"Please check status and data."
        )

    # Clean up incomplete attempt
    if work_dir.exists():
        shutil.rmtree(work_dir)

    work_dir.mkdir(parents=True)

    s3_url = f"s3://{BUCKET}/{key}"

    sql = erstelle_sql(s3_url)

    rows_source = 0
    batches_source = 0

    source_start = time.time()

    ausgabe("")
    ausgabe("=" * 60)
    ausgabe(f"SOURCE {index}/{gesamt_quellen}")
    ausgabe(key)
    ausgabe("=" * 60)

    try:

        reader = con.execute(sql).to_arrow_reader(
            batch_size=BATCH_SIZE
        )

        for batch in reader:

            if batch.num_rows == 0:
                continue

            table = pa.Table.from_batches([batch])
            table = filtere_shapefile(table, atlantic_geometry)
            if table.num_rows == 0:
                continue

            batch_nummer = batches_source + 1

            dateiname = (
                f"batch_{batch_nummer:06d}.parquet"
            )

            ziel = work_dir / dateiname

            pq.write_table(
                table,
                ziel,
                compression="zstd"
            )

            rows_source += table.num_rows
            batches_source += 1

            laufzeit = time.time() - startzeit
            quell_laufzeit = time.time() - source_start

            rate = (
                rows_source / quell_laufzeit
                if quell_laufzeit > 0 else 0
            )

            ausgabe(
                f"Batch {batch_nummer:>5} | "
                f"{table.num_rows:>7,} rows | "
                f"Source: {rows_source:>12,} | "
                f"Total: "
                f"{gesamt_zeilen_bisher + rows_source:>12,} | "
                f"{rate:,.0f} rows/s | "
                f"Run time: {dauer_formatieren(laufzeit)}"
            )

        # Keep only non-empty folders
        if rows_source > 0:

            work_dir.rename(final_dir)

            ausgabe(
                f"Source saved successfully: "
                f"{rows_source:,} records"
            )

        else:

            shutil.rmtree(work_dir)

            ausgabe(
                "No matching records. "
                "Empty folder removed."
            )

        return rows_source, batches_source

    except Exception:

        ausgabe(
            f"ERROR in source {index}: {key}"
        )

        ausgabe(
            "After a restart this source "
            "will be processed again."
        )

        raise


# ============================================================
# 8. HAUPTPROGRAMM
# ============================================================

def main():

    initialisiere_ordner()

    startzeit = time.time()

    ausgabe("")
    ausgabe("OBIS ATLANTIK - ANIMALIA")
    ausgabe("=" * 60)
    ausgabe("Taxon: Animalia")
    ausgabe("Depth: ALL, including NULL")
    ausgabe("Raumfilter: Atlantik-Shapefile (inklusive Grenze)")
    ausgabe("Fossilien: ausgeschlossen")
    ausgabe("Abwesenheitsmeldungen: ausgeschlossen")
    ausgabe("Invalid records: excluded")
    ausgabe(f"Batch size: {BATCH_SIZE:,}")
    ausgabe("=" * 60)

    db = initialisiere_status_db()
    con = None

    try:

        quellen = lade_quellenliste()

        if MAX_SOURCE_FILES is not None:
            quellen = quellen[:MAX_SOURCE_FILES]

        if not quellen:
            ausgabe("No source files found.")
            return

        completed = lade_abgeschlossene_quellen(db)

        # Check existing files against the manifest
        for quelle in quellen:

            key = quelle["key"]

            if key not in completed:
                continue

            alt = completed[key]

            if (
                alt["size"] != quelle["size"]
                or alt["etag"] != quelle["etag"]
            ):
                raise RuntimeError(
                    "Source file changed according to manifest: "
                    + key
                )

        gesamt_zeilen = sum(
            completed[q["key"]]["rows"]
            for q in quellen
            if q["key"] in completed
        )

        gesamt_batches = sum(
            completed[q["key"]]["batches"]
            for q in quellen
            if q["key"] in completed
        )

        erledigt = sum(
            q["key"] in completed
            for q in quellen
        )

        ausgabe(
            f"Already done: "
            f"{erledigt}/{len(quellen)} sources"
        )

        ausgabe(
            f"Already saved: "
            f"{gesamt_zeilen:,} records"
        )

        con = initialisiere_duckdb()
        atlantic_geometry = lade_atlantik()
        ausgabe(f"Atlantik-Shapefile geladen: {SHAPEFILE}")

        # Early field test on the first S3 source file
        test_url = f"s3://{BUCKET}/{quellen[0]['key']}"
        try:
            con.execute(erstelle_sql(test_url) + " LIMIT 0")
        except Exception as exc:
            raise RuntimeError(
                "Source schema does not match the SQL selection. "
                "Please check aphiaID and individualCount in particular."
            ) from exc
        ausgabe("SQL column check successful.")

        for index, quelle in enumerate(quellen, start=1):

            key = quelle["key"]

            if key in completed:
                continue

            rows, batches = verarbeite_quelle(
                con,
                quelle,
                index,
                len(quellen),
                gesamt_zeilen,
                startzeit,
                atlantic_geometry
            )

            # Save the status only after the source
            # has been completed successfully.
            db.execute("""
                INSERT INTO completed_sources (
                    source_key,
                    source_size,
                    source_etag,
                    rows_saved,
                    batches_saved,
                    completed_at
                )
                VALUES (?, ?, ?, ?, ?, ?)
            """, (
                key,
                quelle["size"],
                quelle["etag"],
                rows,
                batches,
                zeitstempel()
            ))

            db.commit()

            gesamt_zeilen += rows
            gesamt_batches += batches
            erledigt += 1

            prozent = (
                erledigt / len(quellen) * 100
            )

            ausgabe("")
            ausgabe(
                f"PROGRESS: {prozent:.2f}% "
                f"({erledigt}/{len(quellen)} sources)"
            )

            ausgabe(
                f"Saved: {gesamt_zeilen:,} rows "
                f"in {gesamt_batches:,} batches"
            )

            ausgabe(
                f"Run time: "
                f"{dauer_formatieren(time.time()-startzeit)}"
            )

        ausgabe("")
        ausgabe("=" * 60)
        ausgabe("EXPORT COMPLETED")
        ausgabe("=" * 60)

        ausgabe(f"Records: {gesamt_zeilen:,}")
        ausgabe(f"Parquet files: {gesamt_batches:,}")
        ausgabe(f"Source files: {erledigt:,}")

        ausgabe(
            f"Run time: "
            f"{dauer_formatieren(time.time()-startzeit)}"
        )

        ausgabe(f"Output: {DATA_DIR.resolve()}")

    except KeyboardInterrupt:

        ausgabe("")
        ausgabe("Export unterbrochen.")
        ausgabe(
            "After a restart, completed "
            "sources are skipped."
        )

    finally:

        if con is not None:
            con.close()

        db.close()


# ============================================================
# 9. START
# ============================================================

if __name__ == "__main__":
    main()
