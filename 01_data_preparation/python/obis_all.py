import json
import os
import shutil
import sqlite3
import time
from datetime import UTC, datetime
from pathlib import Path

import boto3
import duckdb
import pyarrow as pa
import pyarrow.parquet as pq
from botocore import UNSIGNED
from botocore.config import Config

# ============================================================
# 1. SETTINGS
# ============================================================

BUCKET = "obis-open-data"
PREFIX = "occurrence/"

# Atlantic rectangle from robis
LON_MIN = -80
LON_MAX = 30
LAT_MIN = -60
LAT_MAX = 70

# At most 100,000 records per Parquet file
BATCH_SIZE = 100_000

# New export folder on Z:

OUTPUT_DIR = Path(
    r"Z:\temp\OBIS_Atlantik_complete"
)

DATA_DIR = OUTPUT_DIR / "daten"
TEMP_DIR = OUTPUT_DIR / "temp"

# New progress database on C:
STATUS_DIR = (
    Path.home()
    / "Documents"
    / "OBIS_Status_Atlantik_complete"
)

DB_PATH = STATUS_DIR / "fortschritt.sqlite"
MANIFEST_PATH = STATUS_DIR / "quellen.json"

# DuckDB
MEMORY_LIMIT = "4GB"
THREADS = 4

# Test with 3 source files first
# Then set to None
MAX_SOURCE_FILES = None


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

def erstelle_sql(s3_url):

    return f"""
        SELECT
            interpreted.scientificName AS scientificName,
            interpreted.decimalLongitude AS longitude,
            interpreted.decimalLatitude AS latitude,

            -- All three depth fields separately
            interpreted.depth AS depth,
            interpreted.minimumDepthInMeters AS minimumDepth,
            interpreted.maximumDepthInMeters AS maximumDepth,

            -- Dataset identifier
            dataset_id AS datasetID,

            interpreted.basisOfRecord AS basisOfRecord,
            interpreted.kingdom AS kingdom

        FROM read_parquet(
            {sql_string(s3_url)}
        )

        WHERE
            interpreted.decimalLongitude
                BETWEEN {LON_MIN} AND {LON_MAX}

            AND interpreted.decimalLatitude
                BETWEEN {LAT_MIN} AND {LAT_MAX}

            -- Animalia only
            AND interpreted.kingdom = 'Animalia'

            -- Exclude fossils
            AND (
                interpreted.basisOfRecord IS NULL
                OR interpreted.basisOfRecord != 'FOSSIL_SPECIMEN'
            )

            -- Valid presence records only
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
    startzeit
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

            batch_nummer = batches_source + 1

            dateiname = (
                f"batch_{batch_nummer:06d}.parquet"
            )

            ziel = work_dir / dateiname

            table = pa.Table.from_batches([batch])

            pq.write_table(
                table,
                ziel,
                compression="zstd"
            )

            rows_source += batch.num_rows
            batches_source += 1

            laufzeit = time.time() - startzeit
            quell_laufzeit = time.time() - source_start

            rate = (
                rows_source / quell_laufzeit
                if quell_laufzeit > 0 else 0
            )

            ausgabe(
                f"Batch {batch_nummer:>5} | "
                f"{batch.num_rows:>7,} rows | "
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
    ausgabe(f"Longitude: {LON_MIN} to {LON_MAX}")
    ausgabe(f"Latitude: {LAT_MIN} to {LAT_MAX}")
    ausgabe("Taxon: Animalia")
    ausgabe("Depth: ALL, including NULL")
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
                startzeit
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
