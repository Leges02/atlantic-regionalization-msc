"""GBIF Atlantic Parquet -> MariaDB, resumable per file.

Installation: python -m pip install duckdb mariadb pyarrow

All 25 GBIF columns are stored as TEXT to keep the original values
unchanged. One transaction with import log per Parquet file.
"""
from __future__ import annotations

import getpass
import time
from pathlib import Path

import duckdb
import mariadb

# ======================== SETTINGS ========================
PARQUET_DIR = Path(r"D:\GBIF\gbif_atlantik_parquet")
DB_HOST = "localhost"
DB_PORT = 3306
DB_USER = "root"
DB_NAME = "masterthesis"
TARGET_TABLE = "gbif_atlantic_benthos"
LOG_TABLE = "gbif_atlantic_import_log"
BATCH_SIZE = 5000
# ===============================================================

COLUMNS = [
    "gbifID", "datasetKey", "basisOfRecord", "kingdom", "phylum",
    "class", "order", "family", "genus", "species", "scientificName",
    "taxonRank", "taxonKey", "speciesKey", "decimalLongitude",
    "decimalLatitude", "coordinateUncertaintyInMeters", "depth",
    "depthAccuracy", "individualCount", "occurrenceStatus", "eventDate",
    "year", "countryCode", "issue",
]


def ident(name: str) -> str:
    return "`" + name.replace("`", "``") + "`"


def main() -> None:
    if not PARQUET_DIR.is_dir():
        raise FileNotFoundError(f"Parquet folder not found: {PARQUET_DIR}")
    files = sorted(PARQUET_DIR.rglob("*.parquet"))
    if not files:
        raise RuntimeError(f"No Parquet files found in {PARQUET_DIR}")
    print(f"Parquet files found: {len(files):,}", flush=True)

    password = getpass.getpass("MariaDB-Passwort: ")
    db = mariadb.connect(
        host=DB_HOST, port=DB_PORT, user=DB_USER,
        password=password, database=DB_NAME, autocommit=False,
    )
    duck = duckdb.connect()
    cursor = db.cursor()
    try:
        # MariaDB: all original fields as text. No problematic casts.
        definitions = ",\n            ".join(f"{ident(c)} TEXT NULL" for c in COLUMNS)
        cursor.execute(f"""
            CREATE TABLE IF NOT EXISTS {ident(TARGET_TABLE)} (
                {definitions}
            ) ENGINE=InnoDB DEFAULT CHARSET=utf8mb4
        """)
        cursor.execute(f"""
            CREATE TABLE IF NOT EXISTS {ident(LOG_TABLE)} (
                file_path VARCHAR(512) NOT NULL PRIMARY KEY,
                file_size BIGINT NOT NULL,
                file_mtime_ns BIGINT NOT NULL,
                rows_imported BIGINT NOT NULL,
                imported_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP
            ) ENGINE=InnoDB DEFAULT CHARSET=utf8mb4
        """)
        db.commit()

        # If the tables already exist, check their structure.
        cursor.execute(f"SHOW COLUMNS FROM {ident(TARGET_TABLE)}")
        existing = {row[0] for row in cursor.fetchall()}
        missing = [c for c in COLUMNS if c not in existing]
        if missing:
            raise RuntimeError(f"Target table does not contain all 25 columns: {missing}")
        cursor.execute(f"SELECT file_path, file_size, file_mtime_ns FROM {ident(LOG_TABLE)}")
        completed = {path: (size, mtime) for path, size, mtime in cursor.fetchall()}

        columns_sql = ", ".join(ident(c) for c in COLUMNS)
        placeholders = ", ".join("?" for _ in COLUMNS)
        insert_sql = (
            f"INSERT INTO {ident(TARGET_TABLE)} ({columns_sql}) "
            f"VALUES ({placeholders})"
        )
        duck_cols = ", ".join('"' + c.replace('"', '""') + '"' for c in COLUMNS)
        total_new = 0
        start = time.monotonic()

        for i, file in enumerate(files, start=1):
            key = file.relative_to(PARQUET_DIR).as_posix()
            if len(key) > 512:
                raise RuntimeError(f"Relative file path longer than 512 characters: {key}")
            stat = file.stat()
            fingerprint = (stat.st_size, stat.st_mtime_ns)
            if key in completed:
                if completed[key] != fingerprint:
                    raise RuntimeError(
                        f"Already imported file was changed: {key}. "
                        "Import stopped to avoid inconsistent data."
                    )
                continue

            print(f"[{i:,}/{len(files):,}] Importiere {key}", flush=True)
            file_rows = 0
            try:
                # One cursor/Arrow reader per file; only 5,000 rows at a time.
                path = file.as_posix()
                schema_rows = duck.execute(
                    "DESCRIBE SELECT * FROM read_parquet(?)", [path]
                ).fetchall()
                available = {row[0] for row in schema_rows}
                missing = [c for c in COLUMNS if c not in available]
                if missing:
                    raise RuntimeError(f"Missing Parquet columns in {key}: {missing}")

                reader = duck.execute(
                    f"SELECT {duck_cols} FROM read_parquet(?)", [path]
                ).to_arrow_reader(batch_size=BATCH_SIZE)
                for batch in reader:
                    if not batch.num_rows:
                        continue
                    cols = [batch.column(j).to_pylist() for j in range(len(COLUMNS))]
                    rows = list(zip(*cols))
                    cursor.executemany(insert_sql, rows)
                    file_rows += len(rows)

                # Import log and data are committed together.
                cursor.execute(
                    f"INSERT INTO {ident(LOG_TABLE)} "
                    "(file_path, file_size, file_mtime_ns, rows_imported) "
                    "VALUES (?, ?, ?, ?)",
                    (key, stat.st_size, stat.st_mtime_ns, file_rows),
                )
                db.commit()
                completed[key] = fingerprint
                total_new += file_rows
                elapsed = (time.monotonic() - start) / 60
                print(f"    Done: {file_rows:,} rows | {elapsed:.1f} min", flush=True)
            except Exception:
                db.rollback()
                print(f"ERROR in {key}. File transaction rolled back.", flush=True)
                raise

        print(f"IMPORT COMPLETED. Newly imported: {total_new:,} rows.")
    finally:
        cursor.close()
        duck.close()
        db.close()


if __name__ == "__main__":
    main()
