
import getpass
from pathlib import Path

import duckdb

# pyrefly: ignore[missing-import]
import mariadb
import pyarrow as pa

# ============================================================
# SETTINGS
# ============================================================

PARQUET_DIR = Path(
    r"D:\OBIS\obis_atlantic_bentos_all\daten"
)

DB_HOST = "localhost"
DB_PORT = 3306
DB_USER = "root"
DB_NAME = "masterthesis"

TARGET_TABLE = "obis_atlantic_benthos"
LOG_TABLE = "obis_benthos_import_log"

BATCH_SIZE = 5000

COLUMNS = [
    "basisOfRecord",
    "kingdom",
    "phylum",
    "class",
    "order",
    "family",
    "genus",
    "species",
    "scientificName",
    "aphiaID",
    "taxonRank",
    "coordinateUncertaintyInMeters",
    "depth",
    "individualCount",
    "maximumDepthInMeters",
    "minimumDepthInMeters",
    "dataset_id",
    "longitude",
    "latitude",
]


# ============================================================
# VERBINDUNGEN
# ============================================================

password = getpass.getpass("MariaDB-Passwort: ")

db = mariadb.connect(
    host=DB_HOST,
    port=DB_PORT,
    user=DB_USER,
    password=password,
    database=DB_NAME,
    autocommit=False
)

cursor = db.cursor()

duck = duckdb.connect()

# ============================================================
# ZIELTABELLE AUTOMATISCH ERSTELLEN
# ============================================================

cursor.execute(f"""
    CREATE TABLE IF NOT EXISTS `{TARGET_TABLE}` (
        `basisOfRecord` VARCHAR(100) NULL,
        `kingdom` VARCHAR(150) NULL,
        `phylum` VARCHAR(150) NULL,
        `class` VARCHAR(150) NULL,
        `order` VARCHAR(150) NULL,
        `family` VARCHAR(200) NULL,
        `genus` VARCHAR(200) NULL,
        `species` VARCHAR(500) NULL,
        `scientificName` TEXT NULL,
        `aphiaID` VARCHAR(100) NULL,
        `taxonRank` VARCHAR(100) NULL,
        `coordinateUncertaintyInMeters` DOUBLE NULL,
        `depth` DOUBLE NULL,
        `individualCount` VARCHAR(255) NULL,
        `maximumDepthInMeters` DOUBLE NULL,
        `minimumDepthInMeters` DOUBLE NULL,
        `dataset_id` VARCHAR(255) NULL,
        `longitude` DOUBLE NULL,
        `latitude` DOUBLE NULL
    ) ENGINE=InnoDB
      DEFAULT CHARSET=utf8mb4
""")

db.commit()

print(f"Zieltabelle bereit: {TARGET_TABLE}")

# ============================================================
# IMPORTPROTOKOLL
# ============================================================

cursor.execute(f"""
    CREATE TABLE IF NOT EXISTS {LOG_TABLE} (
        file_path VARCHAR(255) NOT NULL,
        rows_imported BIGINT NOT NULL,
        imported_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP,
        PRIMARY KEY (file_path)
    ) ENGINE=InnoDB
""")

db.commit()

cursor.execute(f"SELECT file_path FROM {LOG_TABLE}")

completed = {row[0] for row in cursor.fetchall()}

# ============================================================
# FIND PARQUET FILES
# ============================================================

files = sorted(PARQUET_DIR.rglob("*.parquet"))

print(f"Parquet files found: {len(files):,}")

if not files:
    raise RuntimeError(
        f"No Parquet files found: {PARQUET_DIR}"
    )

# ============================================================
# CHECK COLUMNS
# ============================================================

first_file = str(files[0]).replace("\\", "/")

schema = duck.execute(
    "DESCRIBE SELECT * FROM read_parquet(?)",
    [first_file]
).fetchall()

available = {row[0] for row in schema}
missing = [c for c in COLUMNS if c not in available]

if missing:
    raise RuntimeError(
        "These columns are missing in the Parquet export: "
        + ", ".join(missing)
        + "\nAvailable columns: "
        + ", ".join(sorted(available))
    )

print("Column check successful.")

# ============================================================
# INSERT VORBEREITEN
# ============================================================

column_sql = ", ".join(f"`{c}`" for c in COLUMNS)
placeholders = ", ".join(["?"] * len(COLUMNS))

insert_sql = (
    f"INSERT INTO {TARGET_TABLE} "
    f"({column_sql}) VALUES ({placeholders})"
)

select_columns = ", ".join(
    '"' + c.replace('"', '""') + '"'
    for c in COLUMNS
)

# ============================================================
# IMPORT
# ============================================================

try:
    for index, file in enumerate(files, start=1):

        # Use the relative file path as import key
        file_key = file.relative_to(PARQUET_DIR).as_posix()

        if file_key in completed:
            continue

        print(
            f"[{index}/{len(files)}] Importiere {file_key}",
            flush=True
        )

        path = str(file).replace("\\", "/")

        rows_file = 0

        try:
            reader = duck.execute(
                f"""
                SELECT {select_columns}
                FROM read_parquet(?)
                """,
                [path]
            ).to_arrow_reader(batch_size=BATCH_SIZE)

            for batch in reader:

                if batch.num_rows == 0:
                    continue

                # Arrow -> Python-Tupel
                table = pa.Table.from_batches([batch])
                rows = list(zip(*[
                    table.column(c).to_pylist()
                    for c in COLUMNS
                ]))

                cursor.executemany(insert_sql, rows)

                rows_file += len(rows)

            # File and import log in ONE transaction
            cursor.execute(
                f"""
                INSERT INTO {LOG_TABLE}
                    (file_path, rows_imported)
                VALUES (?, ?)
                """,
                (file_key, rows_file)
            )

            db.commit()

            print(
                f"  Done: {rows_file:,} records",
                flush=True
            )

        except Exception:
            db.rollback()
            print(f"  ERROR in {file_key}")
            raise

finally:
    duck.close()
    cursor.close()
    db.close()

print("IMPORT COMPLETED")
