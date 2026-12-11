import getpass
from pathlib import Path

import mariadb

# ============================================================
# SETTINGS
# ============================================================

CSV_DATEI = Path.home() / "Documents/masterthesis/dataset_preparation/atlantic_benthos_final_gebco_checked.csv"

DB_HOST = "localhost"
DB_PORT = 3306
DB_USER = "root"
DB_NAME = "masterthesis"

TARGET_TABLE = "atlantic_benthos_final_gebco_checked"

# ============================================================
# COLUMNS AND DATA TYPES
# ============================================================

COLUMNS = {
    "gbifID": "VARCHAR(32)",
    "datasetKey": "VARCHAR(100)",
    "basisOfRecord": "VARCHAR(100)",
    "kingdom": "VARCHAR(150)",
    "phylum": "VARCHAR(150)",
    "class": "VARCHAR(150)",
    "order_": "VARCHAR(150)",
    "family": "VARCHAR(200)",
    "genus": "VARCHAR(200)",
    "species": "VARCHAR(500)",
    "scientificName": "TEXT",
    "taxonRank": "VARCHAR(100)",
    "taxonKey": "VARCHAR(50)",
    "speciesKey": "VARCHAR(50)",
    "decimalLongitude": "VARCHAR(50)",
    "decimalLatitude": "VARCHAR(50)",
    "coordinateUncertaintyInMeters": "VARCHAR(100)",
    "depth": "VARCHAR(100)",
    "depthAccuracy": "VARCHAR(100)",
    "individualCount": "VARCHAR(255)",
    "occurrenceStatus": "VARCHAR(100)",
    "eventDate": "VARCHAR(100)",
    "year": "VARCHAR(20)",
    "countryCode": "VARCHAR(20)",
    "issue": "TEXT",
    "decimalLongitude": "TEXT NULL",
	"decimalLatitude": "VARCHAR(180) NULL",
	"bathymetry_gebco": "VARCHAR(200) NULL",
	"gebco_depth": "VARCHAR(80) NULL",
	"depth_diff": "VARCHAR(170) NOT NULL"
}


def identifier(name):
    return "`" + name.replace("`", "``") + "`"


def sql_string(value):
    return "'" + value.replace("\\", "\\\\").replace("'", "''") + "'"


# ============================================================
# CHECK CSV
# ============================================================

if not CSV_DATEI.is_file():
    raise FileNotFoundError(CSV_DATEI)

with CSV_DATEI.open("rb") as f:
    erste_zeile = f.readline()
    zweite_zeile = f.readline()

header = erste_zeile.decode("utf-8-sig").strip().split(";")

if header != list(COLUMNS):
    raise RuntimeError(
        "The CSV columns do not match the expected schema.\n"
        f"Found: {header}\n"
        f"Erwartet: {list(COLUMNS)}"
    )

# rowsende erkennen
if erste_zeile.endswith(b"\r\n"):
    line_ending = "\\r\\n"
else:
    line_ending = "\\n"

print(f"CSV found: {CSV_DATEI}")
print(f"File size: {CSV_DATEI.stat().st_size / 1024**3:.2f} GiB")
print(f"Columns: {len(COLUMNS)}")

# ============================================================
# MARIA DB VERBINDEN
# ============================================================

db = mariadb.connect(
    host=DB_HOST,
    port=DB_PORT,
    user=DB_USER,
    password=getpass.getpass("MariaDB-Passwort: "),
    database=DB_NAME,
    local_infile=True,
    autocommit=False,
)

cursor = db.cursor()

try:
    # ========================================================
    # CREATE TABLE
    # ========================================================

    column_definitions = ",\n    ".join(
        f"{identifier(name)} {datatype} NULL"
        for name, datatype in COLUMNS.items()
    )

    cursor.execute(f"""
        CREATE TABLE IF NOT EXISTS {identifier(TARGET_TABLE)} (
            {column_definitions}
        )
        ENGINE=InnoDB
        DEFAULT CHARSET=utf8mb4
    """)

    db.commit()
    print(f"Table {TARGET_TABLE} exists.")

    # Check existing columns
    cursor.execute(f"SHOW COLUMNS FROM {identifier(TARGET_TABLE)}")
    vorhandene_spalten = [row[0] for row in cursor.fetchall()]

    if vorhandene_spalten != list(COLUMNS):
        raise RuntimeError(
            "The existing table has a different column structure. "
            "Import abgebrochen."
        )

    # Doppelte Importe verhindern
    cursor.execute(
        f"SELECT EXISTS(SELECT 1 FROM {identifier(TARGET_TABLE)} LIMIT 1)"
    )

    if cursor.fetchone()[0]:
        raise RuntimeError(
            f"Table {TARGET_TABLE} already contains data. "
            "Import not started again to avoid duplicates."
        )

    # ========================================================
    # CSV IMPORTIEREN
    # ========================================================

    csv_path_sql = sql_string(CSV_DATEI.resolve().as_posix())
    column_names = ", ".join(identifier(c) for c in COLUMNS)

    load_sql = f"""
        LOAD DATA LOCAL INFILE {csv_path_sql}
        INTO TABLE {identifier(TARGET_TABLE)}
        CHARACTER SET utf8mb4
        FIELDS TERMINATED BY ';'
        OPTIONALLY ENCLOSED BY '"'
        ESCAPED BY '"'
        LINES TERMINATED BY '{line_ending}'
        IGNORE 1 LINES
        ({column_names})
    """

    print("CSV-Import gestartet ...", flush=True)

    cursor.execute(load_sql)
    imported_rows = cursor.rowcount

    db.commit()

    print(f"Import completed: {imported_rows:,} rows")

except Exception:
    db.rollback()
    raise

finally:
    cursor.close()
    db.close()