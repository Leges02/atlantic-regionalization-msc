"""Imports the comma-separated GEBCO CSV into masterthesis."""
import csv
import getpass
from pathlib import Path

import pymysql

CSV_DATEI = (Path.home() / "Documents" / "masterthesis" / "dataset_preparation"
             / "atlantic_benthos_final_gebco_checked.csv")
DB_HOST = "localhost"
DB_PORT = 3306
DB_USER = "root"
DB_NAME = "masterthesis"
TARGET_TABLE = "atlantic_benthos_final_gebco_checked"
BATCH_SIZE = 1000

COLUMNS = {
    "source": "VARCHAR(200) NOT NULL",
    "gbifID": "BIGINT NOT NULL",
    "aphiaID": "VARCHAR(200) NULL",
    "dataset_ID": "VARCHAR(200) NOT NULL",
    "basisOfRecord": "VARCHAR(200) NOT NULL",
    "kingdom": "VARCHAR(200) NOT NULL",
    "phylum": "VARCHAR(200) NULL",
    "class": "VARCHAR(200) NULL",
    "order": "VARCHAR(200) NULL",
    "family": "VARCHAR(200) NULL",
    "genus": "VARCHAR(200) NULL",
    "species": "VARCHAR(200) NULL",
    "scientificName": "VARCHAR(200) NOT NULL",
    "taxonRank": "VARCHAR(200) NOT NULL",
    "taxonKey": "VARCHAR(200) NOT NULL",
    "speciesKey": "VARCHAR(200) NULL",
    "longitude": "VARCHAR(200) NULL",
    "latitude": "VARCHAR(200) NULL",
    "coordinateUncertaintyInMeters": "VARCHAR(200) NULL",
    "depth": "VARCHAR(200) NULL",
    "depthAccuracy": "VARCHAR(200) NULL",
    "maximumDepthInMeters": "VARCHAR(200) NULL",
    "minimumDepthInMeters": "VARCHAR(200) NULL",
    "individualCount": "VARCHAR(200) NULL",
    "occurrenceStatus": "VARCHAR(200) NULL",
    "eventDate": "VARCHAR(200) NULL",
    "year": "VARCHAR(200) NULL",
    "countryCode": "VARCHAR(200) NULL",
    "issue": "TEXT NULL",
    "decimalLongitude": "TEXT NULL",
    "decimalLatitude": "VARCHAR(200) NULL",
    "bathymetry_gebco": "VARCHAR(200) NULL",
    "gebco_depth": "VARCHAR(200) NULL",
    "depth_diff": "VARCHAR(200) NOT NULL",
}


def identifier(name):
    return "`" + name.replace("`", "``") + "`"


def parse_row(values, record, nullable):
    if len(values) != len(COLUMNS):
        raise ValueError(
            f"CSV record {record} hat {len(values)} instead of {len(COLUMNS)} Felder."
        )
    result = []
    for col, value in zip(COLUMNS, values):
        if value in ("", r"\N"):
            if col in nullable:
                result.append(None)
                continue
            if value == r"\N" or col == "gbifID":
                raise ValueError(
                    f"CSV record {record}: {col} is missing, the target column is NOT NULL."
                )
        if col == "gbifID":
            try:
                value = int(value)
            except ValueError as error:
                raise ValueError(f"CSV record {record}: gbifID is not an integer.") from error
            if not -(2**63) <= value <= 2**63 - 1:
                raise ValueError(f"CSV record {record}: gbifID is outside the BIGINT range.")
        result.append(value)
    return tuple(result)


def load(cursor, reader):
    target = f"{identifier(DB_NAME)}.{identifier(TARGET_TABLE)}"
    definitions = ", ".join(f"{identifier(col)} {kind}" for col, kind in COLUMNS.items())
    cursor.execute(
        f"CREATE TABLE IF NOT EXISTS {target} ({definitions}) "
        "ENGINE=InnoDB DEFAULT CHARSET=utf8mb4"
    )
    cursor.execute(f"SHOW COLUMNS FROM {target}")
    columns = cursor.fetchall()
    if [row[0] for row in columns] != list(COLUMNS):
        raise ValueError("The existing target table has different columns or a different order.")
    nullable = {row[0] for row in columns if row[2] == "YES"}
    cursor.execute(
        "SELECT ENGINE FROM information_schema.TABLES "
        "WHERE TABLE_SCHEMA = %s AND TABLE_NAME = %s", (DB_NAME, TARGET_TABLE),
    )
    if cursor.fetchone() != ("InnoDB",):
        raise ValueError("The target table must use InnoDB for an import that can be rolled back.")
    cursor.execute("SET SESSION sql_mode = CONCAT_WS(',', NULLIF(@@SESSION.sql_mode, ''), 'STRICT_ALL_TABLES')")
    cursor.execute(f"SELECT EXISTS(SELECT 1 FROM {target} LIMIT 1)")
    if cursor.fetchone()[0]:
        raise ValueError(f"{target} already contains data. The import was cancelled.")

    names = ", ".join(map(identifier, COLUMNS))
    placeholders = ", ".join(["%s"] * len(COLUMNS))
    insert = f"INSERT INTO {target} ({names}) VALUES ({placeholders})"
    batch = []
    imported = 0
    print("CSV-Import gestartet …", flush=True)
    for record, values in enumerate(reader, 1):
        batch.append(parse_row(values, record, nullable))
        if len(batch) == BATCH_SIZE:
            write_batch(cursor, insert, batch, imported)
            imported += len(batch)
            batch.clear()
            if imported % 10000 == 0:
                print(f"{imported:,} rows read …", flush=True)
    if batch:
        write_batch(cursor, insert, batch, imported)
        imported += len(batch)
    return imported


def write_batch(cursor, statement, batch, imported):
    try:
        cursor.executemany(statement, batch)
    except pymysql.MySQLError as error:
        raise ValueError(
            f"MariaDB error in CSV records {imported + 1}–{imported + len(batch)}: {error}"
        ) from error


def main():
    with CSV_DATEI.open(encoding="utf-8-sig", newline="") as source:
        reader = csv.reader(source, delimiter=",", strict=True)
        header = next(reader, [])
        if header != list(COLUMNS):
            raise ValueError(
                "The CSV columns do not match the expected schema.\n"
                f"Found: {header}\nErwartet: {list(COLUMNS)}"
            )
        db = pymysql.connect(
            host=DB_HOST, port=DB_PORT, user=DB_USER,
            password=getpass.getpass("MariaDB-Passwort: "),
            database=DB_NAME, charset="utf8mb4", autocommit=False,
        )
        cursor = db.cursor()
        try:
            imported = load(cursor, reader)
            db.commit()
            print(f"Import completed: {imported:,} rows in {DB_NAME}.{TARGET_TABLE}")
        except BaseException:
            db.rollback()
            raise
        finally:
            cursor.close()
            db.close()


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, csv.Error, pymysql.MySQLError) as error:
        raise SystemExit(f"Aborted: {error}") from None
