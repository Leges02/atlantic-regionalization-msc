"""Import the complete GEBCO QC CSV into a new MariaDB table."""

import argparse
import csv
import getpass
import math
from decimal import Decimal, InvalidOperation
from pathlib import Path
from uuid import uuid4

CSV_DATEI = Path.home() / "Documents/masterthesis/data/gebco_qc/benthos_analysis_v2_gebco_full_qc.csv"
DB_HOST = "localhost"
DB_PORT = 3306
DB_USER = "root"
DB_NAME = "masterthesis"
TARGET_TABLE = "benthos_analysis_v2_gebco_full_qc"

COLUMN_TYPES = {
    "gebco_elevation_m": "DOUBLE",
    "gebco_depth_m": "DOUBLE",
    "reported_depth_m": "DOUBLE",
    "depth_difference_m": "DOUBLE",
    "gebco_qc_tolerance_m": "DOUBLE",
    "min_depth_m": "DOUBLE",
    "max_depth_m": "DOUBLE",
    "depth_accuracy_m": "DOUBLE",
    "gebco_cell": "BIGINT UNSIGNED",
    "gebco_qc_pass": "TINYINT",
    "gebco_deepsea_500m": "TINYINT",
    "gebco_in_deepsea_domain": "TINYINT",
    "gebco_missing_depth_candidate": "TINYINT",
}
REQUIRED = {
    "longitude", "latitude", "gebco_elevation_m", "gebco_depth_m",
    "reported_depth_m", "depth_difference_m", "bathymetry_qc_status",
    "gebco_qc_pass",
}
NULL_VALUES = {"", "NA", r"\N"}
BOOLEAN_VALUES = {"TRUE": 1, "FALSE": 0, "1": 1, "0": 0}


def identifier(name):
    if not name.strip() or len(name) > 64 or "\x00" in name:
        raise ValueError(f"Invalid MariaDB identifier: {name!r}")
    return "`" + name.replace("`", "``") + "`"


def read_header(reader):
    header = next(reader, [])
    if len(set(name.casefold() for name in header)) != len(header):
        raise ValueError("The CSV contains duplicate column names.")
    missing = REQUIRED.difference(header)
    if missing:
        raise ValueError("Pflichtspalten fehlen: " + ", ".join(sorted(missing)))
    for name in header:
        identifier(name)
    return header


def convert(value, datatype):
    stripped = value.strip()
    if stripped in NULL_VALUES:
        return None
    if datatype == "DOUBLE":
        number = float(stripped)
        # For invalid depths, R may write non-finite values as Inf.
        return number if math.isfinite(number) else None
    if datatype == "TINYINT":
        return BOOLEAN_VALUES[stripped.upper()]
    if datatype == "BIGINT UNSIGNED":
        number = Decimal(stripped)
        if not number.is_finite() or not 0 <= number < 2**64 or number % 1:
            raise ValueError("Invalid GEBCO cell number")
        return int(number)
    return value


def read_rows(reader, header, datatypes):
    for row in reader:
        if len(row) != len(header):
            raise ValueError(
                f"CSV line {reader.line_num}: {len(row)} Felder, "
                f"erwartet {len(header)}."
            )
        values = []
        for name, value, datatype in zip(header, row, datatypes):
            try:
                values.append(convert(value, datatype))
            except (ValueError, KeyError, InvalidOperation) as error:
                raise ValueError(
                    f"CSV line {reader.line_num}, column {name}: "
                    f"invalid value {value!r}."
                ) from error
        yield tuple(values)


def insert_batch(cursor, insert_prefix, placeholders, batch):
    sql = insert_prefix + ", ".join([placeholders] * len(batch))
    parameters = tuple(value for row in batch for value in row)
    cursor.execute(sql, parameters)


def import_csv(db, reader, header):
    target = identifier(TARGET_TABLE)
    staging = identifier("gebco_qc_import_" + uuid4().hex)
    datatypes = [COLUMN_TYPES.get(name, "LONGTEXT") for name in header]
    columns = ", ".join(identifier(name) for name in header)
    definitions = ", ".join(
        f"{identifier(name)} {datatype} NULL"
        for name, datatype in zip(header, datatypes)
    )
    placeholders = "(" + ", ".join(["?"] * len(header)) + ")"
    insert_prefix = f"INSERT INTO {staging} ({columns}) VALUES "
    batch_size = min(250, 30000 // len(header))

    cursor = db.cursor()
    staging_exists = False
    try:
        cursor.execute(
            "SELECT COUNT(*) FROM information_schema.TABLES "
            "WHERE TABLE_SCHEMA = DATABASE() AND TABLE_NAME = ?",
            (TARGET_TABLE,),
        )
        if cursor.fetchone()[0]:
            raise RuntimeError(
                f"Table {TARGET_TABLE} already exists. "
                "Change TARGET_TABLE for another import."
            )
        cursor.execute(
            f"CREATE TABLE {staging} ({definitions}) "
            "ENGINE=InnoDB DEFAULT CHARSET=utf8mb4"
        )
        staging_exists = True
        count = 0
        batch = []
        for row in read_rows(reader, header, datatypes):
            batch.append(row)
            if len(batch) == batch_size:
                insert_batch(cursor, insert_prefix, placeholders, batch)
                count += len(batch)
                batch.clear()
        if batch:
            insert_batch(cursor, insert_prefix, placeholders, batch)
            count += len(batch)
        if not count:
            raise ValueError("The CSV contains no data rows.")
        cursor.execute(f"SELECT COUNT(*) FROM {staging}")
        if cursor.fetchone()[0] != count:
            raise RuntimeError("The imported row count does not match the CSV.")
        db.commit()
        # RENAME fails if the target table has been created in the meantime.
        cursor.execute(f"RENAME TABLE {staging} TO {target}")
        staging_exists = False
        return count
    finally:
        try:
            if staging_exists:
                db.rollback()
                cursor.execute(f"DROP TABLE {staging}")
        finally:
            cursor.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("datei", nargs="?", type=Path, default=CSV_DATEI)
    args = parser.parse_args()
    import mariadb

    with args.datei.open(encoding="utf-8-sig", newline="") as file:
        reader = csv.reader(file, delimiter=",", strict=True)
        header = read_header(reader)
        print(f"Importiere {args.datei} to {DB_NAME}.{TARGET_TABLE} …", flush=True)
        db = mariadb.connect(
            host=DB_HOST,
            port=DB_PORT,
            user=DB_USER,
            password=getpass.getpass("MariaDB-Passwort: "),
            database=DB_NAME,
            autocommit=False,
        )
        try:
            count = import_csv(db, reader, header)
        finally:
            db.close()
    print(f"Import completed. {count:,} rows in {DB_NAME}.{TARGET_TABLE}.")


if __name__ == "__main__":
    main()
