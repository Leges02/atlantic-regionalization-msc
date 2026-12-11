"""Copy GBIF and OBIS into a new MariaDB table without deduplication.

- Source tables stay unchanged.
- One atomic INSERT ... SELECT transaction per source.
- Completed sources are skipped on restart.
- Column values are kept as text; numeric analysis columns are added later.
- No LIMIT/OFFSET queries.

Note: with ~45 million rows per source, transactions can be very large.
"""

import getpass
import time
from datetime import datetime

import mariadb

HOST = "localhost"
PORT = 3306
USER = "root"
DATABASE = "masterthesis"

GBIF_TABLE = "gbif_atlantic_benthos"
OBIS_TABLE = "obis_atlantic_benthos"

# New names so that earlier attempts stay untouched.
TARGET = "atlantic_benthos_combined"
LOG = "atlantic_benthos_combined_log"

COLUMNS = [
    "source", "gbifID", "aphiaID", "dataset_ID",
    "basisOfRecord", "kingdom", "phylum", "class", "order", "family",
    "genus", "species", "scientificName", "taxonRank", "taxonKey",
    "speciesKey", "longitude", "latitude", "coordinateUncertaintyInMeters",
    "depth", "depthAccuracy", "maximumDepthInMeters",
    "minimumDepthInMeters", "individualCount", "occurrenceStatus",
    "eventDate", "year", "countryCode", "issue",
]


def identifier(name):
    return "`" + name.replace("`", "``") + "`"


COL_SQL = ", ".join(identifier(column) for column in COLUMNS)

# Die SELECT-Reihenfolge muss exakt COLUMNS entsprechen.
SOURCES = {
    "GBIF": f"""
        SELECT 'GBIF', gbifID, NULL, datasetKey,
               basisOfRecord, kingdom, phylum, `class`, `order`, family,
               genus, species, scientificName, taxonRank, taxonKey,
               speciesKey, decimalLongitude, decimalLatitude,
               coordinateUncertaintyInMeters, depth, depthAccuracy,
               NULL, NULL, individualCount, occurrenceStatus,
               eventDate, year, countryCode, issue
        FROM {identifier(GBIF_TABLE)}
    """,
    "OBIS": f"""
        SELECT 'OBIS', NULL, aphiaID, dataset_id,
               basisOfRecord, kingdom, phylum, `class`, `order`, family,
               genus, species, scientificName, taxonRank, NULL,
               NULL, longitude, latitude,
               coordinateUncertaintyInMeters, depth, NULL,
               maximumDepthInMeters, minimumDepthInMeters,
               individualCount, NULL, NULL, NULL, NULL, NULL
        FROM {identifier(OBIS_TABLE)}
    """,
}


def check_table_columns(cur, table, required):
    cur.execute(f"SHOW COLUMNS FROM {identifier(table)}")
    existing = {row[0].lower() for row in cur.fetchall()}
    missing = [col for col in required if col.lower() not in existing]
    if missing:
        raise RuntimeError(
            f"Tabelle {table}: missing columns: {', '.join(missing)}. "
            "Please check the table structure."
        )


def check_source_tables(cur):
    common = [
        "basisOfRecord", "kingdom", "phylum", "class", "order", "family",
        "genus", "species", "scientificName", "taxonRank",
        "coordinateUncertaintyInMeters", "depth", "individualCount",
    ]
    check_table_columns(
        cur, GBIF_TABLE,
        common + [
            "gbifID", "datasetKey", "taxonKey", "speciesKey",
            "decimalLongitude", "decimalLatitude", "depthAccuracy",
            "occurrenceStatus", "eventDate", "year", "countryCode", "issue",
        ],
    )
    check_table_columns(
        cur, OBIS_TABLE,
        common + [
            "aphiaID", "dataset_id", "longitude", "latitude",
            "maximumDepthInMeters", "minimumDepthInMeters",
        ],
    )


def create_tables(cur):
    cur.execute(f"""
        CREATE TABLE IF NOT EXISTS {identifier(TARGET)} (
            `id` BIGINT UNSIGNED NOT NULL AUTO_INCREMENT,
            `source` VARCHAR(10) NOT NULL,
            `gbifID` TEXT NULL,
            `aphiaID` VARCHAR(100) NULL,
            `dataset_ID` TEXT NULL,
            `basisOfRecord` TEXT NULL,
            `kingdom` TEXT NULL,
            `phylum` TEXT NULL,
            `class` TEXT NULL,
            `order` TEXT NULL,
            `family` TEXT NULL,
            `genus` TEXT NULL,
            `species` TEXT NULL,
            `scientificName` TEXT NULL,
            `taxonRank` TEXT NULL,
            `taxonKey` TEXT NULL,
            `speciesKey` TEXT NULL,
            `longitude` TEXT NULL,
            `latitude` TEXT NULL,
            `coordinateUncertaintyInMeters` TEXT NULL,
            `depth` TEXT NULL,
            `depthAccuracy` TEXT NULL,
            `maximumDepthInMeters` TEXT NULL,
            `minimumDepthInMeters` TEXT NULL,
            `individualCount` TEXT NULL,
            `occurrenceStatus` TEXT NULL,
            `eventDate` TEXT NULL,
            `year` TEXT NULL,
            `countryCode` TEXT NULL,
            `issue` TEXT NULL,
            PRIMARY KEY (`id`)
        ) ENGINE=InnoDB DEFAULT CHARSET=utf8mb4
    """)
    cur.execute(f"""
        CREATE TABLE IF NOT EXISTS {identifier(LOG)} (
            `source` VARCHAR(10) NOT NULL PRIMARY KEY,
            `rows_inserted` BIGINT UNSIGNED NOT NULL,
            `duration_seconds` DOUBLE NULL,
            `finished_at` TIMESTAMP NOT NULL DEFAULT CURRENT_TIMESTAMP
        ) ENGINE=InnoDB DEFAULT CHARSET=utf8mb4
    """)


def check_existing_target(cur):
    check_table_columns(cur, TARGET, ["id"] + COLUMNS)
    check_table_columns(cur, LOG, ["source", "rows_inserted", "duration_seconds", "finished_at"])
    # The target columns must really be TEXT; existing old structures
    # are not changed automatically by CREATE TABLE IF NOT EXISTS.
    cur.execute(f"SHOW COLUMNS FROM {identifier(TARGET)}")
    types = {row[0].lower(): row[1].lower() for row in cur.fetchall()}
    for col in COLUMNS:
        if col == "source":
            continue
        if not types[col.lower()].startswith("text") and not (
            col == "aphiaID" and types[col.lower()].startswith("varchar")
        ):
            raise RuntimeError(
                f"Target table has unexpected type for {col}: {types[col.lower()]}. "
                "Please choose new TARGET and LOG names."
            )


def import_source(conn, cur, source, query):
    cur.execute(
        f"SELECT rows_inserted FROM {identifier(LOG)} WHERE source = ?",
        (source,),
    )
    done = cur.fetchone()
    if done is not None:
        print(f"{source}: already completed ({done[0]:,} rows).", flush=True)
        return

    # Without a log, the target table must not contain rows of this source.
    # An index on source would be costly during the first load; therefore
    # this check is potentially slow for an already filled table.
    cur.execute(
        f"SELECT EXISTS(SELECT 1 FROM {identifier(TARGET)} WHERE source = ? LIMIT 1)",
        (source,),
    )
    if cur.fetchone()[0]:
        raise RuntimeError(
            f"{source}: target already contains data, but the import log is missing. "
            "Aborting to prevent a duplicate import."
        )

    print(f"{source}: Import startet ({datetime.now():%Y-%m-%d %H:%M:%S}) ...", flush=True)
    start = time.monotonic()
    try:
        cur.execute(f"INSERT INTO {identifier(TARGET)} ({COL_SQL}) {query}")
        count = cur.rowcount
        elapsed = time.monotonic() - start
        cur.execute(
            f"INSERT INTO {identifier(LOG)} "
            "(source, rows_inserted, duration_seconds) VALUES (?, ?, ?)",
            (source, count, elapsed),
        )
        conn.commit()
    except Exception:
        conn.rollback()
        raise

    print(
        f"{source}: {count:,} rows transferred; "
        f"duration {elapsed / 60:.1f} minutes.",
        flush=True,
    )


def main():
    print(f"Database: {DATABASE}")
    print(f"Sources: {GBIF_TABLE}, {OBIS_TABLE}")
    print(f"New target table: {TARGET}")
    print(f"Import-Log: {LOG}")
    print("No deduplication. Original tables stay unchanged.")
    print("Note: one very large transaction per source; cancelling rolls it back.\n")

    password = getpass.getpass("MariaDB-Passwort: ")
    conn = mariadb.connect(
        host=HOST,
        port=PORT,
        user=USER,
        password=password,
        database=DATABASE,
        autocommit=False,
    )
    cur = conn.cursor()
    started = time.monotonic()
    try:
        check_source_tables(cur)
        create_tables(cur)
        conn.commit()
        check_existing_target(cur)

        for source, query in SOURCES.items():
            import_source(conn, cur, source, query)

        cur.execute(
            f"SELECT source, rows_inserted, duration_seconds, finished_at "
            f"FROM {identifier(LOG)} ORDER BY source"
        )
        print("\nAbgeschlossene Importe:")
        for source, count, seconds, finished_at in cur.fetchall():
            duration = f"{seconds / 60:.1f} min" if seconds is not None else "unbekannt"
            print(f"  {source}: {count:,} rows, {duration}, {finished_at}")
        print(f"Gesamtlaufzeit dieses Starts: {(time.monotonic() - started) / 3600:.2f} h")
    finally:
        cur.close()
        conn.close()


if __name__ == "__main__":
    main()
