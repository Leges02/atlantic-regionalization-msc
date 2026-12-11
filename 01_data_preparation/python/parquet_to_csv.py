from pathlib import Path
import time
import duckdb

# ============================================================
# SETTINGS
# ============================================================

# Folder with the GBIF Parquet files
PARQUET_DIR = Path(
    r"D:\OBIS\obis_atlantic_bentos_all\daten"
)

# Zieldatei
CSV_DATEI = Path(
    r"D:\OBIS\obis_atlantic_bentos_all\daten\obis_atlantik_gesamt.csv"
)

TRENNZEICHEN = ";"

# ============================================================
# HILFSFUNKTION
# ============================================================

def sql_string(wert):
    return "'" + str(wert).replace("'", "''") + "'"


# ============================================================
# VORBEREITUNG
# ============================================================

start = time.time()

if not PARQUET_DIR.is_dir():
    raise FileNotFoundError(
        f"Parquet folder not found: {PARQUET_DIR}"
    )

dateien = sorted(PARQUET_DIR.rglob("*.parquet"))

if not dateien:
    raise RuntimeError("No Parquet files found.")

print(f"Parquet files found: {len(dateien):,}")

CSV_DATEI.parent.mkdir(parents=True, exist_ok=True)

if CSV_DATEI.exists():
    raise FileExistsError(
        f"CSV already exists: {CSV_DATEI}\n"
        "Please rename first or choose a new target path."
    )

# ============================================================
# PARQUET -> CSV
# ============================================================

con = duckdb.connect()

try:
    con.execute("SET memory_limit = '4GB'")
    con.execute("SET threads = 4")
    con.execute("SET enable_progress_bar = true")

    # Collect all Parquet files
    dateiliste = [
        str(p).replace("\\", "/")
        for p in dateien
    ]

    # Format file paths for SQL
    parquet_liste = ", ".join(
        sql_string(p) for p in dateiliste
    )

    csv_pfad = sql_string(
        str(CSV_DATEI).replace("\\", "/")
    )

    print("Starting merge ...", flush=True)

    con.execute(f"""
        COPY (
            SELECT *
            FROM read_parquet(
                [{parquet_liste}],
                union_by_name = true
            )
        )
        TO {csv_pfad}
        (
            FORMAT CSV,
            HEADER true,
            DELIMITER '{TRENNZEICHEN}',
            QUOTE '"',
            ESCAPE '"'
        )
    """)

    print("\nEXPORT COMPLETED")

    groesse_gb = CSV_DATEI.stat().st_size / (1024 ** 3)

    print(f"CSV file: {CSV_DATEI}")
    print(f"File size: {groesse_gb:.2f} GiB")
    print(
        f"Run time: {(time.time() - start) / 60:.1f} minutes"
    )

finally:
    con.close()