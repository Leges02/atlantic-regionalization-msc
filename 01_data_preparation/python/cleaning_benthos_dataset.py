"""Resumable, logged cleaning of a large MariaDB table.

Installation: pip install mariadb
Start: python atlantic_benthos_cleaning.py

WARNING: permanently deletes data from TARGET after explicit confirmation.
Make a backup first. Do not make parallel changes to TARGET during a run.
No automatic removal of duplicates.
"""

import getpass
import time
from datetime import datetime

import mariadb

HOST = "localhost"
PORT = 3306
USER = "root"
DATABASE = "masterthesis"
TARGET = "atlantic_benthos_combined"
CLEANING_LOG = "atlantic_benthos_cleaning_log"
PROGRESS = "atlantic_benthos_cleaning_progress"
BATCH_SIZE = 100_000  # Number of ID positions examined per block, not a deletion limit

# Only explicitly allowed columns, never free SQL expressions from input.
ALLOWED_COLUMNS = (
    "class", "phylum", "kingdom", "order", "family", "genus",
    "basisOfRecord", "occurrenceStatus", "source", "taxonRank",
)


def q(identifier):
    """Nur interne, fest definierte SQL-Bezeichner quoten."""
    return "`" + identifier.replace("`", "``") + "`"


def check_schema(cur):
    cur.execute("SELECT COLUMN_NAME FROM information_schema.COLUMNS "
                "WHERE TABLE_SCHEMA=? AND TABLE_NAME=?", (DATABASE, TARGET))
    names = {row[0] for row in cur.fetchall()}
    if not names:
        raise RuntimeError(f"Zieltabelle {TARGET} does not exist.")
    if "id" not in names:
        raise RuntimeError("The target table needs the numeric primary key column 'id'.")
    cur.execute("SELECT COLUMN_NAME FROM information_schema.KEY_COLUMN_USAGE "
                "WHERE TABLE_SCHEMA=? AND TABLE_NAME=? AND CONSTRAINT_NAME='PRIMARY'",
                (DATABASE, TARGET))
    if [row[0] for row in cur.fetchall()] != ["id"]:
        raise RuntimeError("The column 'id' must be the only primary key.")
    available = [name for name in ALLOWED_COLUMNS if name in names]
    if not available:
        raise RuntimeError("No supported filter columns available.")
    return available


def create_aux_tables(cur, conn):
    # The existing cleaning log table is NOT changed or deleted.
    cur.execute(f"""CREATE TABLE IF NOT EXISTS {q(CLEANING_LOG)} (
        id BIGINT UNSIGNED NOT NULL AUTO_INCREMENT PRIMARY KEY,
        zeitpunkt DATETIME NOT NULL DEFAULT CURRENT_TIMESTAMP,
        schritt VARCHAR(150) NOT NULL,
        beschreibung TEXT NULL,
        anzahl_vorher BIGINT UNSIGNED NULL,
        anzahl_geloescht BIGINT UNSIGNED NULL,
        anzahl_nachher BIGINT UNSIGNED NULL,
        sql_befehl LONGTEXT NULL
    ) ENGINE=InnoDB DEFAULT CHARSET=utf8mb4""")
    cur.execute(f"""CREATE TABLE IF NOT EXISTS {q(PROGRESS)} (
        run_id BIGINT UNSIGNED NOT NULL AUTO_INCREMENT PRIMARY KEY,
        target_table VARCHAR(128) NOT NULL,
        filter_column VARCHAR(128) NOT NULL,
        filter_value VARCHAR(500) NOT NULL,
        status VARCHAR(20) NOT NULL,
        started_at DATETIME NOT NULL DEFAULT CURRENT_TIMESTAMP,
        finished_at DATETIME NULL,
        initial_total BIGINT UNSIGNED NOT NULL,
        initial_matches BIGINT UNSIGNED NOT NULL,
        last_id BIGINT UNSIGNED NOT NULL DEFAULT 0,
        deleted_total BIGINT UNSIGNED NOT NULL DEFAULT 0,
        batches_done BIGINT UNSIGNED NOT NULL DEFAULT 0,
        log_id BIGINT UNSIGNED NULL,
        UNIQUE KEY unique_filter (target_table, filter_column, filter_value)
    ) ENGINE=InnoDB DEFAULT CHARSET=utf8mb4""")
    conn.commit()
    cur.execute("SELECT COLUMN_NAME FROM information_schema.COLUMNS "
                "WHERE TABLE_SCHEMA=? AND TABLE_NAME=?", (DATABASE, CLEANING_LOG))
    actual = {row[0] for row in cur.fetchall()}
    required = {"id", "schritt", "beschreibung", "anzahl_vorher", "anzahl_geloescht", "anzahl_nachher", "sql_befehl"}
    if missing := required - actual:
        raise RuntimeError(f"Cleaning log has missing columns: {sorted(missing)}")


def choose_filter(available):
    print("\nSupported filter columns:")
    for i, col in enumerate(available, 1):
        print(f"  {i:2}. {col}")
    choice = input("Number of the filter column: ").strip()
    if not choice.isdigit() or not 1 <= int(choice) <= len(available):
        raise ValueError("Invalid column selection.")
    column = available[int(choice) - 1]
    value = input(f"Exact value for {column} (z. B. Mammalia): ").strip()
    if not value or len(value) > 500:
        raise ValueError("Filter value must be between 1 and 500 characters long.")
    return column, value


def get_run(cur, column, value):
    cur.execute(f"""SELECT run_id, status, initial_total, initial_matches,
                       last_id, deleted_total, batches_done
                FROM {q(PROGRESS)}
                WHERE target_table=? AND filter_column=? AND filter_value=?""",
                (TARGET, column, value))
    return cur.fetchone()


def new_run(cur, conn, column, value):
    print("\nCounting current records. This can take a few minutes ...", flush=True)
    cur.execute(f"SELECT COUNT(*) FROM {q(TARGET)}")
    total = cur.fetchone()[0]
    cur.execute(f"SELECT COUNT(*) FROM {q(TARGET)} WHERE {q(column)} = ?", (value,))
    matches = cur.fetchone()[0]
    print(f"Gesamtbestand vorher: {total:,}")
    print(f"Matches for {column} = {value!r}: {matches:,}")
    if matches == 0:
        print("No matching rows. No deletion and no new log entry.")
        return None
    print("WARNING: these matches will be permanently deleted from the target table.")
    if input("Type DELETE exactly to start: ").strip() != "DELETE":
        print("Cancelled; no data deleted.")
        return None
    cur.execute(f"""INSERT INTO {q(PROGRESS)}
        (target_table, filter_column, filter_value, status, initial_total, initial_matches)
        VALUES (?, ?, ?, 'running', ?, ?)""",
        (TARGET, column, value, total, matches))
    run_id = cur.lastrowid
    conn.commit()
    return run_id


def resume_run(cur, column, value, row):
    run_id, status, initial_total, initial_matches, last_id, deleted_total, batches_done = row
    if status == "completed":
        print(f"This filter has already been completed (run {run_id}, {deleted_total:,} deleted).")
        return None
    if status != "running":
        raise RuntimeError(f"Unbekannter Status {status!r} for run {run_id}.")
    print(f"\nIncomplete run {run_id} found:")
    print(f"  Original matches: {initial_matches:,}")
    print(f"  Already deleted:        {deleted_total:,}")
    print(f"  Completed blocks:       {batches_done:,}")
    print(f"  Last checked ID:        {last_id:,}")
    if input("Zum Fortsetzen exakt FORTSETZEN eingeben: ").strip() != "FORTSETZEN":
        print("Cancelled; no further data deleted.")
        return None
    return run_id


def process(cur, conn, run_id, column, value):
    started = time.monotonic()
    while True:
        # Determine the limit via the primary key; no OFFSET over millions of rows.
        # OFFSET applies only within the next small ID block.
        cur.execute(f"SELECT id FROM {q(TARGET)} WHERE id > "
                    f"(SELECT last_id FROM {q(PROGRESS)} WHERE run_id=?) "
                    f"ORDER BY id LIMIT 1 OFFSET {BATCH_SIZE - 1}", (run_id,))
        boundary = cur.fetchone()
        if boundary:
            upper_id = boundary[0]
        else:
            cur.execute(f"SELECT MAX(id) FROM {q(TARGET)} WHERE id > "
                        f"(SELECT last_id FROM {q(PROGRESS)} WHERE run_id=?)", (run_id,))
            upper_id = cur.fetchone()[0]
        if upper_id is None:
            break

        # One transaction covers deletion AND progress mark.
        # On cancellation, both are rolled back together.
        try:
            cur.execute(f"SELECT last_id FROM {q(PROGRESS)} WHERE run_id=? FOR UPDATE", (run_id,))
            last_id = cur.fetchone()[0]
            cur.execute(f"DELETE FROM {q(TARGET)} "
                        f"WHERE id > ? AND id <= ? AND {q(column)} = ?",
                        (last_id, upper_id, value))
            removed = cur.rowcount  # Save immediately after DELETE!
            cur.execute(f"""UPDATE {q(PROGRESS)}
                        SET last_id=?, deleted_total=deleted_total+?,
                            batches_done=batches_done+1
                        WHERE run_id=?""", (upper_id, removed, run_id))
            conn.commit()
        except Exception:
            conn.rollback()
            raise
        cur.execute(f"SELECT deleted_total, batches_done FROM {q(PROGRESS)} WHERE run_id=?", (run_id,))
        deleted_total, batches_done = cur.fetchone()
        print(f"Block {batches_done:,}: up to ID {upper_id:,} checked; "
              f"in diesem Block {removed:,} deleted; total {deleted_total:,}; "
              f"{(time.monotonic() - started) / 60:.1f} min", flush=True)

    # Final check: with parallel changes or inconsistent progress counts,
    # do NOT write a misleading completion entry.
    print("\nFinal check of the matches ...", flush=True)
    cur.execute(f"SELECT COUNT(*) FROM {q(TARGET)} WHERE {q(column)} = ?", (value,))
    remaining = cur.fetchone()[0]
    cur.execute(f"SELECT initial_total, initial_matches, deleted_total FROM {q(PROGRESS)} WHERE run_id=?", (run_id,))
    initial_total, initial_matches, deleted_total = cur.fetchone()
    if remaining != 0 or deleted_total != initial_matches:
        raise RuntimeError(
            f"Abschluss verweigert: verbleibende Treffer={remaining:,}, "
            f"deleted={deleted_total:,}, originally counted={initial_matches:,}. "
            "Progress is saved; please check changes to the table."
        )
    cur.execute(f"SELECT COUNT(*) FROM {q(TARGET)}")
    final_total = cur.fetchone()[0]
    if final_total != initial_total - deleted_total:
        raise RuntimeError(
            f"Completion refused: current total {final_total:,}, "
            f"erwartet {initial_total - deleted_total:,}. "
            "There may have been parallel changes."
        )

    # Summary and completion status in ONE transaction.
    description = (f"Filter {column} = {value!r}; deleted in blocks; "
                   f"{deleted_total} records; run ID {run_id}. "
                   "Counts checked immediately before start and after completion.")
    sql_text = f"DELETE FROM `{TARGET}` WHERE `{column}` = {value!r} (in ID blocks)"
    try:
        cur.execute(f"""INSERT INTO {q(CLEANING_LOG)}
                    (schritt, beschreibung, anzahl_vorher,
                     anzahl_geloescht, anzahl_nachher, sql_befehl)
                    VALUES (?, ?, ?, ?, ?, ?)""",
                    (f"{column} = {value}"[:150], description, initial_total,
                     deleted_total, final_total, sql_text))
        log_id = cur.lastrowid
        cur.execute(f"""UPDATE {q(PROGRESS)}
                    SET status='completed', finished_at=?, log_id=?
                    WHERE run_id=? AND status='running'""",
                    (datetime.now(), log_id, run_id))
        conn.commit()
    except Exception:
        conn.rollback()
        raise
    print("\nCleaning completed successfully.")
    print(f"Vorher: {initial_total:,} | Deleted: {deleted_total:,} | Nachher: {final_total:,}")
    print(f"Cleaning-Log-Eintrag: id={log_id}; Fortschrittslauf: run_id={run_id}")


def main():
    print("MariaDB cleaning – no automatic deletion")
    password = getpass.getpass("MariaDB-Passwort: ")
    conn = mariadb.connect(host=HOST, port=PORT, user=USER,
                           password=password, database=DATABASE,
                           autocommit=False)
    cur = conn.cursor()
    try:
        available = check_schema(cur)
        create_aux_tables(cur, conn)
        column, value = choose_filter(available)
        existing = get_run(cur, column, value)
        if existing:
            run_id = resume_run(cur, column, value, existing)
        else:
            run_id = new_run(cur, conn, column, value)
        if run_id is not None:
            process(cur, conn, run_id, column, value)
    except Exception:
        conn.rollback()
        raise
    finally:
        cur.close()
        conn.close()


if __name__ == "__main__":
    main()
