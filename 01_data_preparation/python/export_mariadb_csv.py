"""Export a MariaDB table as CSV with limited memory use."""

import argparse
import csv
import getpass
import os
from contextlib import closing
from pathlib import Path
from tempfile import NamedTemporaryFile


def export_table(connection, table, output, batch_size, delimiter):
    if output.exists():
        raise FileExistsError(f"Target file already exists: {output}")

    quoted_table = "`" + table.replace("`", "``") + "`"
    temporary_path = None
    row_count = 0
    try:
        with closing(connection.cursor(buffered=False)) as cursor:
            cursor.execute(f"SELECT * FROM {quoted_table}")
            with NamedTemporaryFile(
                mode="w", encoding="utf-8", newline="",
                dir=output.parent, prefix=".mariadb-export-", suffix=".tmp",
                delete=False,
            ) as handle:
                temporary_path = Path(handle.name)
                writer = csv.writer(handle, delimiter=delimiter)
                writer.writerow(column[0] for column in cursor.description)
                while rows := cursor.fetchmany(batch_size):
                    writer.writerows(rows)
                    row_count += len(rows)
                    print(f"{row_count:,} rows exported", flush=True)

        # Publish only after the export is complete. An existing
        # target is kept even with two simultaneous exports.
        os.link(temporary_path, output)
    finally:
        if temporary_path is not None:
            temporary_path.unlink(missing_ok=True)

    return row_count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", required=True, help="Table name without database prefix")
    parser.add_argument("--output", required=True, type=Path, help="Path to the new CSV")
    parser.add_argument("--database", default="masterthesis")
    parser.add_argument("--host", default="localhost")
    parser.add_argument("--port", type=int, default=3306)
    parser.add_argument("--user", default="root")
    parser.add_argument("--batch-size", type=int, default=50_000)
    parser.add_argument("--delimiter", choices=[",", ";"], default=",")
    args = parser.parse_args()
    if args.batch_size < 1:
        parser.error("--batch-size muss mindestens 1 sein")
    if args.output.exists():
        parser.error(f"Target file already exists: {args.output}")
    args.output.parent.mkdir(parents=True, exist_ok=True)

    import mariadb

    password = getpass.getpass("MariaDB-Passwort: ")
    with closing(mariadb.connect(
        host=args.host, port=args.port, user=args.user, password=password,
        database=args.database, autocommit=True,
    )) as connection:
        count = export_table(
            connection, args.table, args.output, args.batch_size, args.delimiter,
        )
    print(f"Done: {count:,} Datenzeilen in {args.output}")


if __name__ == "__main__":
    main()
