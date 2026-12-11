"""SeaLifeBase, WoRMS and MariaDB with GEBCO check results from R."""
import argparse
import csv
from contextlib import nullcontext
import getpass
import hashlib
import json
import math
import os
import re
import uuid
from collections import Counter
from functools import lru_cache

RANKS = ("kingdom", "phylum", "class", "order", "family", "genus", "species")
FIELDS = {
    "_source_row": "BIGINT PRIMARY KEY",
    "_depth_m": "DOUBLE",
    "_slb_status": "VARCHAR(32)",
    "_archive_reason": "VARCHAR(64)",
    "_worms_status": "VARCHAR(32)",
    "_aphia_id": "BIGINT",
    "_accepted_name": "TEXT",
    "_lineage_status": "VARCHAR(32)",
    "_lineage_json": "LONGTEXT",
    **{f"_tax_{rank}": "TEXT" for rank in RANKS},
    "_gebco_elevation_m": "DOUBLE",
    "_gebco_depth_m": "DOUBLE",
    "_depth_delta_m": "DOUBLE",
    "_bathymetry_status": "VARCHAR(32)",
}
MAIN = "atlantic_benthos"
OUTSIDE = "atlantic_benthos_outsider"


def ident(name):
    if not isinstance(name, str) or not name or len(name) > 64 or "\x00" in name:
        raise ValueError(f"Invalid SQL identifier: {name!r}")
    return "`" + name.replace("`", "``") + "`"


def table(name):
    parts = name.split(".")
    if len(parts) not in (1, 2):
        raise ValueError(f"Invalid table name: {name!r}")
    return ".".join(map(ident, parts))


def normalize_name(value):
    return " ".join(str(value or "").split()).casefold()


def aphia(value):
    value = str(value or "").strip()
    return int(value) if re.fullmatch(r"[0-9]+", value) and int(value) > 0 else None


def number(value):
    try:
        result = float(value)
    except (ValueError, TypeError):
        return None
    return result if math.isfinite(result) else None


class References:
    def __init__(self, cursor, config):
        self.cursor = cursor
        self.by_id = lru_cache(maxsize=100_000)(self.by_id)
        self.resolve = lru_cache(maxsize=100_000)(self.resolve)
        self.ecology = lru_cache(maxsize=100_000)(self.ecology)
        self.lineage = lru_cache(maxsize=100_000)(self.lineage)
        self.worms = config["worms"]
        self.slb = config["sealifebase"]
        self.wfields = ("id", "name", "status", "valid_id", "parent_id", "rank")
        for source, keys in ((self.worms, self.wfields), (self.slb, ("name", "benthic"))):
            cursor.execute(
                f"SELECT {', '.join(ident(source[key]) for key in keys)} "
                f"FROM {table(source['table'])} LIMIT 0"
            )
            cursor.fetchall()

    def fetch(self, source, fields, key, value):
        self.cursor.execute(
            f"SELECT {', '.join(ident(source[field]) for field in fields)} "
            f"FROM {table(source['table'])} WHERE {ident(source[key])} = %s",
            (value,),
        )
        return self.cursor.fetchall()

    def by_id(self, taxon_id):
        rows = self.fetch(self.worms, self.wfields, "id", taxon_id)
        if len(rows) > 1:
            raise ValueError(f"Several WoRMS rows for AphiaID {taxon_id}")
        return rows[0] if rows else None

    def accepted(self, row):
        visited = set()
        while row and (taxon_id := aphia(row[0])) and taxon_id not in visited:
            visited.add(taxon_id)
            target = aphia(row[3])
            if str(row[2]).strip().lower() == "accepted" and target in (None, taxon_id):
                return row if normalize_name(row[1]) else None
            row = self.by_id(target) if target else None
        return None

    def resolve(self, name, source_id):
        if source_id:
            row = self.by_id(source_id)
            if row:
                if name and normalize_name(row[1]) != normalize_name(name):
                    return "id_name_conflict", None
                accepted = self.accepted(row)
                return ("resolved_id", accepted) if accepted else ("invalid_chain", None)
        if not name:
            return "no_match", None
        rows = [
            row for row in self.fetch(self.worms, self.wfields, "name", name)
            if normalize_name(row[1]) == normalize_name(name)
        ]
        accepted = [self.accepted(row) for row in rows]
        if not rows:
            return "no_match", None
        if any(row is None for row in accepted):
            return "invalid_chain", None
        if len({aphia(row[0]) for row in accepted}) != 1:
            return "ambiguous_name", None
        return "resolved_name", accepted[0]

    def ecology(self, name):
        if not name:
            return "no_match"
        rows = [
            row for row in self.fetch(self.slb, ("name", "benthic"), "name", name)
            if normalize_name(row[0]) == normalize_name(name)
        ]
        if any(number(row[1]) == 1 for row in rows):
            return "benthic_1"
        return "no_benthic_1" if rows else "no_match"

    def lineage(self, taxon_id):
        path, visited = [], set()
        status = "complete"
        while taxon_id:
            if taxon_id in visited:
                status = "cycle"
                break
            row = self.by_id(taxon_id)
            if row is None:
                status = "missing_parent"
                break
            visited.add(taxon_id)
            path.append({"aphia_id": taxon_id, "name": row[1], "rank": row[5]})
            parent = row[4]
            taxon_id = aphia(parent)
            if taxon_id is None and str(parent or "").strip() not in ("", "0"):
                status = "invalid_parent"
        ranks = {}
        for entry in reversed(path):
            rank = str(entry["rank"] or "").strip().lower()
            if rank in RANKS:
                ranks[f"_tax_{rank}"] = entry["name"]
        return status, json.dumps(path[::-1], ensure_ascii=False), ranks


BATHY_FIELDS = (
    "_gebco_elevation_m", "_gebco_depth_m", "_depth_delta_m", "_bathymetry_status",
)


def sha256(path):
    with open(path, "rb") as handle:
        digest = hashlib.sha256()
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
        return digest.hexdigest()


def bathymetry_rows(handle, csv_path, config_path):
    metadata = json.loads(handle.readline())
    if metadata != {"format": 1, "csv_sha256": sha256(csv_path),
                    "config_sha256": sha256(config_path)}:
        raise ValueError("GEBCO results do not match CSV and configuration. Run R again.")
    rows = csv.DictReader(handle, strict=True)
    if rows.fieldnames != ["_source_row", "_depth_m", *BATHY_FIELDS]:
        raise ValueError("Unexpected columns in the GEBCO result file.")
    return rows


def read_bathymetry(rows, source_row, depth):
    row = next(rows, None)
    if row is None or None in row or None in row.values() or row["_source_row"] != str(source_row):
        raise ValueError(f"Missing or invalid GEBCO row for record {source_row}.")
    values = {}
    for field in ("_depth_m", *BATHY_FIELDS[:-1]):
        raw = row[field]
        values[field] = number(raw)
        if raw and values[field] is None:
            raise ValueError(f"Invalid GEBCO value in record {source_row}, Feld {field}.")
    r_depth = values.pop("_depth_m")
    if (depth is None) != (r_depth is None) or (
        depth is not None and not math.isclose(depth, r_depth, rel_tol=1e-12)
    ):
        raise ValueError(f"Depth interpretation in R and Python differs in record {source_row}.")
    values["_bathymetry_status"] = row["_bathymetry_status"]
    if values["_bathymetry_status"] not in {
        "within_tolerance", "deviation", "depth_missing", "grid_nodata",
        "land_or_zero", "outside_grid", "invalid_coordinates",
    }:
        raise ValueError(f"Unknown GEBCO status in record {source_row}.")
    return values


STEP5_COLUMNS = ("bathymetry_gebco", "gebco_depth", "depth_diff")


def step5_bathymetry(row, source_row, null_tokens):
    values = {}
    missing = null_tokens | {"", "na"}
    for column, field in zip(STEP5_COLUMNS, BATHY_FIELDS):
        raw = row[column].strip()
        value = None if raw.casefold() in missing else number(raw)
        if value is None and raw.casefold() not in missing:
            raise ValueError(f"Invalid STEP 5 value in record {source_row}: {column}")
        values[field] = value
    if values["_gebco_depth_m"] is None:
        status = "step5_no_gebco"
    elif values["_depth_delta_m"] is not None and values["_depth_delta_m"] <= 100:
        status = "step5_pass"
    else:
        raise ValueError(f"Record {source_row} does not follow the STEP 5 output rule.")
    values["_bathymetry_status"] = status
    return values


def scored(row, source_row, config, refs, bathymetry):
    cols = config["csv"]
    raw_depth = row[cols["depth"]]
    missing = raw_depth.strip().casefold() in config["null_tokens"]
    depth = None if missing else number(raw_depth)
    if depth is None and not missing:
        raise ValueError(f"CSV record {source_row}: invalid depth {raw_depth!r}")
    if depth is not None:
        depth *= config["depth_multiplier"]
        if not math.isfinite(depth) or depth < 0:
            raise ValueError(f"CSV record {source_row}: check sign/unit of the depth.")
    if bathymetry is None:
        bathymetry = step5_bathymetry(row, source_row, config["null_tokens"])
    else:
        bathymetry = read_bathymetry(bathymetry, source_row, depth)
    source_id = aphia(row[cols["aphia_id"]]) if cols.get("aphia_id") else None
    name = " ".join(row[cols["name"]].split())
    status, accepted = refs.resolve(name, source_id)
    ecology_statuses = {refs.ecology(name)}
    if accepted:
        ecology_statuses.add(refs.ecology(" ".join(accepted[1].split())))
    ecology = next(s for s in ("benthic_1", "no_benthic_1", "no_match") if s in ecology_statuses)
    result = {
        "_source_row": source_row, "_depth_m": depth, "_slb_status": ecology,
        "_worms_status": status,
    }
    if missing and ecology != "benthic_1":
        result["_archive_reason"] = "depth_null_without_benthic_1"
        return result
    if accepted:
        taxon_id = aphia(accepted[0])
        lineage_status, lineage_json, ranks = refs.lineage(taxon_id)
        result.update(ranks)
        result.update(_aphia_id=taxon_id, _accepted_name=accepted[1],
                      _lineage_status=lineage_status, _lineage_json=lineage_json)
    result.update(bathymetry)
    return result


def run(connection, csv_path, config, bathymetry, apply):
    read = connection.cursor()
    write = connection.cursor()
    stages = []
    try:
        refs = References(read, config)
        with open(csv_path, encoding=config["csv"].get("encoding", "utf-8-sig"), newline="") as source:
            reader = csv.DictReader(source, delimiter=config["csv"]["delimiter"], strict=True)
            headers = reader.fieldnames or []
            all_fields = headers + list(FIELDS)
            if len({field.casefold() for field in all_fields}) != len(all_fields):
                raise ValueError("Duplicate CSV columns or collision with an output column.")
            mapped = [config["csv"][key] for key in ("name", "depth")]
            if bathymetry is None:
                mapped.extend(STEP5_COLUMNS)
            else:
                mapped.extend(config["csv"][key] for key in ("lat", "lon"))
            if config["csv"].get("aphia_id"):
                mapped.append(config["csv"]["aphia_id"])
            if missing := set(mapped) - set(headers):
                raise ValueError(f"Missing CSV columns: {sorted(missing)}")
            column_sql = ", ".join(map(ident, all_fields))
            stats, batch = Counter(), []
            if apply:
                read.execute(
                    "SELECT TABLE_NAME FROM information_schema.TABLES "
                    "WHERE TABLE_SCHEMA = DATABASE() AND TABLE_NAME IN (%s, %s)", (MAIN, OUTSIDE),
                )
                if read.fetchall():
                    raise ValueError("At least one target table already exists.")
                token = uuid.uuid4().hex
                working, archive = f"ab_work_{token}", f"ab_archive_{token}"
                definitions = [f"{ident(col)} LONGTEXT" for col in headers]
                definitions += [f"{ident(col)} {kind}" for col, kind in FIELDS.items()]
                write.execute(f"CREATE TABLE {ident(working)} ({', '.join(definitions)}) ENGINE=InnoDB DEFAULT CHARSET=utf8mb4")
                stages.append(working)
                write.execute(f"CREATE TABLE {ident(archive)} LIKE {ident(working)}")
                stages.append(archive)
                insert_sql = (
                    f"INSERT INTO {ident(working)} ({column_sql}) "
                    f"VALUES ({', '.join(['%s'] * len(all_fields))})"
                )
            for index, row in enumerate(reader, 1):
                if None in row or any(value is None for value in row.values()):
                    raise ValueError(f"CSV record {index}: number of columns differs from the header.")
                result = scored(row, index, config, refs, bathymetry)
                stats["eingelesen"] += 1
                stats["archiviert" if result.get("_archive_reason") else "behalten"] += 1
                for field in ("_worms_status", "_slb_status", "_bathymetry_status", "_lineage_status"):
                    if field in result:
                        stats[f"{field}.{result[field]}"] += 1
                if apply:
                    batch.append(tuple(row[col] for col in headers) + tuple(result.get(col) for col in FIELDS))
                    if len(batch) >= 250:
                        write.executemany(insert_sql, batch)
                        batch.clear()
            if bathymetry is not None and next(bathymetry, None) is not None:
                raise ValueError("The GEBCO file contains additional records.")
            if apply:
                if batch:
                    write.executemany(insert_sql, batch)
                condition = "`_archive_reason` IS NOT NULL"
                write.execute(
                    f"INSERT INTO {ident(archive)} ({column_sql}) SELECT {column_sql} "
                    f"FROM {ident(working)} WHERE {condition}"
                )
                if write.rowcount != stats["archiviert"]:
                    raise RuntimeError("Number of archived rows does not match.")
                write.execute(f"DELETE FROM {ident(working)} WHERE {condition}")
                if write.rowcount != stats["archiviert"]:
                    raise RuntimeError("Number of deleted rows does not match.")
                write.execute(f"SELECT COUNT(*) FROM {ident(working)}")
                if write.fetchone()[0] != stats["behalten"]:
                    raise RuntimeError("Number of remaining rows does not match.")
                connection.commit()
                write.execute(
                    f"RENAME TABLE {ident(working)} TO {ident(MAIN)}, "
                    f"{ident(archive)} TO {ident(OUTSIDE)}"
                )
                stages.clear()
            print(json.dumps(dict(stats), ensure_ascii=False, indent=2, sort_keys=True))
    finally:
        connection.rollback()
        for stage in stages:
            write.execute(f"DROP TABLE IF EXISTS {ident(stage)}")
        read.close()
        write.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", default="atlantic_benthos_combined.csv")
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--bathymetry", help="GEBCO hand-over file (default: gebco_results.csv)")
    source.add_argument("--step5", action="store_true",
                        help="The file selected with --csv is the filtered STEP 5 CSV")
    parser.add_argument("--config", default="config.example.json")
    parser.add_argument("--apply", action="store_true", help="Ergebnistabellen in MariaDB anlegen")
    args = parser.parse_args()
    with open(args.config, encoding="utf-8") as handle:
        config = json.load(handle)
    config["null_tokens"] = {token.strip().casefold() for token in config["null_tokens"]}
    if args.step5:
        config["csv"].update(encoding="utf-8-sig", delimiter=",")
    if args.step5 and (args.csv == "atlantic_benthos_combined.csv" or
                       number(config["depth_multiplier"]) != 1):
        parser.error("--step5 expects the STEP 5 output file with --csv and depth_multiplier = 1.")
    for key, allow_zero in (("tolerance_m", True), ("depth_multiplier", False)):
        value = number(config[key])
        if value is None or (value < 0 if allow_zero else value == 0):
            parser.error(f"Invalid parameter: {key}")
        config[key] = value

    try:
        import pymysql
    except ModuleNotFoundError as error:
        import sys

        parser.exit(
            1,
            f"Python-Modul fehlt: {error.name}\n"
            f'Installation for this interpreter: "{sys.executable}" '
            "-m pip install PyMySQL\n",
        )

    settings = dict(config["mariadb"])
    password = os.environ.get("BENTHOS_DB_PASSWORD")
    if password is None:
        password = getpass.getpass("MariaDB-Passwort: ")
    input_context = nullcontext() if args.step5 else open(
        args.bathymetry or "gebco_results.csv", encoding="utf-8", newline=""
    )
    with input_context as handle:
        bathymetry = None if handle is None else bathymetry_rows(handle, args.csv, args.config)
        with pymysql.connect(
            **settings, password=password, charset="utf8mb4", autocommit=False
        ) as connection:
            run(connection, args.csv, config, bathymetry, args.apply)


if __name__ == "__main__":
    main()
