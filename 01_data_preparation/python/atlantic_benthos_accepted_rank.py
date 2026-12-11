"""Adds WoRMS and SeaLifeBase information to the GEBCO-checked MariaDB records."""
import getpass
import json
import os
import re
import sys
import uuid
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

try:
    import pymysql
except ModuleNotFoundError:
    raise SystemExit(f'PyMySQL fehlt. Installation: "{sys.executable}" -m pip install PyMySQL')

RANKS = ("kingdom", "phylum", "class", "order", "family", "genus", "species")
SOURCE = "atlantic_benthos_final_gebco_checked"
TARGET = "atlantic_benthos_accepted_rank"
NEW_FIELDS = {
    "aphiaID_accepted": "BIGINT NULL",
    "scientificname_accepted": "VARCHAR(200) NULL",
    "slb_status": "VARCHAR(8) NOT NULL DEFAULT 'no_match'",
}
ROW_KEY = "__ab_work_row"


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
    key = " ".join(str(value or "").split()).casefold()
    return "" if key in {"na", "null", r"\n"} else key


def aphia(value):
    value = str(value or "").strip()
    return int(value) if re.fullmatch(r"[0-9]+", value) and int(value) > 0 else None


class ConflictingAphiaID(Exception):
    """Several different WoRMS assignments for one AphiaID."""


class References:
    def __init__(self, cursor, config):
        self.cursor = cursor
        self.rows_for_id = lru_cache(maxsize=100_000)(self.rows_for_id)
        self.rows_for_name = lru_cache(maxsize=100_000)(self.rows_for_name)
        self.by_id = lru_cache(maxsize=100_000)(self.by_id)
        self.resolve = lru_cache(maxsize=100_000)(self.resolve)
        self.ranked_taxa = defaultdict(set)
        self.hierarchy = lru_cache(maxsize=100_000)(self.hierarchy)
        self.worms = {"table": "taxon", **config.get("worms", {})}
        self.slb = {
            "table": "sealifebase_ecology_crlf_v2", "family": "Family", "benthic": "Benthic",
            **config.get("sealifebase", {}),
        }
        self.wfields = ("id", "name", "status", "valid_id", "parent_id", "rank")
        worms_name = self.worms["table"]
        self.worms_projection = None
        self.native_taxon = None
        if worms_name.rsplit(".", 1)[-1].casefold() == "taxon":
            self.wfields += ("authorship", "accepted_name", "accepted_ref")
            # Darwin Core references usually point to the textual taxonID.
            base = self.native_taxon = table(worms_name)
            self.worms_projection = (
                "SELECT t.aphiaID AS aphia_id, t.scientificName AS scientific_name, "
                "t.taxonomicStatus AS taxonomic_status, "
                "CASE WHEN LOWER(TRIM(t.taxonomicStatus)) = 'accepted' "
                "THEN t.aphiaID ELSE a.aphiaID END AS accepted_aphia_id, "
                "COALESCE(NULLIF(p.aphiaID, 0), CONCAT('unresolved:', "
                "NULLIF(NULLIF(TRIM(t.parentNameUsageID), ''), '0'))) "
                "AS parent_aphia_id, t.taxonRank AS taxon_rank, "
                "t.scientificNameAuthorship AS authorship, "
                "t.acceptedNameUsage AS accepted_name, t.acceptedNameUsageID AS accepted_ref "
                f"FROM {base} t "
                f"LEFT JOIN {base} a ON a.taxonID = NULLIF(TRIM(t.acceptedNameUsageID), '') "
                f"LEFT JOIN {base} p ON p.taxonID = NULLIF(TRIM(t.parentNameUsageID), '')"
            )
            self.worms = dict(zip(self.wfields, (
                "aphia_id", "scientific_name", "taxonomic_status",
                "accepted_aphia_id", "parent_aphia_id", "taxon_rank",
                "authorship", "accepted_name", "accepted_ref",
            )))
        if self.native_taxon is None:
            raise ValueError("For the rank match, worms.table must point to the WoRMS table taxon.")
        try:
            cursor.execute(self.select(self.worms, self.wfields) + " LIMIT 0")
            cursor.fetchall()
        except pymysql.MySQLError as error:
            raise ValueError(f"Check the WoRMS source: {error}") from error

        try:
            cursor.execute(self.select(self.slb, ("family",)) +
                           f" WHERE {ident(self.slb['benthic'])} = 1")
            self.benthic_families = {
                key for (family,) in cursor.fetchall() if (key := normalize_name(family))
            }
        except pymysql.MySQLError as error:
            raise ValueError(f"Check the SeaLifeBase source: {error}") from error
        print(f"SeaLifeBase: {len(self.benthic_families):,} families with Benthic = 1.",
              flush=True)

    def select(self, source, fields):
        if source is self.worms and self.worms_projection is not None:
            origin = f"({self.worms_projection}) AS worms_taxa"
        else:
            origin = table(source["table"])
        return f"SELECT {', '.join(ident(source[field]) for field in fields)} FROM {origin}"

    def fetch(self, source, fields, key, value):
        query = self.select(source, fields) + f" WHERE {ident(source[key])} = %s"
        self.cursor.execute(query, (value,))
        return self.cursor.fetchall()

    def rows_for_id(self, taxon_id):
        return set(map(tuple, self.fetch(self.worms, self.wfields, "id", taxon_id)))

    def by_id(self, taxon_id):
        rows = {row[:6] for row in self.rows_for_id(taxon_id)}
        if len(rows) > 1:
            raise ConflictingAphiaID(taxon_id)
        return next(iter(rows), None)

    @staticmethod
    def name_forms(row):
        bare = normalize_name(row[1])
        authorship = normalize_name(row[6]) if len(row) > 6 else ""
        forms = {bare}
        if bare and authorship:
            forms.add(f"{bare} {authorship}")
        return forms - {""}

    def rows_for_name(self, name):
        words = name.split()
        key = normalize_name(name)
        for length in range(len(words), 0, -1):
            search = " ".join(words[:length])
            rows = {
                tuple(row) for row in self.fetch(self.worms, self.wfields, "name", search)
                if key in self.name_forms(row)
            }
            if rows or not self.native_taxon:
                return rows
        return set()

    def accepted_taxa(self, rows):
        visited, terminals = set(), {}
        pending = list(rows)
        while pending:
            row = pending.pop()
            if row in visited:
                continue
            visited.add(row)
            taxon_id, target_id = aphia(row[0]), aphia(row[3])
            if normalize_name(row[2]) == "accepted":
                if taxon_id and normalize_name(row[1]) and target_id in (None, taxon_id):
                    key = (taxon_id, normalize_name(row[1]))
                    terminals[key] = min(terminals.get(key, row[1]), row[1])
                continue

            accepted_name = ""
            if self.native_taxon:
                accepted_name = " ".join(str(row[7] or "").split())
                ref = str(row[8] or "").strip()
            targets = self.rows_for_id(target_id) if target_id and target_id != taxon_id else set()
            if not targets and self.native_taxon and normalize_name(ref) and ref != "0":
                self.cursor.execute(
                    f"SELECT aphiaID FROM {self.native_taxon} WHERE taxonID = %s", (ref,)
                )
                ids = {aphia(value) for (value,) in self.cursor.fetchall()} - {None, taxon_id}
                if not ids:
                    lsid = re.fullmatch(r"urn:lsid:marinespecies[.]org:taxname:(\d+)", ref,
                                        flags=re.IGNORECASE)
                    hinted = aphia(lsid[1] if lsid else ref)
                    if hinted and hinted != taxon_id:
                        ids.add(hinted)
                targets = {candidate for candidate_id in ids
                           for candidate in self.rows_for_id(candidate_id)}
            if accepted_name:
                key = normalize_name(accepted_name)
                targets = {candidate for candidate in targets if key in self.name_forms(candidate)}
            if targets:
                pending.extend(targets)
            elif self.native_taxon and normalize_name(accepted_name):
                pending.extend(candidate for candidate in self.rows_for_name(accepted_name)
                               if normalize_name(candidate[2]) == "accepted")
        return terminals

    def index_ranks(self, cursor, wanted):
        if not wanted:
            return
        columns = ", ".join(map(ident, (*RANKS[:-1], "specificEpithet")))
        cursor.execute(
            "SELECT aphiaID, scientificName, taxonomicStatus, NULL, NULL, taxonRank, "
            f"scientificNameAuthorship, acceptedNameUsage, acceptedNameUsageID, {columns} "
            f"FROM {self.native_taxon}"
        )
        for row in cursor:
            rank = normalize_name(row[5])
            if rank not in RANKS:
                continue
            ancestry = tuple(normalize_name(value) for value in row[9:-1])
            if rank == "species":
                species = normalize_name(row[-1])
                genus = ancestry[-1]
                names = {f"{genus} {species}" if genus and species else ""}
                # An explicit WoRMS species row can also carry a canonical binomial.
                name = normalize_name(row[1])
                if len(name.split()) == 2:
                    names.add(name)
            else:
                names = {ancestry[RANKS.index(rank)], normalize_name(row[1])}
            for name in names - {""}:
                if (rank, name) in wanted:
                    self.ranked_taxa[rank, name].add((tuple(row[:9]), ancestry))

    def resolve(self, rank, name, ancestors):
        rows = self.ranked_taxa.get((rank, name), ())
        if not rows:
            return None, "rangname_nicht_in_taxon"
        matches = {row: self.accepted_taxa((row,)) for row, _ in rows}
        choices = {key: display for found in matches.values() for key, display in found.items()}
        if not choices:
            return None, "akzeptierter_eintrag_fehlt"
        if len(choices) > 1 or any(not found for found in matches.values()):
            compatible = {
                row for row, ranked in rows
                if all(not expected or not actual or expected == actual
                       for expected, actual in zip(ancestors, ranked))
            }
            if not compatible:
                return None, "hierarchie_widerspricht_taxon"
            choices = {
                key: display for row in compatible for key, display in matches[row].items()
            }
            if len(choices) > 1:
                return None, "mehrere_akzeptierte_eintraege"
            if not choices or any(not matches[row] for row in compatible):
                return None, "gleichnamiger_eintrag_offen"
        (taxon_id, _), display = next(iter(choices.items()))
        return (taxon_id, display), "zugeordnet"

    def hierarchy(self, taxon_id):
        ranks, visited = {}, set()
        if self.native_taxon:
            direct_ranks = RANKS[:-1]
            cols = ", ".join(map(ident, (*direct_ranks, "specificEpithet")))
            self.cursor.execute(
                f"SELECT {cols} FROM {self.native_taxon} WHERE aphiaID = %s", (taxon_id,)
            )
            rows = self.cursor.fetchall()
            for index, rank in enumerate(direct_ranks):
                choices = {str(row[index]).strip() for row in rows if normalize_name(row[index])}
                if len(choices) == 1:
                    ranks[rank] = choices.pop()
            species = {
                f"{str(row[-2]).strip()} {str(row[-1]).strip()}" for row in rows
                if normalize_name(row[-2]) and normalize_name(row[-1])
            }
            if len(species) == 1:
                ranks["species"] = species.pop()

        ancestors = {}
        while taxon_id and taxon_id not in visited:
            visited.add(taxon_id)
            try:
                row = self.by_id(taxon_id)
            except ConflictingAphiaID:
                break
            if row is None:
                break
            rank = normalize_name(row[5])
            if rank in RANKS and normalize_name(row[1]):
                ancestors.setdefault(rank, row[1])
            taxon_id = aphia(row[4])
        ranks.update(ancestors)
        return ranks


def rank_lookup(row):
    rank = normalize_name(row["taxonRank"])
    if rank in RANKS:
        limit = RANKS.index(rank)
    elif rank in ("subspecies", "variety", "form", "infraspecies"):
        limit = RANKS.index("species")
    elif rank in ("subgenus", "tribe", "subfamily"):
        limit = RANKS.index("genus" if rank == "subgenus" else "family")
    elif not rank:
        limit = len(RANKS) - 1
    else:
        return None, "", ()

    for index in range(limit, -1, -1):
        current = RANKS[index]
        value = normalize_name(row[current])
        if current == "species" and value.split()[-1:] in (
            ["sp"], ["sp."], ["spp"], ["spp."], ["indet"], ["indet."],
        ):
            continue
        if not value:
            continue
        ancestors = tuple(normalize_name(row[column]) for column in RANKS[:index])
        if current == "species":
            parts = value.split()
            if len(parts) == 1:
                genus = ancestors[-1]
                if not genus:
                    return current, "", ancestors
                value = f"{genus} {value}"
            elif len(parts) != 2:
                return current, "", ancestors
        return current, value, ancestors
    return None, "", ()


def enrich(row, refs):
    rank, name, ancestors = rank_lookup(row)
    accepted, reason = refs.resolve(rank, name, ancestors) if name else (None, "rangname_fehlt")
    hierarchy = refs.hierarchy(aphia(accepted[0])) if accepted else {}
    values = tuple(
        row[rank] if normalize_name(row[rank]) else hierarchy.get(rank, row[rank])
        for rank in RANKS
    )
    family = values[RANKS.index("family")]
    slb_status = "match" if normalize_name(family) in refs.benthic_families else "no_match"
    return ((*values, aphia(accepted[0]) if accepted else None,
             accepted[1] if accepted else None, slb_status), reason)


def run(connection, config):
    source, target = ident(SOURCE), ident(TARGET)
    working = ident(f"ab_work_{uuid.uuid4().hex}")
    work_exists = False
    batch_size = 500
    fields = ("taxonRank", *RANKS)
    output_fields = (*RANKS, *NEW_FIELDS)
    row_key = ident(ROW_KEY)
    try:
        with connection.cursor() as cursor:
            cursor.execute(
                "SELECT TABLE_NAME FROM information_schema.TABLES "
                "WHERE TABLE_SCHEMA = DATABASE() AND TABLE_NAME = %s", (TARGET,)
            )
            if cursor.fetchone():
                raise ValueError(f"Target table {TARGET} already exists.")
            cursor.execute(f"SHOW COLUMNS FROM {source}")
            schema = cursor.fetchall()
            original_cols = [row[0] for row in schema]
            if missing := set(fields) - set(original_cols):
                raise ValueError(f"Missing columns in {SOURCE}: {sorted(missing)}")
            if {*NEW_FIELDS, ROW_KEY} & set(original_cols):
                raise ValueError("The source already contains one of the new columns.")
            if any("auto_increment" in row[5] for row in schema):
                raise ValueError("The source table already has an AUTO_INCREMENT column.")
            refs = References(cursor, config)

            cursor.execute(f"CREATE TABLE {working} LIKE {source}")
            work_exists = True
            changes = [f"ADD COLUMN {row_key} BIGINT UNSIGNED NOT NULL AUTO_INCREMENT UNIQUE"]
            # Widen rank columns in the copy so full scientific names fit.
            changes.extend(f"MODIFY COLUMN {ident(rank)} TEXT NULL" for rank in RANKS)
            changes.extend(f"ADD COLUMN {ident(col)} {kind}" for col, kind in NEW_FIELDS.items())
            cursor.execute(f"ALTER TABLE {working} ENGINE=InnoDB, " + ", ".join(changes))
            original = ", ".join(map(ident, original_cols))
            cursor.execute(f"INSERT INTO {working} ({original}) SELECT {original} FROM {source}")
            loaded = cursor.rowcount
            print(f"{loaded:,} rows copied. WoRMS and family matching starts …", flush=True)

            projected = ", ".join(map(ident, fields))
            wanted = set()
            # Read all source keys without keeping the observations in memory.
            with connection.cursor(pymysql.cursors.SSCursor) as stream:
                stream.execute(f"SELECT {projected} FROM {working}")
                for values in stream:
                    rank, name, _ = rank_lookup(dict(zip(fields, values)))
                    if name:
                        wanted.add((rank, name))
            print(f"WoRMS: {len(wanted):,} rank names are being searched …", flush=True)
            with connection.cursor(pymysql.cursors.SSCursor) as stream:
                refs.index_ranks(stream, wanted)
            print(f"WoRMS: for {len(refs.ranked_taxa):,} rank names, candidates were found.",
                  flush=True)

            assignments = ", ".join(f"{ident(field)} = %s" for field in output_fields)
            update = f"UPDATE {working} SET {assignments} WHERE {row_key} = %s"
            last_id = 0
            stats = Counter({"zeilen": 0, "worms_zugeordnet": 0, "slb_match": 0, "slb_no_match": 0})
            unresolved_examples = {}
            while True:
                cursor.execute(
                    f"SELECT {row_key}, {projected} FROM {working} WHERE {row_key} > %s "
                    f"ORDER BY {row_key} LIMIT %s", (last_id, batch_size),
                )
                rows = cursor.fetchall()
                if not rows:
                    break
                updates = []
                for last_id, *values in rows:
                    row = dict(zip(fields, values))
                    result, reason = enrich(row, refs)
                    if reason != "zugeordnet":
                        stats[f"worms_{reason}"] += 1
                        if len(unresolved_examples) < 10:
                            rank, name, _ = rank_lookup(row)
                            unresolved_examples.setdefault((row["taxonRank"], rank, name), reason)
                    stats["zeilen"] += 1
                    stats["worms_zugeordnet"] += result[-3] is not None
                    stats[f"slb_{result[-1]}"] += 1
                    updates.append((*result, last_id))
                cursor.executemany(update, updates)
                if stats["zeilen"] % 5000 == 0:
                    print(f'{stats["zeilen"]:,} of {loaded:,} rows checked.', flush=True)

            if loaded != stats["zeilen"]:
                raise RuntimeError("The number of checked rows does not match.")
            connection.commit()
            cursor.execute(f"ALTER TABLE {working} DROP COLUMN {row_key}")
            cursor.execute(f"RENAME TABLE {working} TO {target}")
            work_exists = False
            print(f"Done. Result table: {TARGET}")
            print(json.dumps(dict(stats), ensure_ascii=False, indent=2))
            if unresolved_examples:
                print("Examples of open WoRMS assignments:")
                for (source_rank, checked_rank, name), reason in unresolved_examples.items():
                    print(f"  {source_rank!r} → {checked_rank!r}, {name!r}: {reason}")
    finally:
        if work_exists:
            connection.rollback()
            with connection.cursor() as cursor:
                cursor.execute(f"DROP TABLE IF EXISTS {working}")


def main():
    config_path = Path(__file__).resolve().with_name("config.json")
    with config_path.open(encoding="utf-8-sig") as handle:
        config = json.load(handle)
    settings = dict(config["mariadb"])
    print(f"MariaDB-Zielschema: {settings['database']}", flush=True)
    password = os.environ.get("BENTHOS_DB_PASSWORD")
    if password is None:
        password = getpass.getpass("MariaDB-Passwort: ")
    with pymysql.connect(
        **settings, password=password, charset="utf8mb4", autocommit=False
    ) as connection:
        run(connection, config)


if __name__ == "__main__":
    try:
        main()
    except (OSError, KeyError, ValueError, RuntimeError, pymysql.MySQLError) as error:
        raise SystemExit(f"Aborted: {error}") from None
