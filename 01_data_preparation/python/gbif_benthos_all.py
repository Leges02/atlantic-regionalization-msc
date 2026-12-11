"""GBIF TSV-in-ZIP -> Atlantic-filtered ZSTD Parquet, resumable.

Uses Python csv.reader for robust handling of large/multiline fields.
Malformed records are logged and replaced by excluded placeholders, so resume row counts stay aligned.
Existing progress signatures remain compatible with the previous PyArrow version.


Install: pip install pyarrow pandas numpy geopandas shapely
Python >= 3.10; Shapely >= 2 recommended.
"""
from __future__ import annotations

import csv
import io
import json
import os
import sys
import time
import zipfile
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from shapely import contains_xy, make_valid
from shapely.ops import unary_union

# ==================== ADJUST THESE PATHS ====================
ZIP_PATH = Path(r"Z:\temp\GBIF\0034552-260928105237408.zip")
SHAPEFILE_PATH = Path.home() / "Documents/masterthesis/data/atlantic_polygon.shp"
OUTPUT_DIR = Path(r"D:\GBIF\gbif_atlantik_parquet")
# ============================================================

ZIP_MEMBER = "0034552-260928105237408.csv"
BLOCK_SIZE = 64 * 1024 * 1024  # Retained for compatibility with existing progress signatures
ROWS_PER_BATCH = 100_000  # Bounded memory; number of complete CSV records per batch
COMPRESSION = "zstd"
BBOX = (-80.0, -60.0, 30.0, 70.0)  # min lon, min lat, max lon, max lat

COLUMNS = [
    "gbifID", "datasetKey", "basisOfRecord", "kingdom", "phylum",
    "class", "order", "family", "genus", "species", "scientificName",
    "taxonRank", "taxonKey", "speciesKey", "decimalLongitude",
    "decimalLatitude", "coordinateUncertaintyInMeters", "depth",
    "depthAccuracy", "individualCount", "occurrenceStatus", "eventDate",
    "year", "countryCode", "issue",
]

STATE_NAME = "fortschritt.json"


def atomic_json(path: Path, payload: dict) -> None:
    temp = path.with_suffix(path.suffix + ".tmp")
    with temp.open("w", encoding="utf-8") as f:
        json.dump(payload, f, ensure_ascii=False, indent=2)
        f.flush()
        os.fsync(f.fileno())
    os.replace(temp, path)




def get_geometry():
    gdf = gpd.read_file(SHAPEFILE_PATH)

    if gdf.empty or gdf.crs is None:
        raise ValueError("Shapefile is empty or has no CRS.")

    gdf = gdf.to_crs("EPSG:4326")

    geoms = [
        geom
        for geom in gdf.geometry
        if geom is not None and not geom.is_empty
    ]

    if not geoms:
        raise ValueError("No geometries in the shapefile.")

    print(f"Shapefile contains {len(geoms)} Geometrien.")

    # Jede Geometrie einzeln reparieren
    repaired = []

    for i, geom in enumerate(geoms):
        if not geom.is_valid:
            print(f"Repairing invalid geometry {i + 1} ...")
            geom = make_valid(geom)

        # Keep only polygon areas
        if geom.geom_type in ("Polygon", "MultiPolygon"):
            repaired.append(geom)

        elif geom.geom_type == "GeometryCollection":
            for part in geom.geoms:
                if part.geom_type in ("Polygon", "MultiPolygon"):
                    repaired.append(part)

    if not repaired:
        raise ValueError("No valid polygon areas available.")

    # Merge polygon areas
    geom = unary_union(repaired)

    # Check again to be safe
    if not geom.is_valid:
        geom = make_valid(geom)

    if not geom.is_valid:
        raise ValueError("Geometry could not be repaired.")

    print(f"Geometrietyp: {geom.geom_type}")
    print(f"Geometry valid: {geom.is_valid}")
    print(f"Bounding Box: {geom.bounds}")

    return geom


def filter_batch(batch: pa.RecordBatch, geom, bbox) -> pa.Table:
    # Selected CSV columns are read as strings; invalid coordinates become NaN.
    df = batch.to_pandas(types_mapper=None)
    lon = pd.to_numeric(df["decimalLongitude"], errors="coerce").to_numpy(dtype="float64")
    lat = pd.to_numeric(df["decimalLatitude"], errors="coerce").to_numpy(dtype="float64")
    keep = (
        df["kingdom"].eq("Animalia").to_numpy(dtype=bool, na_value=False)
        & df["basisOfRecord"].ne("FOSSIL_SPECIMEN").fillna(True).to_numpy(dtype=bool)
        & df["occurrenceStatus"].eq("PRESENT").to_numpy(dtype=bool, na_value=False)
        & np.isfinite(lon) & np.isfinite(lat)
        & (lon >= bbox[0]) & (lon <= bbox[2])
        & (lat >= bbox[1]) & (lat <= bbox[3])
    )
    idx = np.flatnonzero(keep)
    if len(idx):
        # contains_xy: strict interior; points exactly on polygon boundary excluded.
        keep[idx] = contains_xy(geom, lon[idx], lat[idx])
    return pa.Table.from_pandas(df.loc[keep, COLUMNS], preserve_index=False,
                                schema=pa.schema([pa.field(c, pa.string()) for c in COLUMNS]))


def csv_batches(source, error_log: Path, committed_rows: int):
    """Read complete TSV records, independent of compressed/decompressed block boundaries."""
    csv.field_size_limit(sys.maxsize if sys.maxsize < 2**31 else 2**31 - 1)
    text_stream = io.TextIOWrapper(source, encoding="utf-8-sig", newline="")
    reader = csv.reader(text_stream, delimiter="\t", quotechar='"', doublequote=True)
    header = next(reader)
    if header:
        header[0] = header[0].lstrip("\ufeff")
    if len(set(header)) != len(header):
        raise ValueError("Duplicate column names in the GBIF header")
    missing = set(COLUMNS) - set(header)
    if missing:
        raise ValueError(f"GBIF columns missing: {sorted(missing)}")
    positions = [header.index(c) for c in COLUMNS]
    expected_width = len(header)
    batch_data = {c: [] for c in COLUMNS}
    n = 0
    record_no = 0
    for row in reader:
        record_no += 1  # noqa: SIM113
        if len(row) != expected_width:
            # Preserve input-record position for exact restart even when malformed.
            # A null placeholder is excluded by the Animalia/coordinate filters.
            if record_no > committed_rows:
                with error_log.open("a", encoding="utf-8", newline="") as log:
                    log.write(json.dumps({
                        "record_no": record_no,
                        "physical_line": reader.line_num,
                        "actual_fields": len(row),
                        "expected_fields": expected_width,
                        "sample": repr(row)[:1200],
                    }, ensure_ascii=False) + "\n")
                print(f"WARNING: record {record_no:,}, physical line "
                      f"{reader.line_num:,}: {len(row)} instead of {expected_width} "
                      "fields; logged and excluded.", flush=True)
            for name in COLUMNS:
                batch_data[name].append(None)
        else:
            for name, index in zip(COLUMNS, positions):
                batch_data[name].append(row[index] or None)
        n += 1
        if n == ROWS_PER_BATCH:
            yield pa.RecordBatch.from_pydict(batch_data,
                schema=pa.schema([pa.field(c, pa.string()) for c in COLUMNS]))
            batch_data = {c: [] for c in COLUMNS}
            n = 0
    if n:
        yield pa.RecordBatch.from_pydict(batch_data,
            schema=pa.schema([pa.field(c, pa.string()) for c in COLUMNS]))


def main():
    if not ZIP_PATH.is_file():
        raise FileNotFoundError(f"ZIP missing: {ZIP_PATH}")
    if not SHAPEFILE_PATH.is_file():
        raise FileNotFoundError(f"Shapefile missing: {SHAPEFILE_PATH}")
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    state_path = OUTPUT_DIR / STATE_NAME
    geom = get_geometry()
    bbox = geom.bounds
    print(f"Shapefile-Grenzen: {bbox}")
    print(f"Geometrietyp: {geom.geom_type}")
    print(f"Shapefile-Bounding-Box: {geom.bounds}")
    print(f"Geometry valid: {geom.is_valid}")

    zip_stat = ZIP_PATH.stat()
    shp_stat = SHAPEFILE_PATH.stat()
    signature = {
        "zip_path": str(ZIP_PATH.resolve()),
        "zip_size": zip_stat.st_size,
        "zip_mtime_ns": zip_stat.st_mtime_ns,
        "zip_member": ZIP_MEMBER,
        "shapefile_path": str(SHAPEFILE_PATH.resolve()),
        "shapefile_size": shp_stat.st_size,
        "shapefile_mtime_ns": shp_stat.st_mtime_ns,
        "columns": COLUMNS,
        "bbox": list(bbox),
        "block_size": BLOCK_SIZE,
        "filters": "Animalia, non-fossil, PRESENT, bbox, shapefile contains_xy",
    }
    if state_path.exists():
        state = json.loads(state_path.read_text(encoding="utf-8"))
        if state.get("signature") != signature:
            raise RuntimeError("Settings/source file have changed. "
                               "Please keep the old export separately and choose a new output folder.")
    else:
        if any(OUTPUT_DIR.glob("teil_*.parquet")):
            raise RuntimeError("Parquet files without progress file present: "
                               "check the output folder, do not overwrite blindly.")
        state = {"signature": signature, "completed_batches": 0,
                 "input_rows": 0, "output_rows": 0, "finished": False}
        atomic_json(state_path, state)

    if state["finished"]:
        print("Already completed.")
        return

    # Remove only uncommitted files from an interrupted write/commit.
    for path in OUTPUT_DIR.glob("teil_*.parquet"):
        try:
            n = int(path.stem.split("_")[-1])
        except ValueError:
            raise RuntimeError(f"Unknown Parquet file: {path}")
        if n > state["completed_batches"]:
            print(f"Removing unconfirmed file: {path.name}")
            path.unlink()
    for path in OUTPUT_DIR.glob("teil_*.parquet.tmp"):
        path.unlink()

    print(f"Resuming after {state['completed_batches']:,} gelesenen batches")
    start = time.monotonic()
    with zipfile.ZipFile(ZIP_PATH) as zf:
        if ZIP_MEMBER not in zf.namelist():
            raise ValueError(f"ZIP-Eintrag fehlt: {ZIP_MEMBER}")
        with zf.open(ZIP_MEMBER, "r") as source:
            # csv.reader handles arbitrarily placed line/block boundaries.
            reader = csv_batches(source, OUTPUT_DIR / "fehlerhafte_datensaetze.jsonl", state["input_rows"])
            # Resume by committed CSV row count, not Arrow batch boundaries.
            # Arrow may return differently sized batches on a subsequent run.
            remaining_to_skip = state["input_rows"]
            next_file_index = state["completed_batches"] + 1
            processed_since_resume = 0
            for batch in reader:
                if remaining_to_skip:
                    skip_now = min(remaining_to_skip, batch.num_rows)
                    remaining_to_skip -= skip_now
                    if skip_now == batch.num_rows:
                        continue
                    batch = batch.slice(skip_now)

                if batch.num_rows == 0:
                    continue
                result = filter_batch(batch, geom, bbox)
                final = OUTPUT_DIR / f"teil_{next_file_index:08d}.parquet"
                if final.exists():
                    raise RuntimeError(f"File already exists: {final}. "
                                       "Check progress state and files.")
                if result.num_rows:
                    temp = OUTPUT_DIR / (final.name + ".tmp")
                    pq.write_table(result, temp, compression=COMPRESSION,
                                   row_group_size=100_000)
                    os.replace(temp, final)
                state["completed_batches"] = next_file_index
                state["input_rows"] += batch.num_rows
                state["output_rows"] += result.num_rows
                atomic_json(state_path, state)
                processed_since_resume += 1
                if processed_since_resume % 10 == 0:
                    elapsed = (time.monotonic() - start) / 60
                    print(f"Batch {next_file_index:,} | gelesen {state['input_rows']:,} | "
                          f"Atlantik {state['output_rows']:,} | {elapsed:.1f} min", flush=True)
                next_file_index += 1
            if remaining_to_skip:
                raise RuntimeError(
                    f"ZIP endet {remaining_to_skip:,} rows before the saved "
                    "progress. Check ZIP file/status; do not delete anything."
                )
    state["finished"] = True
    atomic_json(state_path, state)
    print(f"FERTIG: {state['input_rows']:,} gelesen, "
          f"{state['output_rows']:,} saved in the Atlantic.")


if __name__ == "__main__":
    main()
