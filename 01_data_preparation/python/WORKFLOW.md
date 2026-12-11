# Atlantic benthos with R, Python and MariaDB

## 1. Check inputs and columns

Place `atlantic_benthos_combined.csv` and `GEBCO.nc` next to the script or pass their paths. In HeidiSQL, open a connection to the same MariaDB server that the script will use and select the target schema.

```sql
SELECT VERSION(), DATABASE();
SHOW COLUMNS FROM sealifebase_ecology_crlf_v2;
SHOW COLUMNS FROM taxon;
```

Copy `config.example.json` to `config.json` and enter the connection, CSV headers, delimiter and reference columns. The names in the template are examples. For references in another schema, `table` can be given as `schema.table`. A WoRMS AphiaID column in the CSV can optionally be mapped.

The SeaLifeBase match needs a scientific name and the benthic flag. If the export stores genus and species in separate columns, or the name is linked through a species ID in a second table, provide the required fields in a MariaDB view and use it as the source. The WoRMS source needs one row per AphiaID with scientific name, status, accepted target ID, parent ID and rank. If rank or parent relation are stored separately, combine the fields in a view as well. Status values for accepted records must be `accepted`. Check the version of the local WoRMS import; the script uses only this version.

Make sure that reference names are already stripped of surplus whitespace. The name match uses SQL equality according to the column collation and additionally checks the returned hits for normalized name equality. For large reference tables, indexes on the name columns and the WoRMS ID help. Publishing the two InnoDB tables with an atomic `RENAME TABLE` requires MariaDB 10.6.1 or later.

## 2. Check GEBCO in R and pass the results to Python

Install the R packages once in the R console of Positron. With an existing Positron R session, the GEBCO step can be run with the R console call shown below if `Rscript` is not on the PATH.

```r
install.packages(c("ncdf4", "readr", "jsonlite", "digest"))
```

Place the inputs and `config.json` in the project folder. In the project folder, run the R step first:

```powershell
Rscript .\gebco_compare.R atlantic_benthos_combined.csv GEBCO.nc config.json gebco_results.csv
```

Alternatively, with the project working directory set, run in the R console:

```r
system2(file.path(R.home("bin"), "Rscript"),
        args = c("gebco_compare.R", "atlantic_benthos_combined.csv", "GEBCO.nc",
                 "config.json", "gebco_results.csv"))
```

R evaluates the GEBCO cell for all CSV records, so the result file can be created independently of MariaDB. R reads the CSV into memory and reads only the raster blocks that contain sample points from the NetCDF file. `gebco_results.csv` is the hand-over file with a JSON header line followed by the CSV data. Do not edit it by hand. Python checks SHA-256 checksums of the input and configuration as well as record numbers and depths. After changes to the CSV, configuration or GEBCO, use a newly created result file. R does not overwrite existing result files. If you use a different file name, pass it to Python with `--bathymetry`.

Install **PyMySQL** once in the Python interpreter of Positron and start the test run:

```powershell
python -m pip install PyMySQL
python .\atlantic_benthos.py --config config.json
```

Python 3.10 or later needs only PyMySQL. GEBCO is opened only in R. The password is requested without echo unless `BENTHOS_DB_PASSWORD` is set. The Python test run reads the complete CSV and reports the counts without writing tables. If the file paths differ, `--csv` and `--bathymetry` can be set. Python takes over the GEBCO fields for the retained rows.

## 3. Archiving rule

A row is archived if and only if the depth is missing and the SeaLifeBase match gives no hit with `benthic = 1`. The match checks the CSV name and, if the WoRMS mapping is resolved, the accepted name. At least one hit with value 1 is sufficient. `no_match` means that no name was found, `no_benthic_1` that a name was found without value 1. In both cases a missing depth leads to archiving. If a depth is present, the row is kept.

The template treats empty fields and the literal `NULL` as missing. `0` is a valid value. Adjust `null_tokens` if the source file uses further documented missing-value codes. Other invalid depths stop the run with the record number. `depth_multiplier` converts input depths to metres, positive downwards. Use `1` for this convention and `-1` for water depths stored as negative metres. Numeric fields expect a point as decimal separator.

## 4. Enrichment and quality control

- **GEBCO.** For the WGS84 coordinates, the nearest cell centre of the regular grid is read. Negative elevations give positive water depths. `_depth_delta_m` is observed depth minus GEBCO depth. The template uses 100 m as an example tolerance, which has to match the resolution, positional accuracy and type of depth information. A difference marks a case for checking. GEBCO describes the modelled seafloor depth and can differ from sampling depth or measured depth. Missing depths are not filled with GEBCO values during import. Invalid coordinates, missing raster values and cells with elevation ≥ 0 have their own status values.
- **WoRMS.** The script checks an existing AphiaID and follows synonyms to the accepted ID. Without a valid input ID, an exact name match is used. Name conflicts and ambiguous hits remain open. The parent chain gives the main taxa in separate columns and the complete hierarchy in `_lineage_json`, from the root to the accepted taxon. If the chain is broken or cyclic, the part that could be resolved remains visible with the corresponding status.

## 5. Create the tables and check them in HeidiSQL

```sh
python atlantic_benthos.py --config config.json --apply
```

The write run loads the CSV into a working table, copies the flagged rows to `atlantic_benthos_outsider` and deletes them from the working table. After the count check, both tables are published under their final names at the same time. `atlantic_benthos` contains the cleaned and enriched records. The CSV is kept as input file. The CSV fields remain text, while the cleaned depth is stored as a number in `_depth_m`. `_source_row` is the running CSV record number without the header line. Existing target tables stop the run. For repeated runs, a separate target schema with schema-qualified reference names is useful. The MariaDB user needs read access to the references and the rights to create, write, rename and drop the working tables in the target schema.

```sql
SELECT 'kept' AS result, COUNT(*) AS n FROM atlantic_benthos
UNION ALL
SELECT 'archived', COUNT(*) FROM atlantic_benthos_outsider;

SELECT _slb_status, COUNT(*) FROM atlantic_benthos_outsider GROUP BY _slb_status;
SELECT _bathymetry_status, COUNT(*) FROM atlantic_benthos GROUP BY _bathymetry_status;
SELECT _worms_status, _lineage_status, COUNT(*)
FROM atlantic_benthos GROUP BY _worms_status, _lineage_status;

SELECT _source_row FROM atlantic_benthos_outsider
WHERE _depth_m IS NOT NULL OR _slb_status = 'benthic_1';
```

The sum of both tables must equal the number of records read. The last query must return no rows.

## References

- [GEBCO Gridded Bathymetry Data](https://www.gebco.net/data-products/gridded-bathymetry-data)
- [WoRMS Taxonomic Data](https://www.marinespecies.org/rest/)
- [MariaDB RENAME TABLE](https://mariadb.com/docs/server/reference/sql-statements/data-definition/rename-table)
