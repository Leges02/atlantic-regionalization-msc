library(terra)
library(data.table)

# Dateipfade anpassen
csv_path <- "~/masterthesis/data/atlantic_benthos_combined.csv"
gebco_path <- "~/masterthesis/data/GEBCO_2026.nc"

benthos <- fread(csv_path, na.strings = c("", "NA", "\\N"))
input_rows <- nrow(benthos)
if (!input_rows) stop("The input file contains no data rows.")
message("Input: ", normalizePath(csv_path), " (", input_rows, " rows)")

# Support field names from the combined and the original exports.
aliases <- c(longitude = "decimalLongitude", latitude = "decimalLatitude",
             reported_depth = "depth", dataset_ID = "datasetKey")
for (field in names(aliases)) {
  alias <- aliases[[field]]
  if (!field %in% names(benthos) && alias %in% names(benthos)) {
    benthos[, (field) := get(alias)]
  }
}
required <- c("longitude", "latitude", "reported_depth", "source")
missing <- setdiff(required, names(benthos))
if (length(missing)) {
  stop("Missing CSV columns: ", paste(missing, collapse = ", "))
}
for (field in c("dataset_ID", "minimumDepthInMeters",
                "maximumDepthInMeters", "depthAccuracy")) {
  if (!field %in% names(benthos)) benthos[, (field) := NA_character_]
}

gebco <- rast(gebco_path)
elevation_layer <- which(tolower(names(gebco)) == "elevation")
if (length(elevation_layer) != 1L || !terra::is.lonlat(gebco)) {
  stop("Expected a geographic GEBCO raster with the variable elevation.")
}
gebco <- gebco[[elevation_layer]]

# Invalid coordinates are kept in the complete QC table.
lon <- suppressWarnings(as.numeric(benthos$longitude))
lat <- suppressWarnings(as.numeric(benthos$latitude))
coordinates_ok <- is.finite(lon) & is.finite(lat) &
  abs(lon) <= 180 & abs(lat) <= 90
elevation <- rep(NA_real_, input_rows)

if (any(coordinates_ok)) {
  x <- lon[coordinates_ok]
  if (terra::xmin(gebco) >= 0 && terra::xmax(gebco) > 180) x <- x %% 360
  values <- terra::extract(gebco, cbind(x, lat[coordinates_ok]),
                           method = "simple")[[1L]]
  stopifnot(length(values) == sum(coordinates_ok))
  elevation[coordinates_ok] <- values
}
benthos[, gebco_elevation_m := elevation]

# Positive Meeresbodentiefe berechnen
benthos[
  ,
  gebco_depth_m := fifelse(
    !is.na(gebco_elevation_m) & gebco_elevation_m < 0,
    -gebco_elevation_m,
    NA_real_
  )
]

benthos[
  ,
  .(
    records = .N,

    gebco_values_missing =
      sum(is.na(gebco_elevation_m)),

    gebco_ocean_records =
      sum(!is.na(gebco_elevation_m) &
          gebco_elevation_m < 0),

    gebco_land_or_sea_level =
      sum(!is.na(gebco_elevation_m) &
          gebco_elevation_m >= 0),

    gebco_shallower_than_500m =
      sum(!is.na(gebco_depth_m) &
          gebco_depth_m < 500),

    gebco_500m_or_deeper =
      sum(!is.na(gebco_depth_m) &
          gebco_depth_m >= 500)
  ),
  by = source
]

library(data.table)

# Numeric conversion of the reported depth
benthos[, reported_depth_m :=
  suppressWarnings(as.numeric(reported_depth))]

# Difference between reported depth and GEBCO
benthos[, depth_difference_m :=
  reported_depth_m - gebco_depth_m]

# GEBCO plausibility status
benthos[, bathymetry_qc_status := fcase(
  !coordinates_ok,
  "invalid_coordinates",

  is.na(gebco_elevation_m),
  "gebco_missing",

  gebco_elevation_m >= 0,
  "gebco_land_or_sea_level",

  is.na(reported_depth_m) |
    !is.finite(reported_depth_m),
  "reported_depth_missing_or_invalid",

  reported_depth_m < 0,
  "negative_reported_depth",

  depth_difference_m > 100,
  "below_seafloor_gt_100m",

  default = "within_100m_tolerance"
)]

# Results by source
gebco_qc_summary <- benthos[
  ,
  .(records = .N),
  by = .(source, bathymetry_qc_status)
][order(source, bathymetry_qc_status)]

print(gebco_qc_summary)

# Kontrollsumme
stopifnot(sum(gebco_qc_summary$records) == input_rows)

benthos[
  bathymetry_qc_status == "below_seafloor_gt_100m",
  .(
    records = .N,
    median_difference_m = median(depth_difference_m, na.rm = TRUE),
    max_difference_m = max(depth_difference_m, na.rm = TRUE),

    difference_100_250m =
      sum(depth_difference_m > 100 &
          depth_difference_m <= 250),

    difference_250_500m =
      sum(depth_difference_m > 250 &
          depth_difference_m <= 500),

    difference_500_1000m =
      sum(depth_difference_m > 500 &
          depth_difference_m <= 1000),

    difference_over_1000m =
      sum(depth_difference_m > 1000)
  ),
  by = source
]

saveRDS(
  benthos,
  "atlantic_benthos_gebco.rds"
)

data.table::fwrite(
  gebco_qc_summary,
  "gebco_qc_summary.csv"
)

dataset_qc <- benthos[
  ,
  .(
    total_records = .N,
    below_seafloor = sum(
      bathymetry_qc_status == "below_seafloor_gt_100m"
    ),
    land_or_sea_level = sum(
      bathymetry_qc_status == "gebco_land_or_sea_level"
    )
  ),
  by = .(source, dataset_ID)
]

dataset_qc[
  ,
  percent_flagged := round(
    100 * (below_seafloor + land_or_sea_level) /
      total_records,
    2
  )
]

# The 20 datasets with the most flagged records
dataset_qc[
  order(-(below_seafloor + land_or_sea_level))
][1:20]


problem_datasets <- c(
  "2c519a7f-8c98-4eb5-b328-544dca769e24",
  "d1001fdc-d4a2-4d01-bcd2-2e122f2ca537",
  "17ce69d0-2504-4ae3-bc87-16b096863f51"
)

problem_summary <- benthos[
  source == "OBIS" & dataset_ID %in% problem_datasets,
  .(
    records = .N,
    unique_coordinates = uniqueN(
      .SD,
      by = c("longitude", "latitude")
    ),
    min_reported_depth = min(reported_depth_m, na.rm = TRUE),
    median_reported_depth = median(reported_depth_m, na.rm = TRUE),
    median_gebco_depth = median(gebco_depth_m, na.rm = TRUE),
    min_longitude = min(longitude),
    max_longitude = max(longitude),
    min_latitude = min(latitude),
    max_latitude = max(latitude)
  ),
  by = dataset_ID
]

print(problem_summary)

benthos[
  source == "OBIS" &
    dataset_ID %in% problem_datasets,
  .(
    records = .N,
    reported_depth_median = median(
      reported_depth_m, na.rm = TRUE
    ),
    gebco_depth_median = median(
      gebco_depth_m, na.rm = TRUE
    ),
    difference_median = median(
      depth_difference_m, na.rm = TRUE
    )
  ),
  by = .(dataset_ID, bathymetry_qc_status)
][order(dataset_ID)]

station_qc <- benthos[
  source == "OBIS" &
    dataset_ID %in% problem_datasets,
  .(
    records = .N,
    unique_reported_depths = uniqueN(reported_depth_m),
    min_reported_depth = min(reported_depth_m, na.rm = TRUE),
    max_reported_depth = max(reported_depth_m, na.rm = TRUE),
    gebco_depth_m = first(gebco_depth_m),
    below_seafloor = sum(
      bathymetry_qc_status == "below_seafloor_gt_100m"
    ),
    land_or_sea_level = sum(
      bathymetry_qc_status == "gebco_land_or_sea_level"
    )
  ),
  by = .(dataset_ID, longitude, latitude)
][order(dataset_ID, -records)]

print(station_qc, topn = 30)

gbif_depth_check <- benthos[
  source == "GBIF",
  .(
    records = .N,

    reported_depth_missing =
      sum(is.na(reported_depth_m)),

    min_depth_available =
      sum(!is.na(minimumDepthInMeters) &
          minimumDepthInMeters != ""),

    max_depth_available =
      sum(!is.na(maximumDepthInMeters) &
          maximumDepthInMeters != ""),

    depth_accuracy_available =
      sum(!is.na(depthAccuracy) &
          depthAccuracy != "")
  ),
  by = bathymetry_qc_status
]

print(gbif_depth_check)

library(data.table)

# Tiefenfelder numerisch umwandeln
benthos[
  source == "GBIF",
  `:=`(
    min_depth_m = suppressWarnings(
      as.numeric(minimumDepthInMeters)
    ),
    max_depth_m = suppressWarnings(
      as.numeric(maximumDepthInMeters)
    ),
    depth_accuracy_m = suppressWarnings(
      as.numeric(depthAccuracy)
    )
  )
]

# GBIF-Tiefenintervalle untersuchen
gbif_interval_check <- benthos[
  source == "GBIF",
  .(
    records = .N,

    min_missing = sum(is.na(min_depth_m)),
    max_missing = sum(is.na(max_depth_m)),
    accuracy_missing = sum(is.na(depth_accuracy_m)),

    min_greater_than_max = sum(
      min_depth_m > max_depth_m,
      na.rm = TRUE
    ),

    reported_below_min = sum(
      reported_depth_m < min_depth_m,
      na.rm = TRUE
    ),

    reported_above_max = sum(
      reported_depth_m > max_depth_m,
      na.rm = TRUE
    ),

    median_interval_width = median(
      max_depth_m - min_depth_m,
      na.rm = TRUE
    ),

    median_depth_accuracy = median(
      depth_accuracy_m,
      na.rm = TRUE
    )
  ),
  by = bathymetry_qc_status
]

print(gbif_interval_check)

# Most frequent depthAccuracy values by GEBCO QC status
gbif_accuracy_distribution <- benthos[
  source == "GBIF",
  .N,
  by = .(
    bathymetry_qc_status,
    depth_accuracy_m
  )
][order(bathymetry_qc_status, -N)]

gbif_accuracy_distribution[
  ,
  head(.SD, 15),
  by = bathymetry_qc_status
]

benthos[
  source == "GBIF",
  .(
    min_values = paste(
      head(unique(as.character(minimumDepthInMeters)), 5),
      collapse = " | "
    ),
    max_values = paste(
      head(unique(as.character(maximumDepthInMeters)), 5),
      collapse = " | "
    )
  )
]

library(data.table)

# Handle missing values from the SQL export correctly
benthos[
  ,
  `:=`(
    minimumDepthInMeters = fifelse(
      minimumDepthInMeters == "\\N",
      NA_character_,
      as.character(minimumDepthInMeters)
    ),
    maximumDepthInMeters = fifelse(
      maximumDepthInMeters == "\\N",
      NA_character_,
      as.character(maximumDepthInMeters)
    )
  )
]

# Additional flag for the GEBCO deep-sea limit
benthos[
  ,
  gebco_deepsea_500m := !is.na(gebco_depth_m) &
    gebco_depth_m >= 500
]

# Konservative GEBCO-Analyseversion
benthos_gebco_validated <- benthos[
  bathymetry_qc_status == "within_100m_tolerance"
]

# Derive control counts from the current run.
stopifnot(
  nrow(benthos) == input_rows,
  nrow(benthos_gebco_validated) ==
    sum(benthos$bathymetry_qc_status == "within_100m_tolerance")
)
message(nrow(benthos_gebco_validated), " / ", input_rows,
        " rows passed the GEBCO check.")

# Distribution by data source
benthos_gebco_validated[, .N, by = source]

# Separately: GEBCO seafloor shallower than 500 m
benthos_gebco_validated[
  ,
  .(
    records = .N,
    gebco_below_500m = sum(!gebco_deepsea_500m),
    gebco_at_least_500m = sum(gebco_deepsea_500m)
  ),
  by = source
]

# Beide Versionen exportieren
fwrite(
  benthos,
  "atlantic_benthos_gebco_full_qc.csv"
)

fwrite(
  benthos_gebco_validated,
  "atlantic_benthos_gebco_validated.csv"
)
