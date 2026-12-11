#!/usr/bin/env Rscript
# Einmalig: install.packages(c("data.table", "terra"))
# RStudio: set the paths and run the whole script with Source.
# Terminal: Rscript gebco_depth_plausibility.R INPUT.csv GEBCO_2026.nc OUTPUT_FOLDER
# For the complete audit, use the SQL file before GEBCO and deduplication.
# Direct GBIF/OBIS exports with decimalLongitude, decimalLatitude and depth
# are also supported. Coordinates: WGS84 in decimal degrees.
# Reported water depth: metres, positive downwards.

setwd("~/masterthesis/data")

csv_path <- "atlantic_benthos_combined.csv"
gebco_path <- "GEBCO_2026.nc"
output_dir <- "gebco_qc"
tolerance_m <- 100
deepsea_m <- 500

run_gebco_qc <- function(csv_path, gebco_path, output_dir,
                         tolerance_m = 100, deepsea_m = 500) {
  for (pkg in c("data.table", "terra")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Fehlendes R-Paket: ", pkg, call. = FALSE)
    }
  }
  stopifnot(length(tolerance_m) == 1L, is.finite(tolerance_m), tolerance_m >= 0,
            length(deepsea_m) == 1L, is.finite(deepsea_m), deepsea_m > 0)
  csv_path <- normalizePath(csv_path, mustWork = TRUE)
  gebco_path <- normalizePath(gebco_path, mustWork = TRUE)
  if (file.exists(output_dir)) {
    stop("Output folder already exists. Please choose a new path.",
         call. = FALSE)
  }
  missing_tokens <- c("", "NA", "\\N")
  # Read identifiers as text so that large IDs keep their precision.
  header <- names(data.table::fread(csv_path, nrows = 0L))
  if (anyDuplicated(header)) stop("Die Eingabedatei hat doppelte Spaltennamen.")
  select_column <- function(candidates, required = TRUE) {
    found <- intersect(candidates, header)
    if (length(found)) return(found[1L])
    if (required) stop("Missing column. Expected: ", paste(candidates, collapse = " / "))
    NULL
  }
  lon_col <- select_column(c("longitude", "decimalLongitude", "lon"))
  lat_col <- select_column(c("latitude", "decimalLatitude", "lat"))
  depth_col <- select_column(c("reported_depth", "depth", "tiefe_m"), FALSE)
  if (is.null(depth_col) &&
      !any(c("minimumDepthInMeters", "maximumDepthInMeters") %in% header)) {
    stop("No column found for reported depth or its interval.")
  }
  text_cols <- intersect(
    c("id", "ID", "gbifID", "occurrenceID", "dataset_ID", "datasetKey",
      "source", lon_col, lat_col, depth_col, "minimumDepthInMeters",
      "maximumDepthInMeters", "depthAccuracy"), header
  )
  dt <- data.table::fread(csv_path, na.strings = missing_tokens,
                          colClasses = list(character = text_cols))
  if (!nrow(dt)) stop("The input file contains no data rows.")
  if ("bathymetry_qc_status" %in% header) {
    message("Input already contains GEBCO QC. Only existing rows are evaluated.")
  }
  if (!"longitude" %in% header) dt[, longitude := get(lon_col)]
  if (!"latitude" %in% header) dt[, latitude := get(lat_col)]

  read_field <- function(name) {
    if (is.null(name) || !name %in% header) {
      return(list(value = rep(NA_real_, nrow(dt)), missing = rep(TRUE, nrow(dt))))
    }
    raw <- trimws(as.character(dt[[name]]))
    missing <- is.na(raw) | raw %in% missing_tokens
    raw[missing] <- NA_character_
    # Also accepts a decimal comma in individual text fields.
    value <- suppressWarnings(as.numeric(sub(",", ".", raw, fixed = TRUE)))
    list(value = value, missing = missing)
  }
  lon <- read_field(lon_col)$value
  lat <- read_field(lat_col)$value
  point <- read_field(depth_col)
  reported <- point$value
  lo <- read_field("minimumDepthInMeters")$value
  hi <- read_field("maximumDepthInMeters")$value
  accuracy <- read_field("depthAccuracy")$value

  coord_ok <- is.finite(lon) & abs(lon) <= 180 & is.finite(lat) & abs(lat) <= 90
  raster <- terra::rast(gebco_path, drivers = "netCDF")
  elevation_layers <- which(tolower(names(raster)) == "elevation")
  if (length(elevation_layers) == 1L) {
    raster <- raster[[elevation_layers]]
  } else {
    raster <- terra::rast(gebco_path, subds = "elevation", drivers = "netCDF")
  }
  if (terra::nlyr(raster) != 1L || !terra::is.lonlat(raster) ||
      !identical(tolower(names(raster)), "elevation")) {
    stop("Expected the geographic GEBCO NetCDF variable elevation.")
  }

  # The cell number serves as key for repeated occurrence points.
  # Sorted, unique cells are each read once without interpolation.
  cell <- rep(NA_real_, nrow(dt))
  x <- lon[coord_ok]
  if (terra::xmin(raster) >= 0 && terra::xmax(raster) > 180) x <- x %% 360
  if (any(coord_ok)) {
    cell[coord_ok] <- terra::cellFromXY(raster, cbind(x, lat[coord_ok]))
  }
  cells <- sort(unique(cell[is.finite(cell)]))
  elevation <- rep(NA_real_, nrow(dt))
  if (length(cells)) {
    xy <- terra::xyFromCell(raster, cells)
    values <- terra::extract(raster, xy, method = "simple")[[1L]]
    stopifnot(length(values) == length(cells))
    elevation <- values[match(cell, cells)]
  }
  ocean <- is.finite(elevation) & elevation < 0
  seabed <- ifelse(ocean, -elevation, NA_real_)
  reported_ok <- is.finite(reported) & reported >= 0
  comparable <- coord_ok & ocean & reported_ok
  difference <- rep(NA_real_, nrow(dt))
  difference[comparable] <- reported[comparable] - seabed[comparable]

  # Exactly +100 m passes the historical one-sided check.
  # The historical status names are kept at 100 m for the pipeline.
  passed <- comparable & difference <= tolerance_m
  pass_label <- if (tolerance_m == 100) "within_100m_tolerance" else "within_tolerance"
  fail_label <- if (tolerance_m == 100) "below_seafloor_gt_100m" else "below_seafloor"
  status <- data.table::fcase(
    !coord_ok, "invalid_coordinates",
    !is.finite(elevation), "gebco_missing",
    !ocean, "gebco_land_or_sea_level",
    !is.finite(reported), "reported_depth_missing_or_invalid",
    reported < 0, "negative_reported_depth",
    passed, pass_label,
    default = fail_label
  )
  reported_status <- data.table::fcase(
    point$missing, "missing",
    !is.finite(reported), "invalid",
    reported < 0, "negative",
    default = "available"
  )

  # Intervals as additional diagnostics. depthAccuracy is documented and not
  # simply added to the tolerance. No substitute for a missing point depth.
  interval_ok <- is.finite(lo) & is.finite(hi) & lo >= 0 & hi >= lo
  limit <- seabed + tolerance_m
  interval_status <- data.table::fcase(
    !interval_ok, "interval_unavailable_or_invalid",
    !ocean, "gebco_unavailable",
    lo > limit, "whole_interval_below_limit",
    hi > limit, "interval_overlaps_limit",
    default = "within_limit"
  )

  candidate <- point$missing & ocean & seabed >= deepsea_m
  dt[, `:=`(
    gebco_elevation_m = elevation,
    gebco_depth_m = seabed,
    reported_depth_m = reported,
    depth_difference_m = difference,
    bathymetry_qc_status = status,
    gebco_qc_pass = passed,
    gebco_qc_tolerance_m = tolerance_m,
    gebco_cell = cell,
    gebco_reported_depth_status = reported_status,
    min_depth_m = lo,
    max_depth_m = hi,
    depth_accuracy_m = accuracy,
    gebco_interval_status = interval_status,
    gebco_deepsea_500m = ocean & seabed >= 500,
    gebco_in_deepsea_domain = ocean & seabed >= deepsea_m,
    gebco_missing_depth_candidate = candidate
  )]
  # Unknown GEBCO depth stays NA in both deep-sea domains.
  dt[!ocean, `:=`(gebco_deepsea_500m = NA, gebco_in_deepsea_domain = NA)]

  groups <- intersect(c("source", "dataset_ID", "datasetKey"), names(dt))
  if ("dataset_ID" %in% groups) groups <- setdiff(groups, "datasetKey")
  source_group <- intersect("source", groups)
  summary_cols <- c(source_group, "bathymetry_qc_status")
  by_status <- dt[, .(records = .N), by = summary_cols]
  data.table::setorderv(by_status, summary_cols)
  depth_flow <- dt[, .(records = .N), by = c(
    source_group, "gebco_reported_depth_status", "bathymetry_qc_status",
    "gebco_in_deepsea_domain"
  )]
  dataset_summary <- dt[, .(
    records = .N,
    compared = sum(is.finite(depth_difference_m)),
    passed = sum(gebco_qc_pass),
    below_seafloor = sum(is.finite(depth_difference_m) & !gebco_qc_pass),
    on_land_or_zero = sum(bathymetry_qc_status == "gebco_land_or_sea_level"),
    missing_reported_depth = sum(gebco_reported_depth_status == "missing"),
    missing_depth_candidates = sum(gebco_missing_depth_candidate),
    passed_gebco_below_domain = sum(gebco_qc_pass & !gebco_in_deepsea_domain,
                                  na.rm = TRUE)
  ), by = eval(if (length(groups)) groups else NULL)]
  thresholds <- sort(unique(c(50, tolerance_m, 100, 200)))
  sensitivity <- data.table::rbindlist(lapply(thresholds, function(t) {
    dt[, .(tolerance_m = t,
           compared = sum(is.finite(depth_difference_m)),
           passed = sum(depth_difference_m <= t, na.rm = TRUE),
           flagged = sum(depth_difference_m > t, na.rm = TRUE)),
       by = eval(if (length(source_group)) source_group else NULL)]
  }))
  stopifnot(sum(by_status$records) == nrow(dt),
            sum(depth_flow$records) == nrow(dt),
            sum(dataset_summary$passed) == sum(passed),
            all(sensitivity$compared == sensitivity$passed + sensitivity$flagged))

  if (!dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)) {
    stop("Output folder could not be created: ", output_dir)
  }
  write_csv <- function(x, name) data.table::fwrite(x, file.path(output_dir, name))
  benthos_gebco_validated <- dt[gebco_qc_pass == TRUE]
  write_csv(dt, "benthos_analysis_v2_gebco_full_qc.csv")
  write_csv(benthos_gebco_validated, "benthos_analysis_v3_gebco_validated.csv")
  write_csv(by_status, "gebco_qc_summary.csv")
  write_csv(depth_flow, "gebco_qc_depth_flow.csv")
  write_csv(dataset_summary, "gebco_qc_by_dataset.csv")
  write_csv(sensitivity, "gebco_qc_sensitivity.csv")
  write_csv(data.table::data.table(
    input = csv_path, gebco = gebco_path, raster_variable = names(raster),
    raster_resolution_x_deg = terra::res(raster)[1L],
    raster_resolution_y_deg = terra::res(raster)[2L],
    tolerance_m = tolerance_m, deepsea_m = deepsea_m,
    input_records = nrow(dt), passed_records = nrow(benthos_gebco_validated),
    terra_version = as.character(utils::packageVersion("terra")),
    data_table_version = as.character(utils::packageVersion("data.table"))
  ), "gebco_qc_run.csv")
  print(by_status)
  message(nrow(benthos_gebco_validated), " / ", nrow(dt), " passed. Output: ", output_dir)
  invisible(benthos_gebco_validated)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) && length(args) != 3L) {
    stop("Usage: Rscript gebco_depth_plausibility.R INPUT.csv GEBCO.nc OUTPUT_FOLDER")
  }
  if (length(args)) {
    csv_path <- args[1L]
    gebco_path <- args[2L]
    output_dir <- args[3L]
  }
}

# The object name matches the entry point of gebco_dedupl(3).R.
benthos_gebco_validated <- run_gebco_qc(
  csv_path, gebco_path, output_dir, tolerance_m, deepsea_m
)
