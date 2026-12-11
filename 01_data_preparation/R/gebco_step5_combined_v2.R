# Stand-alone GEBCO comparison for atlantic_benthos_combined.csv.
# Einmalig in R: install.packages(c("data.table", "terra"))
# In Positron, run the whole script and select both files.
# The unchanged STEP 5 expects the file name GEBCO_2026.nc.

run_gebco <- function(combined_csv, gebco_nc) {
  library(data.table)

  atlantic_csv <- normalizePath(combined_csv, winslash = "/", mustWork = TRUE)
  gebco_nc <- normalizePath(gebco_nc, winslash = "/", mustWork = TRUE)
  if (basename(gebco_nc) != "GEBCO_2026.nc") {
    stop("STEP 5 expects GEBCO_2026.nc. Please rename the GEBCO file accordingly.")
  }

  output_csv <- file.path(dirname(combined_csv),
                          "atlantic_benthos_final_gebco_checked.csv")
  if (file.exists(output_csv)) stop("Output file already exists: ", output_csv)

  message("Reading atlantic CSV: ", combined_csv)
  data_GBIF_LC <- fread(combined_csv, na.strings = c("", "NA", "NULL"))
  if (!"depth" %in% names(data_GBIF_LC)) stop("Missing CSV column: depth")
  if (anyDuplicated(names(data_GBIF_LC))) stop("The CSV contains duplicate column names.")

  choose_coordinate <- function(target, aliases, label, exclude) {
    columns <- setdiff(names(data_GBIF_LC), exclude)
    if (target %in% columns) return(target)
    normalized <- tolower(gsub("[^[:alnum:]]", "", columns))
    hits <- columns[normalized %in% aliases]
    if (length(hits) == 1L) return(hits)
    if (!length(columns)) stop("No column available for ", label, ".")
    selected <- utils::menu(columns, graphics = FALSE,
                           title = paste("Select CSV column for", label, ":"))
    if (selected == 0L) stop("No column selected for ", label, ".")
    columns[[selected]]
  }

  lon_source <- choose_coordinate(
    "decimalLongitude", c("decimallongitude", "longitude", "lon", "long", "decimallon"),
    "Longitude", c("depth", "decimalLatitude")
  )
  lat_source <- choose_coordinate(
    "decimalLatitude", c("decimallatitude", "latitude", "lat", "decimallat"),
    "Breitengrad (Latitude)", c("depth", lon_source)
  )
  coordinates <- c(decimalLongitude = lon_source, decimalLatitude = lat_source)
  for (target in names(coordinates)) {
    column <- coordinates[[target]]
    message(target, " <- ", column)
    if (column != target) set(data_GBIF_LC, j = target, value = data_GBIF_LC[[column]])
  }
  required <- c(names(coordinates), "depth")
  if (nrow(data_GBIF_LC) == 0L) stop("The combined CSV contains no records.")
  for (column in required) {
    values <- data_GBIF_LC[[column]]
    if (all(is.na(values))) {
      set(data_GBIF_LC, j = column, value = as.numeric(values))
    } else if (!is.numeric(values)) {
      stop("CSV column must be numeric: ", column)
    }
  }
  message("Records read: ", nrow(data_GBIF_LC))

  previous_dir <- setwd(dirname(gebco_nc))
  on.exit(setwd(previous_dir), add = TRUE)

# =======================================================================================================
# STEP 5: checking bathymetry using the GEBCO grid + depth plausibility check
# =======================================================================================================

library(terra)

GEBCO_PATH      <- ("GEBCO_2026.nc") # -> make sure the GEBCO file is in the working directory
GEBCO_TOLERANCE <- 100   # m, permitted deviation (grid resolution/slope gradient)

# 
add_bathymetry_gebco <- function(df, raster_path,
                                 lon_col = "decimalLongitude",
                                 lat_col = "decimalLatitude") {
  bathy_raster <- terra::rast(raster_path)

  if (is.na(crs(bathy_raster)) || crs(bathy_raster) == "") {
    cat("  note: no CRS gound in the grid – set EPSG:4326 (WGS84)\n")
    crs(bathy_raster) <- "EPSG:4326"
  }

  coords_df <- as.data.frame(df[, c(lon_col, lat_col), with = FALSE])
  pts <- terra::vect(coords_df, geom = c(lon_col, lat_col), crs = "EPSG:4326")

  extracted           <- terra::extract(bathy_raster, pts, method = "bilinear")
  bathy_col           <- names(extracted)[2]
  df$bathymetry_gebco <- extracted[[bathy_col]]
  df$gebco_depth      <- abs(df$bathymetry_gebco)
  df$depth_diff       <- df$depth - df$gebco_depth   # >0 = deeper than the seabed
  df
}

# extract Bathymetrie 
cat("\ncalculate bathymetry using the local GEBCO grid...\n")
data_GBIF_gebco <- add_bathymetry_gebco(as.data.table(data_GBIF_LC), raster_path = GEBCO_PATH)

cat(sprintf("bathymetry calculated for: %d / %d points (%.1f%%)\n",
            sum(!is.na(data_GBIF_gebco$gebco_depth)), nrow(data_GBIF_gebco),
            100 * mean(!is.na(data_GBIF_gebco$gebco_depth))))

# depth plausibility versus GEBCO 
n_na  <- sum(is.na(data_GBIF_gebco$gebco_depth))
n_bad <- sum(data_GBIF_gebco$depth_diff > GEBCO_TOLERANCE, na.rm = TRUE)
cat(sprintf("without a GEBCO value (NA):        %d\n", n_na))
cat(sprintf("deeper than the seabed (> %d m):   %d\n", GEBCO_TOLERANCE, n_bad))

data_GBIF_final <- data_GBIF_gebco[is.na(gebco_depth) | depth_diff <= GEBCO_TOLERANCE]
cat(sprintf("according to GEBCO plausibility:    %d rows\n", nrow(data_GBIF_final)))


  fwrite(data_GBIF_final, output_csv)
  message("Saved: ", output_csv)
  invisible(data_GBIF_final)
}

message("Select combined CSV: atlantic_benthos_combined.csv")
combined_csv <- file.choose()
message("Select GEBCO raster: GEBCO_2026.nc")
gebco_nc <- file.choose()
data_GBIF_final <- run_gebco(combined_csv, gebco_nc)
