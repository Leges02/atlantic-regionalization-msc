# =======================================================================================================
# OBIS Query – (here for the Benthos of the Atlantic Ocean)
#
# Workflow:
#   1. OBIS-download (with filters, in this case: Animalia, Atlantic-Bounding Box, depth >= 500 m)
#   2. column trimming from 292 to 46 columns
#   3. depth filter (>= 500m) and spatial cropping to the atlantic shapefile
#   4. remove points on land
#   5. checking bathymetry using the GEBCO grid + depth plausibility check
#   6. summary and saving the final dataset
#
# Output:   obis_atlantic_raw.csv               – directly after download
#           obis_atlantic_raw_col_clean.csv     - after trimming the columns
#           obis_atlantic_500plus_raw.csv       – after depth filter + spatial cropping
#           obis_atlantic_500plus_clean_V5.csv  – after removing points on land
#           obis_atlantic_500plus_clean_gebco_V5.csv - after checking bathymetry + depth plausibility
# =======================================================================================================

# ── Loading packages ───────────────────────────────────────────────────────────────────────────────────

library(robis)
library(obistools)
library(dplyr)
library(data.table)
library(sf)

# ── set working directory ──────────────────────────────────────────────────────────────────────────────
setwd("~/Dataset_MA_final/data") 

# ── parameters ─────────────────────────────────────────────────────────────────────────────────────────
STUDY_AREA <- "POLYGON((-80 70,-80 -60,30 -60,30 70,-80 70))"
MIN_DEPTH  <- 500


# =======================================================================================================
# STEP 1: OBIS-Download
# =======================================================================================================

cat("starting OBIS-download...\n")
cat(sprintf("area:     %s\n", STUDY_AREA))
cat(sprintf("minimum depth: %d m\n\n", MIN_DEPTH))

obis_raw_download <- occurrence(
  geometry   = "POLYGON((-80 70,-80 -60,30 -60,30 70,-80 70))",  # pred_within
  startdepth = 500,                                              # pred_gte("depth", 500)
  taxonid    = 2,                                                # pred -> AphiaID
  absence    = "false"                                           # pred("occurrenceStatus","PRESENT")
)

obis_raw <- obis_raw_download %>%
  filter(
    !is.na(decimalLongitude), !is.na(decimalLatitude),   # entspricht hasCoordinate = TRUE
    is.na(basisOfRecord) | basisOfRecord != "FOSSIL_SPECIMEN"  # basisOfRecord-Ausschluss
  )

cat(sprintf("after download:              %d rows\n", nrow(obis_raw)))

# Save the raw dataset after download
fwrite(as.data.table(obis_raw), "obis_atlantic_raw.csv")
cat("saved as: obis_atlantic_raw.csv\n")

# to view the data or to work with the data in a new Rsession without downloading again:
# obis_raw <- fread("obis_atlantic_raw.csv")

# =======================================================================================================
# STEP 2: column trimming from 292 to 46 
# =======================================================================================================

# load the columns to be retained, this .csv has to be made in advance!
keep_cols <- trimws(readLines("obis_impo_col_only.csv"))
keep_cols <- keep_cols[nchar(keep_cols) > 0]

# import csv (headers only, to check column names)
header <- fread("obis_atlantic_raw.csv", nrows = 0)
available_cols <- names(header)

# keep only those columns that are listed in the csv (keep_cols) and the raw dataset
cols_to_keep <- intersect(keep_cols, available_cols)

# display missing columns from the list (for verification, and should not send a message in the console)
missing <- setdiff(keep_cols, available_cols)
if (length(missing) > 0) {
  message("columns in impo_col_only.csv, but not in raw.CSV: ", paste(missing, collapse = ", "))
}

# import the entire file, but only the desired columns
data_OBIS <- fread("obis_atlantic_raw.csv", select = cols_to_keep)

# save result as .csv
fwrite(dataOBIS, "obis_atlantic_raw_all_col_clean.csv")

# shows all the retained columns
message("retained columns    (", length(cols_to_keep), "): ", paste(cols_to_keep, collapse = ", "))


# =======================================================================================================
# STEP 3: depth filter (>= 500m) and spatial cropping to the atlantic shapefile
# =======================================================================================================

# to view the data or to work with the data in a new Rsession:
# data_OBIS <- fread("obis_atlantic_raw_all_col_clean.csv")

# set maximum coordinate uncertainty
max_coord_uncertainty <- 25000   # in meters, minimum spatial accuracy

# filter for >= 500m depth
# note: depth >= 500 is already enforced by startdepth in the download (STEP 1) -
# kept here as a sanity check, analogous to the GBIF-script, in case OBIS depth field is inconsistent
data_OBIS_500 <- data_OBIS[
  depth >= 500 &
    (is.na(coordinateUncertaintyInMeters) |
       coordinateUncertaintyInMeters <= max_coord_uncertainty)]

cat(sprintf("after depth/accuracy filtering (>= 500m, <= %dm uncertainty): %d rows\n",
            max_coord_uncertainty, nrow(data_OBIS_500)))

# spatial cropping to the atlantic shapefile
cat("spatial cropping to the atlantic shapefile...\n")
study_area <- st_read("atlantic_ocean.shp") %>% st_as_sf()

data_sf <- data_OBIS_500 %>%
  as.data.frame() %>%
  st_as_sf(coords = c("decimalLongitude", "decimalLatitude"), crs = 4326)

sf_use_s2(FALSE)
out <- st_intersection(data_sf, study_area)

data_OBIS_AO <- out %>%
  mutate(
    decimalLongitude = st_coordinates(.)[, 1],
    decimalLatitude  = st_coordinates(.)[, 2]
  ) %>%
  st_drop_geometry()

cat(sprintf("after spatial cropping to the atlantic shapefile: %d rows\n", nrow(data_OBIS_AO)))

fwrite(data_OBIS_500, "obis_atlantic_500plus_raw.csv")
cat("saved as: obis_atlantic_500plus_raw.csv\n")

# to view the data or to work with the data in a new Rsession:
# data_OBIS_500 <- fread("obis_atlantic_500plus_raw.csv")


# =======================================================================================================
# STEP 4: remove points on land via obistools (buffer = 0)
# =======================================================================================================

cat("check for points on land...\n")
data_on_land <- check_onland(data_OBIS_AO, report = TRUE, buffer = 0)

if (nrow(data_on_land) > 0) {
  cat(sprintf("points removed from the map:  %d\n", nrow(data_on_land)))
  data_OBIS_LC <- data_OBIS_AO[-data_on_land$row, ]
} else {
  cat("no points found on land.\n")
  data_OBIS_LC <- data_OBIS_AO
}

cat(sprintf("after removing points on land:           %d rows\n", nrow(data_OBIS_LC)))

# save intermediate result after land-point removal
fwrite(as.data.table(data_OBIS_LC), "obis_atlantic_500plus_clean_V5.csv")
cat("saved as: obis_atlantic_500plus_clean_V5.csv\n")

# to view the data or to work with the data in a new Rsession:
# data_OBIS_LC <- fread("obis_atlantic_500plus_clean_V5.csv")

# =======================================================================================================
# STEP 5: checking bathymetry using the GEBCO grid + depth plausibility check
# =======================================================================================================

library(terra)

GEBCO_PATH      <- ("GEBCO_2026.nc") # -> make sure the GEBCO file is in the working directory
GEBCO_TOLERANCE <- 100   # m, permitted deviation (grid resolution(slope gradient)

add_bathymetry_gebco <- function(df, raster_path,
                                 lon_col = "decimalLongitude",
                                 lat_col = "decimalLatitude") {
  bathy_raster <- terra::rast(raster_path)
  
  if (is.na(crs(bathy_raster)) || crs(bathy_raster) == "") {
    cat("  Note: no CRS found in raster – setting EPSG:4326 (WGS84)\n")
    crs(bathy_raster) <- "EPSG:4326"
  }
  
  coords_df <- as.data.frame(df[, c(lon_col, lat_col), with = FALSE])
  pts <- terra::vect(coords_df, geom = c(lon_col, lat_col), crs = "EPSG:4326")
  
  extracted           <- terra::extract(bathy_raster, pts, method = "bilinear")
  bathy_col           <- names(extracted)[2]
  df$bathymetry_gebco <- extracted[[bathy_col]]
  df$gebco_depth      <- abs(df$bathymetry_gebco)
  df$depth_diff       <- df$depth - df$gebco_depth   # >0 = deeper than thee seabed
  df
}


# extract bathymetry
cat("\ncalculate bathymetry using the local GEBCO grid...\n")
data_OBIS_gebco <- add_bathymetry_gebco(as.data.table(data_OBIS_LC), raster_path = GEBCO_PATH)

cat(sprintf("bathymetry calculated for: %d / %d points (%.1f%%)\n",
            sum(!is.na(data_OBIS_gebco$gebco_depth)), nrow(data_OBIS_gebco),
            100 * mean(!is.na(data_OBIS_gebco$gebco_depth))))

# depth plausibility versus GEBCO
n_na  <- sum(is.na(data_OBIS_gebco$gebco_depth))
n_bad <- sum(data_OBIS_gebco$depth_diff > GEBCO_TOLERANCE, na.rm = TRUE)
cat(sprintf("without a GEBCO value (NA):        %d\n", n_na))
cat(sprintf("deeper than the seabed (> %d m):   %d\n", GEBCO_TOLERANCE, n_bad))

data_OBIS_final <- data_OBIS_gebco[is.na(gebco_depth) | depth_diff <= GEBCO_TOLERANCE]
cat(sprintf("according to GEBCO plausibility:    %d rows\n", nrow(data_OBIS_final)))

# =======================================================================================================
# STEP 6: summary and saving the final dataset
# =======================================================================================================

cat("\n========== SUMMARY ==========\n")
cat(sprintf("  after download:                         %d rows\n", nrow(data_OBIS)))
cat(sprintf("  after depth/coordinate accuracy filter: %d rows\n", nrow(data_OBIS_500)))
cat(sprintf("  after spatial layout:                   %d rows\n", nrow(out)))
cat(sprintf("  after removing points on land:          %d (removed: %d)\n",
            nrow(out) - if (exists("data_on_land")) nrow(data_on_land) else 0,
            if (exists("data_on_land")) nrow(data_on_land) else 0))
cat(sprintf("  after GEBCO plausibility:               %d (removed: %d, without GEBCO/NA: %d)\n",
            nrow(data_OBIS_gebco), n_bad, n_na))
cat(sprintf("  final dataset:                          %d rows\n", nrow(data_OBIS_final)))
cat("===============================\n")

# saving the final dataset
fwrite(as.data.table(data_OBIS_final), "obis_atlantic_500plus_clean_gebco_V5.csv")
cat("saved as: obis_atlantic_500plus_clean_gebco_V5.csv\n")
cat("\n=== OBIS Query finished ===\n")

# to view the final dataset
# final_data <- fread("obis_atlantic_500plus_clean_gebco_V5.csv")
# View(final_data)
