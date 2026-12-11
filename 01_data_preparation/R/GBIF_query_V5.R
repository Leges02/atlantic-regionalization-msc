# =======================================================================================================
# GBIF Query – (here for the Benthos of the Atlantic Ocean)
#
# Workflow:
#   1. GBIF-download (with filters, in this case: Animalia, Atlantik-Bounding Box, depth >= 500 m)
#   2. column trimming from 51 to 27 columns
#   3. basic filters: depth filter (>= 500m) and spatial cropping to the atlantic shapefile
#   4. remove points on land 
#   5. checking bathymetry using the GEBCO grid + depth plausibility check
#   6. summary and saving the final dataset
#
# Output:   gbif_atlantic_raw.csv           – directly after download
#           gbif_atlantic_raw_col_clean.csv - after trimming the cloumns
#           gbif_atlantic_500plus_raw.csv   – after depth filter + spatial cropping
#           gbif_atlantic_500plus_clean_V5.csv – after removing points on land
#           gbif_atlantic_500plus_clean_gebco_V5.csv - after checking bathymetry + depth plausibility
# =======================================================================================================

# ── Loading packages ───────────────────────────────────────────────────────────────────────────────────

library(magrittr)
library(rgbif)
library(dplyr)
library(data.table)
library(sf)
library(obistools)

# ── set working directory ──────────────────────────────────────────────────────────────────────────────
setwd("~/Dataset_MA_final/data")

# ── GBIF- login details ────────────────────────────────────────────────────────────────────────────────
user  <- Sys.getenv("GBIF_USER")    # GBIF user name, set beforehand with: Sys.setenv(GBIF_USER = "...")
pwd   <- Sys.getenv("GBIF_PWD")     # never store the GBIF password in the code
email <- Sys.getenv("GBIF_EMAIL")   # GBIF-E-Mail-Adresse


# =======================================================================================================
# STEP 1: GBIF-Download
# =======================================================================================================
# occ_download(
# pred_within("POLYGON((-80 70,-80 -60,30 -60,30 70,-80 70))"), -> atlantic ocean bounding box
# pred_gte("depth", 500), -> only >= 500m depth
# pred("hasGeospatialIssue", FALSE), -> no geospatial issues, like faulty coordinates
# pred("hasCoordinate", TRUE), -> must have coordinates
# pred("occurrenceStatus", "PRESENT"), -> only present occurence
# pred_not(pred_in("basisOfRecord", c("FOSSIL_SPECIMEN"))), -> every basis of record but fossil specimen
# pred("taxonKey", 1), -> only Animalia
# format = "SIMPLE_CSV", -> output file is a .csv file
# user = user, pwd = pwd, email = email) -> GBIF login details

cat("Request GBIF download...\n")

occ_download(
  pred_within("POLYGON((-80 70,-80 -60,30 -60,30 70,-80 70))"),
  pred_gte("depth", 500),
  pred("hasGeospatialIssue", FALSE),
  pred("hasCoordinate", TRUE),
  pred("occurrenceStatus", "PRESENT"),
  pred_not(pred_in("basisOfRecord", c("FOSSIL_SPECIMEN"))),
  pred("taxonKey", 1),
  format = "SIMPLE_CSV",
  user = user, pwd = pwd, email = email)

# after receiving the GBIF confirmation email enter the download key here:
download_key <- "0004567-260623161305970"   # ←  "downloadkey"

cat("waiting for the download to complete...\n")
occ_download_wait(download_key)

data_GBIF <- occ_download_get(download_key) %>%
  occ_download_import() %>%
  setDT()

cat(sprintf("after download:              %d rows\n", nrow(data_GBIF)))

fwrite(data_GBIF, "gbif_atlantic_raw.csv")
cat("saved as: gbif_atlantic_raw.csv\n")

# to view the raw data or to work with the raw data in a new Rsession without downloading again: 
# data_GBIF_raw <- fread("gbif_atlantic_raw.csv")

# =======================================================================================================
# STEP 2: column trimming from 51 columns to 28 columns
# =======================================================================================================

# load the columns to be retained, this .csv has to be made in advance!
keep_cols <- trimws(readLines("gbif_imp_col_only.csv"))
keep_cols <- keep_cols[nchar(keep_cols) > 0]

# import csv (headers only, to check column names)
header <- fread("gbif_atlantic_raw.csv", nrows = 0)
available_cols <- names(header)

# keep only those columns that are listed in the csv (keep_cols) and the raw dataset
cols_to_keep <- intersect(keep_cols, available_cols)

# display missing columns from the list (for verification, and should not send a message in the console)
missing <- setdiff(keep_cols, available_cols)
if (length(missing) > 0) {
  message("columns in impo_col_only.csv, but not in raw.CSV: ", paste(missing, collapse = ", "))
}

# import the entire file, but only the desired columns
data_GBIF <- fread("gbif_atlantic_raw.csv", select = cols_to_keep)

# save result as .csv
fwrite(data_GBIF, "gbif_atlantic_raw_all_col_clean.csv")

# shows all the retained columns
message("retained columns (", length(cols_to_keep), "): ", paste(cols_to_keep, collapse = ", "))


# =======================================================================================================
# STEP 3: depth filter (>= 500m) and spatial cropping to the atlantic shapefile
# =======================================================================================================

# set maximum coordinate uncertainty
max_coord_uncertainty <- 25000   # in meters, minimum spatial accuracy

# filter for >= 500m depth 
data_GBIF_500 <- data_GBIF[
  depth >= 500 &
    (is.na(coordinateUncertaintyInMeters) |
       coordinateUncertaintyInMeters <= max_coord_uncertainty)]

cat(sprintf("after depth/accuracy filtering (>= 500m, <= %dm uncertainty): %d rows\n",
            max_coord_uncertainty, nrow(data_GBIF_500)))

# spatiall cropping to the atlantic shapefile
cat("spatail cropping to the atlantic shapefile...\n")
study_area <- st_read("atlantic_ocean.shp") %>% st_as_sf()

data_sf <- data_GBIF_500 %>%
  as.data.frame() %>%
  st_as_sf(coords = c("decimalLongitude", "decimalLatitude"), crs = 4326)

sf_use_s2(FALSE)
out <- st_intersection(data_sf, study_area)

data_GBIF_AO <- out %>%
  mutate(
    decimalLongitude = st_coordinates(.)[, 1],
    decimalLatitude  = st_coordinates(.)[, 2]
  ) %>%
  st_drop_geometry()

cat(sprintf("after spatail cropping to the atlantic shapefile: %d rows\n", nrow(data_GBIF_AO)))

fwrite(data_GBIF_500, "gbif_atlantic_500plus_raw.csv")
cat("saved as: gbif_atlantic_500plus_raw.csv\n")

# to view the data or to work with the data in a new Rsession without downloading again:
# data_GBIF_500 <- fread("gbif_atlantic_500plus_raw.csv")

# =======================================================================================================
# STEP 4: remove points on land via obistools (buffer = 0)
# =======================================================================================================

cat("check for points on land...\n")
data_on_land <- check_onland(data_GBIF_AO, report = TRUE, buffer = 0)

if (nrow(data_on_land) > 0) {
  cat(sprintf("points removed from the map:  %d\n", nrow(data_on_land)))
  data_GBIF_LC <- data_GBIF_AO[-data_on_land$row, ]
} else {
  cat("no points found on land.\n")
}

cat(sprintf("after removing points on land:           %d rows\n", nrow(data_GBIF_LC)))

# save intermediate result after land-point removal
fwrite(as.data.table(data_GBIF_LC), "gbif_atlantic_500plus_clean_V5.csv")
cat("saved as: gbif_atlantic_500plus_clean_V5.csv\n")

# to view the data or to work with the data in a new Rsession:
# data_GBIF_LC <- fread("gbif_atlantic_500plus_clean_V5.csv")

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


# =======================================================================================================
# STEP 6: summary and saving the final dataset
# =======================================================================================================

cat("\n========== SUMMARY ==========\n")
cat(sprintf("  after download:                         %d rows\n", nrow(data_GBIF)))
cat(sprintf("  after depth/coordinate accuracy filter: %d rows\n", nrow(data_GBIF_500)))
cat(sprintf("  after spatial layout:                   %d rows\n", nrow(out)))
cat(sprintf("  after removing poitns on land:          %d (removed: %d)\n",
            nrow(out) - if (exists("data_on_land")) nrow(data_on_land) else 0,
            if (exists("data_on_land")) nrow(data_on_land) else 0))
cat(sprintf("  after GEBCO plausibility:               %d (removed: %d, without GEBCO/NA: %d)\n",
            nrow(data_GBIF_gebco), n_bad, n_na))
cat(sprintf("  final dataset:                          %d rows\n", nrow(data_GBIF_final)))
cat("===============================\n")

# saving the final dataset
fwrite(as.data.table(data_GBIF_final), "gbif_atlantic_500plus_clean_gebco_V5.csv")
cat("saved as: gbif_atlantic_500plus_clean_gebco_V5.csv\n")
cat("\n=== GBIF Query finished ===\n")

# to view the final dataset
# final_data <- fread("gbif_atlantic_500plus_clean_gebco_V5.csv")
# View(final_data)

