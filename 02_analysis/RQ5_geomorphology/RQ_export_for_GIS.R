# ==============================================================================
# RQ_export_for_GIS.R  -  map layers for ArcGIS Pro (one GeoPackage file)
# ==============================================================================
# Writes <ROOT>/gis_export/maps_for_arcgis.gpkg with the layers
#   study_area          Atlantikpolygon (Untersuchungsgebiet)
#   sba                 Atlantic Seabed Areas I-IX (Feld SBA)
#   ebsa                EBSAs (GLOBAL_ID, NAME)
#   cells_100km         the 472 community cells as true 100x100 km squares (EPSG:6933),
#                       with SBA, records, species, in_RQ3_gap500 / in_RQ3_gap1000 (0/1)
#   env_clusters_1deg   1-degree environmental grid with cluster, cluster_label and environmental values
#   records_density_2deg number of benthic records per 2-degree cell (>= 500 m), with log10_n
#   terrain_classes_1deg  terrain classes T1-T3 (1 degree; from RQ5_Geomorphology.R, optional)
# and also palette_hex.csv (colour values for the symbology in ArcGIS).
#
# Start: Rscript RQ_export_for_GIS.R [PROJECT_FOLDER]
# Packages: sf, dplyr. The 100 km grid is created exactly as in RQ2/RQ3 from the SBA bounding box
# and checked against the cell centres in the result files.
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
ROOT <- if (length(args) >= 1L) args[1] else "~/masterthesis_final_version/02_analysis"
if (!dir.exists(ROOT)) stop("Project folder not found: ", ROOT, call. = FALSE)
PRIMARY_GAP <- 500   # which run counts as main run for clusters/cells (500 or 1000)

suppressPackageStartupMessages({ library(sf); library(dplyr) })
suppressMessages(sf_use_s2(FALSE))
OUTDIR <- file.path(ROOT, "gis_export"); dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
GPKG <- file.path(OUTDIR, "maps_for_arcgis.gpkg")
if (file.exists(GPKG)) unlink(GPKG)

res <- function(rq, ...) file.path(ROOT, rq, "results", ...)
DATA_DIRS <- c(file.path(ROOT, c("RQ1", "RQ2", "RQ3", "RQ4"), "data"), file.path(ROOT, "data"))
find_data <- function(...) {
  for (d in DATA_DIRS) for (f in c(...)) { p <- file.path(d, f); if (file.exists(p)) return(p) }
  NULL
}
rd <- function(path) {
  lines <- iconv(readLines(path, warn = FALSE, encoding = "UTF-8"), "UTF-8", "UTF-8", sub = "")
  lines[1] <- sub("^\\ufeff", "", lines[1])
  sep <- if (grepl(";", lines[1], fixed = TRUE)) ";" else ","
  read.csv(text = lines, sep = sep, check.names = FALSE, stringsAsFactors = FALSE, encoding = "UTF-8")
}
read_poly <- function(..., label) {
  p <- find_data(...)
  if (is.null(p)) stop(label, " not found in: ", paste(DATA_DIRS, collapse = ", "), call. = FALSE)
  x <- st_read(p, quiet = TRUE)
  if (is.na(st_crs(x))) stop("CRS missing: ", p, call. = FALSE)
  st_transform(st_make_valid(x), 4326)
}
put <- function(x, layer) {
  st_write(x, GPKG, layer = layer, delete_layer = TRUE, quiet = TRUE)
  message(sprintf("  Layer %-22s %6d Objekte", layer, nrow(x)))
}
STATUS <- character()
try_layer <- function(name, expr) {
  r <- tryCatch({ force(expr); "OK" }, error = function(e) paste("SKIPPED:", conditionMessage(e)))
  STATUS[name] <<- r
  if (r != "OK") message("  ", name, " - ", r)
}

SBA_LEVELS <- paste("SBA", as.character(utils::as.roman(1:9)))
PAL8 <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948")

# --- Vektor-Grundlagen ---------------------------------------------------------
sba <- NULL
try_layer("sba", {
  sba <- read_poly("AtlanticSeabedAreas_WGS84.shp", label = "SBA-Shapefile")
  sba$SBA <- factor(sba$Name, levels = SBA_LEVELS)
  put(sba |> mutate(SBA = as.character(SBA)) |> dplyr::select(any_of(c("DN", "SBA", "Name"))), "sba")
})
try_layer("study_area", put(read_poly("atlantic_polygon.shp", label = "Atlantikpolygon") |> dplyr::select(1), "study_area"))
try_layer("ebsa", {
  e <- read_poly("EBSA_Atlantic_2026.shp", "Atlantic_EBSA.gpkg", label = "EBSA-Layer")
  put(e |> dplyr::select(any_of(c("GLOBAL_ID", "NAME"))), "ebsa")
})

# --- 100-km-Gemeinschaftszellen ---------------------------------------------------
try_layer("cells_100km", {
  if (is.null(sba)) stop("SBA layer missing")
  sba_eq <- st_transform(sba, 6933)
  grid <- st_make_grid(sba_eq, cellsize = 100000, square = TRUE, what = "polygons") |>
    st_sf(geometry = _) |> mutate(grid_id = sprintf("G%05d", row_number()))
  meta <- rd(file.path(res("RQ3", if (PRIMARY_GAP == 1000) "RQ3_gap1000" else "RQ3"),
                       "01_RQ3_grid_environment_metadata.csv"))
  g <- grid[match(meta$grid_id, grid$grid_id), ]
  if (anyNA(g$grid_id)) stop("grid_id from the results not in the rebuilt grid")
  ctr <- st_coordinates(st_transform(st_centroid(st_geometry(g)), 4326))
  dev <- max(abs(ctr[, 1] - meta$longitude), abs(ctr[, 2] - meta$latitude))
  if (dev > 1e-3) warning(sprintf(
    "Grid differs from the results (max. deviation %.3f degrees). Use the SBA shapefile as in RQ2!", dev),
    call. = FALSE)
  flag <- function(dir) {
    f <- file.path(dir, "all_matched_01_analysis_cells.csv")
    if (file.exists(f)) as.integer(meta$grid_id %in% rd(f)$grid_id) else NA_integer_
  }
  out <- cbind(g[, "grid_id"], meta[, intersect(c("SBA_grid", "n_records", "n_locations", "n_species"), names(meta))])
  names(out)[names(out) == "SBA_grid"] <- "SBA"
  out$in_RQ3_gap500  <- flag(res("RQ3", "RQ3"))
  out$in_RQ3_gap1000 <- flag(res("RQ3", "RQ3_gap1000"))
  put(out, "cells_100km")
  message(sprintf("  Grid check: max. deviation of the cell centres %.6f degrees", dev))
})

# --- Umweltcluster (1 Grad) -----------------------------------------------------------
try_layer("env_clusters_1deg", {
  d <- res("RQ4", if (PRIMARY_GAP == 1000) "RQ4_gap1000" else "RQ4")
  f <- list.files(d, "^environmental_clusters_k[0-9]+\\.csv$")
  if (!length(f)) stop("environmental_clusters_k*.csv missing in ", d)
  cl <- rd(file.path(d, f[1]))
  pr <- rd(file.path(d, "cluster_environment_profiles.csv"))
  lab <- setNames(sprintf("C%d: %s m, %.1f degC", pr$cluster,
                          format(round(pr$gebco_mean_bottom_depth_m / 10) * 10, big.mark = ",", trim = TRUE),
                          pr$temperature_C), pr$cluster)
  cl$cluster_label <- unname(lab[as.character(cl$cluster)])
  sq <- lapply(seq_len(nrow(cl)), function(i) {
    x <- cl$longitude[i]; y <- cl$latitude[i]
    st_polygon(list(rbind(c(x - .5, y - .5), c(x + .5, y - .5), c(x + .5, y + .5), c(x - .5, y + .5), c(x - .5, y - .5))))
  })
  keep <- intersect(c("cell_id", "cluster", "cluster_label", "gebco_mean_bottom_depth_m", "temperature_C",
                      "oxygen_umol_kg", "poc_flux", "slope_mean_deg", "local_relief_mean_m", "patch"), names(cl))
  put(st_sf(cl[, keep], geometry = st_sfc(sq, crs = 4326)), "env_clusters_1deg")
})

# --- Terrain classes (1 degree), only if RQ5_Geomorphology.R has been run -------------------------
try_layer("terrain_classes_1deg", {
  f <- file.path(ROOT, "RQ5_geomorphology", if (PRIMARY_GAP == 1000) "results_gap500" else "results",
                 "T2_terrain_classes_1deg_cells.csv")
  tc <- rd(f)
  sq <- lapply(seq_len(nrow(tc)), function(i) {
    x <- tc$longitude[i]; y <- tc$latitude[i]
    st_polygon(list(rbind(c(x - .5, y - .5), c(x + .5, y - .5), c(x + .5, y + .5), c(x - .5, y + .5), c(x - .5, y - .5))))
  })
  put(st_sf(tc, geometry = st_sfc(sq, crs = 4326)), "terrain_classes_1deg")
})

# --- Datendichte (2 Grad) --------------------------------------------------------------
try_layer("records_density_2deg", {
  p <- find_data("atlantic_benthos.csv"); if (is.null(p)) stop("atlantic_benthos.csv not found")
  hdr <- names(read.csv(p, nrows = 1, check.names = FALSE))
  cols <- intersect(c("decimalLongitude", "decimalLatitude", "gebco_depth"), hdr)
  x <- if (requireNamespace("data.table", quietly = TRUE))
    data.table::fread(p, select = cols, data.table = FALSE) else read.csv(p)[, cols]
  if ("gebco_depth" %in% names(x)) x <- x[is.finite(x$gebco_depth) & x$gebco_depth >= 500, ]
  x <- x[is.finite(x$decimalLongitude) & is.finite(x$decimalLatitude), ]
  b <- 2
  d <- x |> mutate(lon = floor(decimalLongitude / b) * b + b / 2, lat = floor(decimalLatitude / b) * b + b / 2) |>
    count(lon, lat, name = "n_records") |> mutate(log10_n = log10(n_records))
  sq <- lapply(seq_len(nrow(d)), function(i) st_polygon(list(rbind(
    c(d$lon[i] - b/2, d$lat[i] - b/2), c(d$lon[i] + b/2, d$lat[i] - b/2), c(d$lon[i] + b/2, d$lat[i] + b/2),
    c(d$lon[i] - b/2, d$lat[i] + b/2), c(d$lon[i] - b/2, d$lat[i] - b/2)))))
  put(st_sf(d, geometry = st_sfc(sq, crs = 4326)), "records_density_2deg")
})

# --- Farbtabelle ------------------------------------------------------------------------
pal <- rbind(
  data.frame(element = SBA_LEVELS, hex = c(PAL8, "#4a4a48")),
  data.frame(element = paste0("Cluster ", 1:4), hex = PAL8[1:4]),
  data.frame(element = paste0("Terrain T", 1:3), hex = c("#cfe0f5", "#6f9fd8", "#1f4e8c")),
  data.frame(element = c("Land / EEZ background", "EBSA outline", "Excluded cells (outline)", "Sequential low", "Sequential high"),
             hex = c("#e3e2dd", "#0b0b0b", "#8d8c85", "#eaf2fb", "#1f4e8c")))
write.csv(pal, file.path(OUTDIR, "palette_hex.csv"), row.names = FALSE)

cat("\n=============== GIS-Export ===============\n")
print(data.frame(layer = names(STATUS), status = unname(STATUS)), row.names = FALSE, right = FALSE)
cat("\nDatei:", GPKG, "\n")
