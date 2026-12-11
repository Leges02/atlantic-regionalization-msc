# RQ3: Environmental gradients, species richness and community composition.
# Benthos: atlantic_benthos.csv (comma or semicolon).
# Columns: aphiaID_accepted, taxonRank, species, genus, family, phylum,
# decimalLongitude, decimalLatitude, depth, source.
# taxonRank is used as rank because the CSV has no separate accepted rank.
# SBA: AtlanticSeabedAreas_WGS84.shp with companion files and original attributes.
# Environmental grid from these inputs in the data folder:
# - GEBCO.nc (NetCDF variable elevation, values below sea level negative)
# - atlantic_polygon.shp with .shx, .dbf and .prj (original Atlantic mask)
# - woa23_decav91C0_t00_01.nc (Temperatur, t_an, °C)
# - woa23_all_o00_01.nc (dissolved oxygen, o_an, µmol/kg)
# - fluxglobdat.mat with F, lat and lon (also requires R.matlab).
#   From it the script creates POC_flux.tif in the results folder. An existing
#   POC_flux.tif in data/ can be read directly.
# Alternatively, the already created RQ3_RQ4_environment_1deg.csv can be placed in data/
# and reused for another run.

# R >= 4.2. Start: Rscript SCRIPT.R DATENORDNER [ERGEBNISORDNER]
# Without arguments, ./data and ./results/RQ3 are used.
# The inputs and required R packages are listed in the script header.

# Working directory: set only if the folder exists (keeps the script portable).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L || any(args %in% c("-h", "--help"))) {
  cat("Aufruf: Rscript SCRIPT.R DATENORDNER [ERGEBNISORDNER]\n")
  cat("Without arguments: ./data and ./results/RQ3. Inputs are listed in the script header.\n")
  quit(save = "no", status = if (length(args) > 2L) 2L else 0L)
}
data_dir <- if (length(args) >= 1L) args[1] else "data"
result_dir <- if (length(args) >= 2L) args[2] else file.path("results", "RQ3")
input <- function(name) {
  path <- file.path(data_dir, name)
  if (!file.exists(path)) stop("Input file missing: ", path, call. = FALSE)
  path
}
check_columns <- function(x, columns, label) {
  missing <- setdiff(columns, names(x))
  if (length(missing)) stop(label, " – missing columns: ", paste(missing, collapse = ", "))
}
accepted_species <- function(rank, aphia) {
  !is.na(rank) & toupper(trimws(rank)) == "SPECIES" &
    is.finite(aphia) & aphia > 0 & aphia == floor(aphia)
}
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

packages <- c("sf", "terra", "ncdf4", "dplyr", "tidyr", "data.table", "ggplot2", "vegan", "MASS", "permute")
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop(
  "R packages missing. Run in R: install.packages(c(",
  paste(shQuote(missing_packages), collapse = ", "), "))")
suppressPackageStartupMessages({library(sf); library(dplyr); library(ggplot2); library(vegan)})
set.seed(2026)

# Convert the MATLAB matrix to a north-up WGS84 raster without rescaling F.
prepare_poc <- function() {
  tif_path <- file.path(data_dir, "POC_flux.tif")
  if (file.exists(tif_path)) return(terra::rast(tif_path))
  mat_path <- input("fluxglobdat.mat")
  if (!requireNamespace("R.matlab", quietly = TRUE))
    stop('For fluxglobdat.mat run in R: install.packages("R.matlab")')
  mat <- R.matlab::readMat(mat_path)
  check_columns(mat, c("F", "lat", "lon"), "fluxglobdat.mat")
  lat <- as.numeric(mat$lat)
  lon <- as.numeric(mat$lon)
  flux <- mat$F
  if (length(lat) < 2L || length(lon) < 2L ||
      any(!is.finite(c(lat, lon))) ||
      !identical(dim(flux), c(length(lat), length(lon))) || !is.numeric(flux))
    stop("fluxglobdat.mat: F must be a numeric matrix with rows for lat and columns for lon.")
  if (any(abs(diff(lat) - 0.25) > 1e-7) || any(abs(diff(lon) - 0.25) > 1e-7) ||
      !isTRUE(all.equal(range(lat), c(-89.875, 89.875))) ||
      !isTRUE(all.equal(range(lon), c(-179.875, 179.875))))
    stop("fluxglobdat.mat: the global 0.25° grid with ascending coordinates is expected.")
  if (any(is.infinite(flux)) || any(flux < 0, na.rm = TRUE) || !any(flux > 0, na.rm = TRUE))
    stop("fluxglobdat.mat: F contains invalid flux values or no positive values.")
  flux[is.na(flux)] <- NA_real_
  poc <- terra::rast(nrows = length(lat), ncols = length(lon),
                     xmin = -180, xmax = 180, ymin = -90, ymax = 90,
                     crs = "EPSG:4326")
  terra::values(poc) <- as.vector(t(flux[rev(seq_along(lat)), , drop = FALSE]))
  names(poc) <- "poc_flux"
  output <- file.path(result_dir, "POC_flux.tif")
  poc <- terra::writeRaster(poc, output, overwrite = TRUE,
                            datatype = "FLT4S", NAflag = -9999)
  message("POC-Raster geschrieben: ", output)
  poc
}

# Rebuild the common environmental grid from the original source layers.
build_environment <- function() {
  paths <- c(gebco = input("GEBCO_2026.nc"),
             atlantic = input("atlantic_polygon.shp"),
             temperature = input("woa23_decav91C0_t00_01.nc"),
             oxygen = input("woa23_all_o00_01.nc"))
  poc <- prepare_poc()
  message("Creating the 1° environmental grid from GEBCO, WOA23 and POC flux.")
  work_dir <- tempfile("environment_rasters_", tmpdir = result_dir)
  if (!dir.create(work_dir)) stop("Temporary raster directory could not be created.")
  on.exit(unlink(work_dir, recursive = TRUE), add = TRUE)

  read_woa <- function(path, variable) {
    nc <- ncdf4::nc_open(path)
    on.exit(ncdf4::nc_close(nc))
    v <- nc$var[[variable]]
    if (is.null(v)) stop("WOA variable ", variable, " missing in ", path)
    dim_names <- vapply(v$dim, function(d) d$name, character(1))
    order <- match(c("lon", "lat", "depth"), dim_names)
    extra <- setdiff(seq_along(dim_names), order)
    if (anyNA(order) || any(vapply(v$dim[extra], function(d) d$len != 1L, logical(1))))
      stop("Expected WOA23 with lon, lat, depth and at most one time step: ", path)
    dims <- lapply(v$dim[order], function(d) as.numeric(d$vals))
    names(dims) <- c("lon", "lat", "depth")
    z <- ncdf4::ncvar_get(nc, variable, collapse_degen = FALSE)
    z <- aperm(z, c(order, extra))
    dim(z) <- lengths(dims)
    c(dims, list(values = z, units = v$units))
  }
  temp <- read_woa(paths[["temperature"]], "t_an")
  oxy <- read_woa(paths[["oxygen"]], "o_an")
  if (!identical(temp$lon, oxy$lon) || !identical(temp$lat, oxy$lat) ||
      length(temp$lon) < 2L || length(temp$lat) < 2L ||
      any(abs(diff(temp$lon) - 1) > 1e-6) || any(abs(diff(temp$lat) - 1) > 1e-6) ||
      any(abs(temp$lon) > 179.5 + 1e-6) || any(abs(temp$lat) > 89.5 + 1e-6))
    stop("Temperature and oxygen must use the same ascending 1° WOA grid in WGS84.")
  oxygen_units <- tolower(gsub("[µμ]", "u", oxy$units))
  if (length(oxygen_units) != 1L ||
      !grepl("umol|micromol", oxygen_units) || !grepl("kg|kilogram", oxygen_units))
    stop("WOA23 oxygen expected in µmol/kg. Unit found: ", oxy$units)

  template <- terra::rast(ncols = length(temp$lon), nrows = length(temp$lat),
                          xmin = min(temp$lon) - 0.5, xmax = max(temp$lon) + 0.5,
                          ymin = min(temp$lat) - 0.5, ymax = max(temp$lat) + 0.5,
                          crs = "EPSG:4326")
  gebco <- terra::rast(paths[["gebco"]], subds = GEBCO_NC_VARIABLE)
  if (terra::nlyr(gebco) != 1L || !isTRUE(terra::is.lonlat(gebco)))
    stop("GEBCO.nc must contain a single geographic elevation raster.")
  atlantic <- terra::vect(paths[["atlantic"]])
  if (!nrow(atlantic) || !nzchar(terra::crs(atlantic)))
    stop("Atlantic polygon is missing or has no CRS.")
  atlantic <- terra::project(atlantic, terra::crs(gebco))
  cropped <- terra::crop(gebco, atlantic, mask = TRUE,
                         filename = file.path(work_dir, "gebco_atlantic.tif"))
  deep <- terra::ifel(cropped <= -500, cropped, NA,
                      filename = file.path(work_dir, "gebco_deep.tif"))
  to_woa <- function(x) terra::project(x, template, method = "average")
  bottom_raster <- to_woa(deep)
  bottom <- -terra::values(bottom_raster, mat = FALSE)
  cells <- which(is.finite(bottom) & bottom >= 500)
  if (!length(cells)) stop("No qualifying GEBCO cells in the Atlantic polygon.")
  xy <- terra::xyFromCell(template, cells)
  ix <- match(round(xy[, 1], 6), round(temp$lon, 6))
  iy <- match(round(xy[, 2], 6), round(temp$lat, 6))
  stopifnot(!anyNA(ix), !anyNA(iy))

  # WOA temperature and oxygen may be valid at different standard depths.
  extract_bottom <- function(woa) {
    result <- lapply(seq_along(cells), function(i) {
      profile <- woa$values[ix[i], iy[i], ]
      valid <- which(is.finite(profile) & woa$depth <= bottom[cells[i]])
      if (!length(valid)) return(c(value = NA_real_, depth = NA_real_))
      j <- valid[which.max(woa$depth[valid])]
      c(value = profile[j], depth = woa$depth[j])
    })
    do.call(rbind, result)
  }
  temperature <- extract_bottom(temp)
  oxygen <- extract_bottom(oxy)

  # Terrain derivatives follow the uploaded 0.05° workflow.
  fact <- pmax(1L, round(0.05 / terra::res(deep)))
  coarse <- if (any(fact > 1L)) {
    terra::aggregate(deep, fact = fact, fun = "mean", na.rm = TRUE,
                     filename = file.path(work_dir, "gebco_coarse.tif"))
  } else deep
  slope <- terra::terrain(coarse, v = "slope", unit = "degrees", neighbors = 8)
  w <- matrix(1, 3, 3)
  local_max <- terra::focal(coarse, w = w, fun = "max", na.rm = TRUE, na.policy = "omit")
  local_min <- terra::focal(coarse, w = w, fun = "min", na.rm = TRUE, na.policy = "omit")
  relief <- terra::mask(local_max - local_min, coarse)

  # Use the supplied benthic POC flux on its original linear scale.
  if (terra::nlyr(poc) != 1L || !nzchar(terra::crs(poc)))
    stop("POC_flux.tif must contain one georeferenced raster layer.")
  grid_values <- function(r) terra::values(to_woa(r), mat = FALSE)[cells]
  env <- data.frame(
    cell_id = cells, longitude = xy[, 1], latitude = xy[, 2],
    gebco_mean_bottom_depth_m = bottom[cells],
    temperature_C = temperature[, "value"],
    temperature_woa_depth_m = temperature[, "depth"],
    temperature_bottom_gap_m = bottom[cells] - temperature[, "depth"],
    oxygen_umol_kg = oxygen[, "value"],
    oxygen_woa_depth_m = oxygen[, "depth"],
    oxygen_bottom_gap_m = bottom[cells] - oxygen[, "depth"],
    poc_flux = grid_values(poc),
    slope_mean_deg = grid_values(slope),
    local_relief_mean_m = grid_values(relief)
  )
  predictors <- c("gebco_mean_bottom_depth_m", "temperature_C", "oxygen_umol_kg",
                  "poc_flux", "slope_mean_deg", "local_relief_mean_m")
  valid <- is.finite(as.matrix(env[predictors]))
  valid[, "poc_flux"] <- valid[, "poc_flux"] & env$poc_flux > 0
  valid[, "slope_mean_deg"] <- valid[, "slope_mean_deg"] & env$slope_mean_deg >= 0
  valid[, "local_relief_mean_m"] <- valid[, "local_relief_mean_m"] & env$local_relief_mean_m >= 0
  retained <- rowSums(valid) == length(predictors)
  write.csv(data.frame(stage = c("GEBCO cells", paste0("valid: ", predictors), "complete cells"),
                       n_cells = c(nrow(env), colSums(valid), sum(retained))),
            file.path(result_dir, "environment_grid_QC.csv"), row.names = FALSE)
  if (!any(retained))
    stop("No complete environmental cells. See environment_grid_QC.csv.")
  env <- env[retained, , drop = FALSE]
  output <- file.path(result_dir, "RQ3_RQ4_environment_1deg.csv")
  write.csv(env, output, row.names = FALSE)
  message("Umweltgitter geschrieben: ", output, " (", nrow(env), " cells).")
  env
}

GEBCO_NC_VARIABLE <- "elevation"
prepared_env <- file.path(data_dir, "RQ3_RQ4_environment_1deg.csv")
env <- if (file.exists(prepared_env)) {
  read.csv(prepared_env, check.names = FALSE)
} else {
  build_environment()
}

# ------------------------------------------------------------------------------
# Correction v2: distance criterion for WOA values (temperature, oxygen)
# ------------------------------------------------------------------------------
# Temperature and oxygen come from the deepest valid WOA level <= mean
# seafloor depth. In marginal cells with a shallow WOA water column this level was partly
# >1,600 m above the seafloor (surface/thermocline water instead of bottom water).
# Cells whose level is further than MAX_BOTTOM_GAP_M from the seafloor
# are excluded. Sensitivity without changing the script, e.g.:
#   MAX_BOTTOM_GAP_M=1000 Rscript SKRIPT.R data results/RUN_gap1000
MAX_BOTTOM_GAP_M <- suppressWarnings(as.numeric(Sys.getenv("MAX_BOTTOM_GAP_M", "500")))
if (!is.finite(MAX_BOTTOM_GAP_M) && !identical(Sys.getenv("MAX_BOTTOM_GAP_M"), "Inf"))
  stop("MAX_BOTTOM_GAP_M must be a number >= 0 (metres) or Inf.")
check_columns(env, c("temperature_bottom_gap_m", "oxygen_bottom_gap_m"),
              "Environmental grid (distance WOA level to seafloor)")
gap_thresholds <- c(250, 500, 1000, 2000, Inf)
write.csv(data.frame(max_gap_m = gap_thresholds,
                     n_cells_retained = vapply(gap_thresholds, function(g)
                       sum(env$temperature_bottom_gap_m <= g & env$oxygen_bottom_gap_m <= g),
                       integer(1)),
                     n_cells_before = nrow(env)),
          file.path(result_dir, "environment_gap_filter_QC.csv"), row.names = FALSE)
env_before_gap_filter <- env
env <- env[env$temperature_bottom_gap_m <= MAX_BOTTOM_GAP_M &
           env$oxygen_bottom_gap_m <= MAX_BOTTOM_GAP_M, , drop = FALSE]
if (nrow(env) < 100L) stop("Fewer than 100 environmental cells remain after the distance filter.")
message(sprintf("Distance filter (<= %g m): %d of %d environmental cells kept.",
                MAX_BOTTOM_GAP_M, nrow(env), nrow(env_before_gap_filter)))
write.csv(env, file.path(result_dir, "RQ3_RQ4_environment_1deg_gapfiltered.csv"), row.names = FALSE)

# Community grid and selection by the same rules as in RQ2.
safe_median <- function(x) if (all(is.na(x))) NA_real_ else median(x, na.rm = TRUE)
GRID_SIZE_KM <- 100
GRID_SIZE_M  <- GRID_SIZE_KM * 1000
EQUAL_AREA_CRS <- 6933   # WGS 84 / NSIDC EASE-Grid 2.0 Global

# A grid cell can cross an SBA boundary. Assign it only if at least this fraction
# of its area belongs to one dominant SBA. Lower values retain more boundary cells.
MIN_SBA_AREA_FRACTION <- 0.80

# Minimum information required for a grid cell to enter community analyses.
# These are deliberately modest defaults and should be reported / sensitivity-tested.
MIN_LOCATIONS_PER_CELL <- 3
MIN_SPECIES_PER_CELL   <- 2

# Species occurring in only one retained grid cell contribute little to multivariate
# comparisons and make the matrix extremely large. Keep taxa occurring in >= 2 cells.
MIN_CELLS_PER_SPECIES <- 2

# Distance matrices scale approximately with n_cells^2. If more cells survive the
# filters, a reproducible stratified subsample is used for NMDS/PERMANOVA only.
MAX_CELLS_FOR_COMMUNITY_TESTS <- 2500
RANDOM_SEED <- 2026

sf::sf_use_s2(TRUE)
sba <- st_read(input("AtlanticSeabedAreas_WGS84.shp"), quiet = TRUE) %>%
  st_make_valid()

required_sba_columns <- c("DN", "Name")

missing_sba_columns <- setdiff(required_sba_columns, names(sba))
if (length(missing_sba_columns) > 0) {
  stop(
    "The SBA shapefile is missing required columns: ",
    paste(missing_sba_columns, collapse = ", ")
  )
}

if (is.na(st_crs(sba))) {
  stop("The SBA shapefile has no CRS. Assign the correct CRS before continuing.")
}

sba <- st_transform(sba, 4326) %>%
  mutate(
    SBA = factor(Name, levels = paste("SBA", as.roman(1:9)))
  )

benthos <- data.table::fread(
  input("atlantic_benthos.csv"), encoding = "UTF-8", dec = "auto", data.table = FALSE,
  check.names = FALSE
)

cat(sprintf("Benthos rows read: %d\n", nrow(benthos)))
cat(sprintf("Benthos columns:   %d\n", ncol(benthos)))

required_benthos_columns <- c(
  "aphiaID_accepted", "taxonRank", "species", "genus", "family", "phylum",
  "decimalLongitude", "decimalLatitude", "depth", "source"
)

missing_benthos_columns <- setdiff(required_benthos_columns, names(benthos))
if (length(missing_benthos_columns) > 0) {
  stop(
    "The benthos dataset is missing required columns: ",
    paste(missing_benthos_columns, collapse = ", ")
  )
}

# Internal record identifier based on row order. Source identifiers are kept as supplied.
benthos <- benthos %>%
  mutate(
    record_id = row_number(),
    depth_m = suppressWarnings(as.numeric(depth)),
    comparison_AphiaID = suppressWarnings(as.numeric(aphiaID_accepted)),
    is_accepted_species = accepted_species(taxonRank, comparison_AphiaID)
  )

# ------------------------------------------------------------------------------
# 1C. Validate coordinates
# ------------------------------------------------------------------------------

n_before_coordinates <- nrow(benthos)

invalid_coordinates <- benthos %>%
  filter(
    is.na(decimalLatitude) |
      is.na(decimalLongitude) |
      decimalLatitude < -90 |
      decimalLatitude > 90 |
      decimalLongitude < -180 |
      decimalLongitude > 180
  )


benthos <- benthos %>%
  filter(
    !is.na(decimalLatitude),
    !is.na(decimalLongitude),
    between(decimalLatitude, -90, 90),
    between(decimalLongitude, -180, 180)
  )

cat(sprintf(
  "Rows retained after coordinate validation: %d of %d\n",
  nrow(benthos), n_before_coordinates
))

n_zero_zero <- benthos %>%
  filter(decimalLatitude == 0, decimalLongitude == 0) %>%
  nrow()

cat(sprintf("Records at coordinate 0,0: %d\n", n_zero_zero))
if (n_zero_zero > 0) {
  warning("Records at coordinate 0,0 detected. Inspect before final thesis analysis.")
}

# Stable spatial location identifier. This deliberately follows the logic of the
# existing EBSA workflow and treats an exact coordinate pair as one location.
benthos <- benthos %>%
  mutate(
    location_key = paste(
      sprintf("%.6f", decimalLongitude),
      sprintf("%.6f", decimalLatitude),
      sep = "_"
    )
  )

# Species-level subset used for richness and community analyses.
# Records identified only to genus/family/etc. remain useful for general coverage,
# but are excluded from species-level biodiversity metrics.
benthos_species <- benthos %>%
  filter(
    is_accepted_species
  ) %>%
  mutate(
    taxon_id = paste0("Aphia_", as.integer(comparison_AphiaID))
  )

cat(sprintf(
  "Species-level records available: %d of %d valid-coordinate records (%.1f%%)\n",
  nrow(benthos_species), nrow(benthos),
  100 * nrow(benthos_species) / nrow(benthos)
))

benthos_sf <- benthos %>%
  as.data.frame() %>%
  st_as_sf(
    coords = c("decimalLongitude", "decimalLatitude"),
    crs = 4326,
    remove = FALSE
  )

sba_equal <- st_transform(sba, EQUAL_AREA_CRS)
benthos_equal <- st_transform(benthos_sf, EQUAL_AREA_CRS)

# Create grid over the SBA bounding box.
grid <- st_make_grid(
  sba_equal,
  cellsize = GRID_SIZE_M,
  square = TRUE,
  what = "polygons"
) %>%
  st_sf(geometry = .) %>%
  mutate(grid_id = sprintf("G%05d", row_number()))

# Keep grid cells intersecting at least one SBA.
grid <- grid[lengths(st_intersects(grid, st_union(sba_equal))) > 0, ]

cat(sprintf("Grid cells intersecting Atlantic SBA extent: %d\n", nrow(grid)))

# ------------------------------------------------------------------------------
# 4A. Assign each grid cell to dominant SBA by area overlap
# ------------------------------------------------------------------------------

cat("Assigning each grid cell to the dominant SBA by area...\n")

# st_intersection is performed in equal-area CRS, so overlap areas are meaningful.
grid_sba_intersection <- suppressWarnings(
  st_intersection(
    grid %>% select(grid_id),
    sba_equal %>% select(DN, SBA)
  )
) %>%
  mutate(overlap_area_m2 = as.numeric(st_area(.))) %>%
  st_drop_geometry()

grid_area_lookup <- grid %>%
  mutate(grid_area_m2 = as.numeric(st_area(.))) %>%
  st_drop_geometry() %>%
  select(grid_id, grid_area_m2)

grid_sba_dominant <- grid_sba_intersection %>%
  left_join(grid_area_lookup, by = "grid_id") %>%
  group_by(grid_id) %>%
  arrange(DN, .by_group = TRUE) %>%
  slice_max(overlap_area_m2, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(
    dominant_fraction = overlap_area_m2 / grid_area_m2,
    boundary_cell = dominant_fraction < MIN_SBA_AREA_FRACTION
  )


# Add dominant SBA to grid geometry.
grid <- grid %>%
  left_join(
    grid_sba_dominant %>% select(grid_id, DN, SBA, dominant_fraction, boundary_cell),
    by = "grid_id"
  )

# ------------------------------------------------------------------------------
# 4B. Assign benthos records to grid cells
# ------------------------------------------------------------------------------

cat("Assigning benthos records to 100-km grid cells...\n")

# Use st_intersects rather than st_within to avoid losing points exactly on cell edges.
# If a point touches >1 cell boundary, keep the first deterministic grid ID.
point_grid_join <- st_join(
  benthos_equal,
  grid %>% select(grid_id),
  join = st_intersects,
  left = FALSE
) %>%
  st_drop_geometry() %>%
  arrange(record_id, grid_id) %>%
  distinct(record_id, .keep_all = TRUE)

# Attach the dominant SBA classification to each grid cell.
point_grid_join <- point_grid_join %>%
  select(-any_of(c("DN", "SBA", "area_km_2", "Descript"))) %>%
  left_join(
    grid_sba_dominant %>%
      select(grid_id, DN_grid = DN, SBA_grid = SBA, dominant_fraction, boundary_cell),
    by = "grid_id"
  )

# Species-level grid records.
grid_species_records <- point_grid_join %>%
  filter(
    is_accepted_species,
    !is.na(SBA_grid),
    !boundary_cell,
    dominant_fraction >= MIN_SBA_AREA_FRACTION
  ) %>%
  mutate(
    taxon_id = paste0("Aphia_", as.integer(comparison_AphiaID)),
    SBA_grid = factor(SBA_grid, levels = levels(sba$SBA))
  )

# Summary per grid cell.
grid_cell_summary <- grid_species_records %>%
  group_by(grid_id, DN_grid, SBA_grid, dominant_fraction) %>%
  summarise(
    n_records = n_distinct(record_id),
    n_locations = n_distinct(location_key),
    n_species = n_distinct(taxon_id),
    n_genera = n_distinct(genus[!is.na(genus) & genus != ""]),
    n_families = n_distinct(family[!is.na(family) & family != ""]),
    n_phyla = n_distinct(phylum[!is.na(phylum) & phylum != ""]),
    depth_median = safe_median(depth_m),
    .groups = "drop"
  ) %>%
  mutate(
    retain_for_community =
      n_locations >= MIN_LOCATIONS_PER_CELL &
      n_species >= MIN_SPECIES_PER_CELL
  )


cat(sprintf("Sampled non-boundary grid cells: %d\n", nrow(grid_cell_summary)))
cat(sprintf(
  "Grid cells retained for community analysis: %d\n",
  sum(grid_cell_summary$retain_for_community)
))

retained_cells <- grid_cell_summary %>%
  filter(retain_for_community) %>%
  select(grid_id, SBA_grid, n_records, n_locations, n_species)

community_long <- grid_species_records %>%
  semi_join(retained_cells, by = "grid_id") %>%
  distinct(grid_id, taxon_id) %>%
  group_by(taxon_id) %>%
  mutate(n_cells_taxon = n_distinct(grid_id)) %>%
  ungroup() %>%
  filter(n_cells_taxon >= MIN_CELLS_PER_SPECIES) %>%
  select(grid_id, taxon_id)

# Cell thresholds are checked before the taxon filter. Empty cells are dropped afterwards.
cell_levels <- sort(unique(community_long$grid_id))
taxon_levels <- sort(unique(community_long$taxon_id))

cat(sprintf("Community matrix cells:   %d\n", length(cell_levels)))
cat(sprintf("Community matrix species: %d\n", length(taxon_levels)))
cat(sprintf(
  "Potential dense matrix elements: %s\n",
  format(as.numeric(length(cell_levels)) * length(taxon_levels), big.mark = ",")
))

if (length(cell_levels) < 4 || length(taxon_levels) < 2) {
  stop("Too few retained cells/species for community composition analysis.")
}

community_metadata <- retained_cells %>%
  filter(grid_id %in% cell_levels) %>%
  distinct(grid_id, .keep_all = TRUE) %>%
  arrange(match(grid_id, cell_levels))

if (nrow(community_metadata) > MAX_CELLS_FOR_COMMUNITY_TESTS) {
  set.seed(RANDOM_SEED)

  cat(sprintf(
    "More than %d grid cells retained. Stratified subsampling for NMDS/PERMANOVA.\n",
    MAX_CELLS_FOR_COMMUNITY_TESTS
  ))

  # Allocate target cells proportionally by SBA, with at least 2 per represented SBA.
  allocation <- community_metadata %>%
    count(SBA_grid, name = "n_available") %>%
    mutate(
      prop = n_available / sum(n_available),
      n_target = pmax(2, floor(prop * MAX_CELLS_FOR_COMMUNITY_TESTS)),
      n_target = pmin(n_target, n_available)
    )

  # Correct potential rounding excess/shortfall iteratively.
  while (sum(allocation$n_target) > MAX_CELLS_FOR_COMMUNITY_TESTS) {
    i <- which.max(allocation$n_target)
    if (allocation$n_target[i] > 2) allocation$n_target[i] <- allocation$n_target[i] - 1
    else break
  }

  while (sum(allocation$n_target) < MAX_CELLS_FOR_COMMUNITY_TESTS &&
         any(allocation$n_target < allocation$n_available)) {
    candidates <- which(allocation$n_target < allocation$n_available)
    i <- candidates[which.max(allocation$n_available[candidates] - allocation$n_target[candidates])]
    allocation$n_target[i] <- allocation$n_target[i] + 1
  }

  selected_cells <- community_metadata %>%
    left_join(allocation %>% select(SBA_grid, n_target), by = "SBA_grid") %>%
    group_by(SBA_grid) %>%
    group_modify(~ slice_sample(.x, n = first(.x$n_target))) %>%
    ungroup()

  selected_ids <- selected_cells$grid_id
} else {
  selected_ids <- community_metadata$grid_id
}


# Selected cells and binary detections are shared by all downstream models.
meta <- community_metadata[match(selected_ids, community_metadata$grid_id), ]
comm <- community_long[community_long$grid_id %in% selected_ids, ]
comm$presence <- 1L
grid <- grid[match(selected_ids, grid$grid_id), ]
stopifnot(identical(as.character(grid$grid_id), as.character(meta$grid_id)))

fields <- c("longitude", "latitude", "gebco_mean_bottom_depth_m", "temperature_C",
            "oxygen_umol_kg", "poc_flux", "slope_mean_deg", "local_relief_mean_m")
check_columns(env, fields, "Umweltgitter")
stopifnot(nrow(env) > 10L, all(vapply(env[fields], is.numeric, logical(1))),
          all(is.finite(as.matrix(env[fields]))), all(env$poc_flux > 0),
          all(env$slope_mean_deg >= 0), all(abs(env$longitude) <= 179.5),
          all(abs(env$latitude) <= 89.5),
          !anyDuplicated(env[c("longitude", "latitude")]))
env$log10_poc_flux <- log10(env$poc_flux)
env$log1p_slope <- log1p(env$slope_mean_deg)
vars <- c("gebco_mean_bottom_depth_m", "temperature_C", "oxygen_umol_kg",
          "log10_poc_flux", "log1p_slope", "local_relief_mean_m")

outdir <- result_dir
ids <- selected_ids
center <- sf::st_coordinates(sf::st_transform(sf::st_centroid(sf::st_geometry(grid)), 4326))
coords <- data.frame(grid_id = grid$grid_id, longitude = center[, 1], latitude = center[, 2])

# Construct 1-degree geographic polygons, then intersect in equal-area EPSG:6933.
make_cell <- function(lon,lat) sf::st_polygon(list(matrix(c(lon-.5,lat-.5,lon+.5,lat-.5,lon+.5,lat+.5,lon-.5,lat+.5,lon-.5,lat-.5),ncol=2,byrow=TRUE)))
poly <- sf::st_sfc(lapply(seq_len(nrow(env)),function(i) make_cell(env$longitude[i],env$latitude[i])),crs=4326)
env_sf <- sf::st_transform(sf::st_sf(env_index=seq_len(nrow(env)),geometry=poly),6933)
cat('Computing area-weighted environment overlay...\n')
overlap <- suppressWarnings(sf::st_intersection(grid['grid_id'],env_sf['env_index']))
overlap <- overlap[as.numeric(sf::st_area(overlap)) > 0, ]
if(!nrow(overlap)) stop('No spatial intersections.')
overlap$area_m2 <- as.numeric(sf::st_area(overlap))
w <- sf::st_drop_geometry(overlap)[,c('grid_id','env_index','area_m2')]
# Avoid repeated polygon geometries in aggregation; weighted means over available environment only.
weighted <- lapply(split(w,w$grid_id),function(z) {
  idx <- z$env_index; a <- z$area_m2
  values <- vapply(vars,function(v) weighted.mean(env[[v]][idx],w=a),numeric(1))
  c(covered_area_m2=sum(a),values)
})
weighted <- data.frame(grid_id=names(weighted),do.call(rbind,weighted),row.names=NULL,check.names=FALSE)
weighted$coverage_fraction <- pmin(1,weighted$covered_area_m2 / 1e10)
analysis <- data.frame(grid_id=ids) |>
  dplyr::left_join(meta,by='grid_id') |>
  dplyr::left_join(coords,by='grid_id') |>
  dplyr::left_join(weighted,by='grid_id')
analysis$log_effort <- log1p(as.numeric(analysis$n_records))
analysis$n_species <- as.numeric(analysis$n_species)
analysis$n_locations <- as.numeric(analysis$n_locations)
write.csv(analysis,file.path(outdir,'01_RQ3_grid_environment_metadata.csv'),row.names=FALSE)
cat('\n--- ENVIRONMENT MATCHING QC ---\n')
cat('Selected community cells:',length(ids),'\n')
cat('With environmental overlap:',sum(!is.na(analysis$coverage_fraction)),'\n')
print(summary(analysis$coverage_fraction))

# Build presence/absence matrix for community composition.
comm <- comm[comm$grid_id %in% ids & !is.na(comm$taxon_id),,drop=FALSE]
comm$presence <- suppressWarnings(as.numeric(comm$presence))
comm <- unique(comm[is.finite(comm$presence) & comm$presence>0,c('grid_id','taxon_id')])
wide <- tidyr::pivot_wider(dplyr::mutate(comm,presence=1L),names_from=taxon_id,values_from=presence,values_fill=0L)
wide <- as.data.frame(wide); rownames(wide) <- wide$grid_id; wide$grid_id <- NULL
community <- as.matrix(wide); storage.mode(community) <- 'numeric'


# ---- Helper functions (v2): great-circle distance and Moran's I with permutation test ----
haversine_km <- function(lon, lat) {
  rad <- pi / 180
  lon1 <- lon * rad; lat1 <- lat * rad
  dlat <- outer(lat1, lat1, "-"); dlon <- outer(lon1, lon1, "-")
  a <- sin(dlat / 2)^2 + outer(cos(lat1), cos(lat1), "*") * sin(dlon / 2)^2
  a[a > 1] <- 1  # pmin() would lose the matrix dimensions
  2 * 6371 * asin(sqrt(a))
}
# Inverse-Distanz-Gewichte, zeilenstandardisiert; zweiseitiger Permutationstest.
moran_perm <- function(x, lon, lat, nperm = 999L) {
  n <- length(x)
  D <- haversine_km(lon, lat)
  W <- 1 / D
  W[!is.finite(W)] <- 0
  diag(W) <- 0
  W <- W / rowSums(W)
  z <- x - mean(x)
  stat <- function(v) sum(W * outer(v, v)) / sum(v^2)
  I <- stat(z)
  perm <- vapply(seq_len(nperm), function(i) stat(sample(z)), numeric(1))
  p <- (1 + sum(abs(perm - mean(perm)) >= abs(I - mean(perm)))) / (nperm + 1)
  c(I = I, expected = -1 / (n - 1), p = p)
}

run_rq3 <- function(tag,min_coverage=0) {
  dat <- analysis[!is.na(analysis$coverage_fraction) & analysis$coverage_fraction>=min_coverage &
                    stats::complete.cases(analysis[,c(vars,'n_records','n_species','latitude')]) &
                    analysis$n_records>0 & analysis$grid_id %in% rownames(community),,drop=FALSE]
  dat <- dat[!duplicated(dat$grid_id),,drop=FALSE]
  if (nrow(dat) < 60L) {
    if (tag == "all_matched") stop("Fewer than 60 environmental cells with community data.")
    warning(tag, ": fewer than 60 environmental cells.", call. = FALSE)
    return(NULL)
  }
  m <- community[dat$grid_id,,drop=FALSE]
  m <- m[,colSums(m)>0,drop=FALSE]
  if(any(rowSums(m)==0)) stop('Empty community cells in ',tag)
  # Standardize environmental gradients on the actual analyzed subset.
  scaled <- scale(dat[,vars,drop=FALSE]); colnames(scaled) <- paste0('z_',seq_along(vars))
  if (any(!is.finite(scaled))) stop(tag, ': environmental predictor without variance.')
  dat <- cbind(dat,as.data.frame(scaled))
  zvars <- colnames(scaled)
  # Collinearity diagnostics on the predictor set.
  predictor_cor <- cor(dat[,vars,drop=FALSE])
  write.csv(predictor_cor,file.path(outdir,paste0(tag,'_02_predictor_correlations.csv')))
  X <- as.matrix(dat[,zvars,drop=FALSE]); vif <- vapply(seq_len(ncol(X)),function(j) {
    fit <- lm(X[,j] ~ X[,-j,drop=FALSE]); 1/(1-summary(fit)$r.squared)
  },numeric(1))
  vif_table <- data.frame(predictor=vars,VIF=vif)
  write.csv(vif_table,file.path(outdir,paste0(tag,'_03_predictor_VIF.csv')),row.names=FALSE)
  if(any(vif>5)) warning(tag,': VIF > 5. Interpret individual terms cautiously.')
  # Diversity: negative-binomial regression with sampling effort as a covariate.
  # Use n_species from RQ2 grid metadata; never treat raw richness as effort-standardized.
  form <- reformulate(c('log_effort',zvars),response='n_species')
  nb <- tryCatch(MASS::glm.nb(form,data=dat,control=glm.control(maxit=100)),error=function(e)e)
  if(inherits(nb,'error')) {
    warning(tag,': NB failed: ',conditionMessage(nb)); nb_table <- NULL
  } else {
    sm <- coef(summary(nb))
    nb_table <- data.frame(term=rownames(sm),estimate=sm[,1],SE=sm[,2],z=sm[,3],p=sm[,4],IRR=exp(sm[,1]),row.names=NULL)
    nb_table$predictor <- ifelse(nb_table$term %in% zvars,vars[match(nb_table$term,zvars)],nb_table$term)
    write.csv(nb_table,file.path(outdir,paste0(tag,'_04_negative_binomial_coefficients.csv')),row.names=FALSE)
    capture.output(summary(nb),file=file.path(outdir,paste0(tag,'_04_negative_binomial_model.txt')))
    write.csv(data.frame(grid_id=dat$grid_id,observed=dat$n_species,predicted=predict(nb,type='response'),pearson_residual=residuals(nb,type='pearson')),file.path(outdir,paste0(tag,'_04_NB_predictions.csv')),row.names=FALSE)
  }
  # v2: spatial autocorrelation of the NB residuals (Moran's I, permutation test).
  moran_nb <- if (inherits(nb, 'error')) c(I = NA_real_, expected = NA_real_, p = NA_real_) else {
    set.seed(2029)
    moran_perm(residuals(nb, type = 'pearson'), dat$longitude, dat$latitude)
  }
  # Community: partial distance-based RDA, conditioning on effort.
  # Binary Bray-Curtis equals Sørensen dissimilarity.
  d <- vegan::vegdist(m,method='bray',binary=TRUE)
  formula_dbrda <- as.formula(paste('d ~',paste(zvars,collapse=' + '),'+ Condition(log_effort)'))
  ord <- vegan::dbrda(formula_dbrda,data=dat,add='lingoes')
  set.seed(2026)
  overall <- vegan::anova.cca(ord,permutations=999)
  set.seed(2027)
  marginal <- vegan::anova.cca(ord,by='margin',permutations=999)
  marginal_df <- data.frame(term=rownames(as.data.frame(marginal)),as.data.frame(marginal),check.names=FALSE)
  marginal_df$predictor <- ifelse(marginal_df$term %in% zvars,vars[match(marginal_df$term,zvars)],marginal_df$term)
  write.csv(marginal_df,file.path(outdir,paste0(tag,'_05_dbRDA_marginal.csv')),row.names=FALSE)
  capture.output(overall,marginal,vegan::RsquareAdj(ord),file=file.path(outdir,paste0(tag,'_05_dbRDA_results.txt')))
  # Latitude-restricted permutation sensitivity, with lat bands defined by cell centroids.
  dat$lat_band <- floor((dat$latitude+90)/15)
  mixed <- tapply(dat$grid_id,dat$lat_band,length)
  if(length(mixed)>1) {
    ctrl <- permute::how(nperm=999,blocks=factor(dat$lat_band))
    set.seed(2028)
    restricted <- vegan::anova.cca(ord,permutations=ctrl)
    set.seed(2028)
    restricted_marginal <- vegan::anova.cca(ord, by = "margin", permutations = ctrl)
    write.csv(as.data.frame(restricted_marginal),
              file.path(outdir, paste0(tag, "_06_dbRDA_latitude_restricted_marginal.csv")))
    capture.output(restricted,file=file.path(outdir,paste0(tag,'_06_dbRDA_latitude_restricted.txt')))
    p_restricted <- as.numeric(restricted$`Pr(>F)`[1])
  } else p_restricted <- NA_real_
  # dbRDA biplot: environmental arrows and sample scores.
  sites <- tryCatch(vegan::scores(ord,display='sites',choices=1:2,scaling=2),error=function(e)NULL)
  if(!is.null(sites) && ncol(sites)>=2) {
    plotdata <- data.frame(dbRDA1=sites[,1],dbRDA2=sites[,2],log_effort=dat$log_effort)
    p <- ggplot(plotdata,aes(dbRDA1,dbRDA2))+geom_point(aes(color=log_effort),alpha=.55,size=1.3)+theme_minimal()+labs(title=paste('RQ3 dbRDA:',tag),color='log(1 + records)')
    ggsave(file.path(outdir,paste0(tag,'_07_dbRDA_sites.png')),p,width=8,height=6,dpi=220)
  }
  write.csv(dat,file.path(outdir,paste0(tag,'_01_analysis_cells.csv')),row.names=FALSE)
  r2 <- vegan::RsquareAdj(ord)
  data.frame(analysis=tag,n_cells=nrow(dat),n_taxa=ncol(m),median_coverage=median(dat$coverage_fraction),
             NB_theta=if(inherits(nb,'error')) NA_real_ else nb$theta,
             NB_resid_Moran_I=unname(moran_nb['I']),NB_resid_Moran_p=unname(moran_nb['p']),
             dbRDA_R2=unname(r2$r.squared),dbRDA_adjusted_R2=unname(r2$adj.r.squared),
             dbRDA_F=as.numeric(overall$F[1]),dbRDA_p=as.numeric(overall$`Pr(>F)`[1]),
             dbRDA_p_latitude_restricted=p_restricted)
}

results <- dplyr::bind_rows(run_rq3('all_matched',0),run_rq3('coverage50',.5),run_rq3('coverage70',.7))
write.csv(results,file.path(outdir,'00_RQ3_ANALYSIS_SUMMARY.csv'),row.names=FALSE)
cat('\n=== RQ3 ANALYSIS SUMMARY ===\n');print(results,row.names=FALSE)

# Model diagnostics on the same main dataset: full, without relief or without slope.
out <- file.path(outdir, "model_comparison")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dat0 <- read.csv(file.path(outdir, "all_matched_01_analysis_cells.csv"))
# Reuse the binary matrix already constructed for the main and sensitivity runs.
m <- community
vars <- c('gebco_mean_bottom_depth_m','temperature_C','oxygen_umol_kg','log10_poc_flux','log1p_slope','local_relief_mean_m')
needed <- c('grid_id','n_species','n_records','latitude',vars)
if(!all(needed %in% names(dat0))) stop('Missing metadata columns: ',paste(setdiff(needed,names(dat0)),collapse=', '))
dat0 <- dat0[stats::complete.cases(dat0[,needed]) & dat0$n_records>0 & dat0$grid_id %in% rownames(m),,drop=FALSE]
dat0 <- dat0[!duplicated(dat0$grid_id),,drop=FALSE]
m <- m[dat0$grid_id,,drop=FALSE]
if(any(rowSums(m)==0)) stop('Empty community cells')
m <- m[,colSums(m)>0,drop=FALSE]
dat0$log_effort <- log1p(dat0$n_records)
# Standardize once on common analysis set so model coefficients are comparable.
zs <- paste0('z',seq_along(vars))
scaled <- as.data.frame(scale(dat0[,vars,drop=FALSE])); names(scaled) <- zs
dat <- cbind(dat0,scaled)
map <- stats::setNames(zs,vars)
model_vars <- list(
  full_slope_relief=vars,
  slope_only=setdiff(vars,'local_relief_mean_m'),
  relief_only=setdiff(vars,'log1p_slope')
)
# A fixed common dissimilarity matrix for comparable dbRDA results.
d <- vegan::vegdist(m,method='bray',binary=TRUE)
lat_band <- factor(floor((dat$latitude+90)/15))
ctrl <- permute::how(nperm=999,blocks=lat_band)

calc_vif <- function(zcols) {
  X <- as.matrix(dat[,zcols,drop=FALSE])
  vapply(seq_len(ncol(X)),function(j) {
    if(ncol(X)==1) return(1)
    fit <- stats::lm(X[,j] ~ X[,-j,drop=FALSE])
    1/(1-summary(fit)$r.squared)
  },numeric(1))
}

model_summary <- list(); all_coefs <- list(); all_vifs <- list(); all_marginal <- list(); all_diagnostics <- list()
for(i in seq_along(model_vars)) {
  name <- names(model_vars)[i]
  predictors <- model_vars[[i]]
  zcols <- unname(map[predictors])
  cat('\n=== ',name,' ===\n',sep='')
  vif <- calc_vif(zcols)
  all_vifs[[name]] <- data.frame(model=name,predictor=predictors,VIF=vif)
  # Richness model: log_effort as covariate, not offset (effort elasticity estimated).
  f_nb <- stats::reformulate(c('log_effort',zcols),response='n_species')
  nb <- MASS::glm.nb(f_nb,data=dat,control=stats::glm.control(maxit=150))
  cf <- as.data.frame(coef(summary(nb)))
  names(cf) <- c('estimate','SE','z','p')
  cf$term <- rownames(cf);rownames(cf) <- NULL
  cf$predictor <- ifelse(cf$term %in% zs,vars[match(cf$term,zs)],cf$term)
  cf$IRR <- exp(cf$estimate)
  cf$model <- name
  all_coefs[[name]] <- cf[,c('model','predictor','term','estimate','SE','z','p','IRR')]
  mu <- as.numeric(stats::predict(nb,type='response'))
  pearson <- as.numeric(stats::residuals(nb,type='pearson'))
  dispersion <- sum(pearson^2)/stats::df.residual(nb)
  # Diagnostic residual plots; base R, no optional packages needed.
  png(file.path(out,paste0(name,'_NB_diagnostics.png')),width=1300,height=550,res=130)
  par(mfrow=c(1,2),mar=c(4,4,3,1))
  plot(mu,pearson,pch=16,cex=.5,col=rgb(0,0,0,.3),xlab='Fitted species richness',ylab='Pearson residual',main=paste(name,'residuals'))
  abline(h=0,lty=2,col='red')
  qqnorm(pearson,pch=16,cex=.5,main='Pearson residual Q-Q (diagnostic only)');qqline(pearson,col='red')
  dev.off()
  all_diagnostics[[name]] <- data.frame(model=name,grid_id=dat$grid_id,observed=dat$n_species,fitted=mu,pearson_residual=pearson)
  # dbRDA with effort conditioned out; Lingoes correction as in original RQ3.
  f_ord <- stats::as.formula(paste('d ~',paste(zcols,collapse=' + '),'+ Condition(log_effort)'))
  ord <- vegan::dbrda(f_ord,data=dat,add='lingoes')
  set.seed(2026)
  overall <- vegan::anova.cca(ord,permutations=999)
  set.seed(2026)
  spatial <- if (nlevels(lat_band) > 1L) vegan::anova.cca(ord,permutations=ctrl) else overall[NA_integer_, ]
  set.seed(2026)
  marginal <- vegan::anova.cca(ord,by='margin',permutations=999)
  marg <- as.data.frame(marginal)
  marg$term <- rownames(marg)
  marg$predictor <- ifelse(marg$term %in% zs,vars[match(marg$term,zs)],marg$term)
  marg$model <- name
  all_marginal[[name]] <- marg
  r2 <- vegan::RsquareAdj(ord)
  model_summary[[name]] <- data.frame(model=name,n_cells=nrow(dat),n_taxa=ncol(m),n_predictors=length(zcols),
     max_VIF=max(vif),NB_AIC=stats::AIC(nb),NB_theta=nb$theta,NB_Pearson_dispersion=dispersion,
     dbRDA_R2=unname(r2$r.squared),dbRDA_adj_R2=unname(r2$adj.r.squared),
     dbRDA_F=as.numeric(overall$F[1]),dbRDA_p=as.numeric(overall$`Pr(>F)`[1]),
     dbRDA_p_latitude=as.numeric(spatial$`Pr(>F)`[1]))
  print(model_summary[[name]],row.names=FALSE)
}
summary_df <- do.call(rbind,model_summary)
coefs_df <- do.call(rbind,all_coefs)
vifs_df <- do.call(rbind,all_vifs)
marginal_df <- do.call(rbind,all_marginal)
diag_df <- do.call(rbind,all_diagnostics)
write.csv(summary_df,file.path(out,'01_MODEL_COMPARISON_SUMMARY.csv'),row.names=FALSE)
write.csv(vifs_df,file.path(out,'02_PREDICTOR_VIF.csv'),row.names=FALSE)
write.csv(coefs_df,file.path(out,'03_NB_COEFFICIENTS.csv'),row.names=FALSE)
write.csv(marginal_df,file.path(out,'04_dbRDA_MARGINAL.csv'),row.names=FALSE)
write.csv(diag_df,file.path(out,'05_NB_DIAGNOSTICS.csv'),row.names=FALSE)

# Nonlinearity sensitivity: natural splines (3 df) for depth and temperature,
# keeping the four other predictors in the full model. AIC comparisons are
# descriptive and do not establish causal/nonlinear mechanisms.
f_linear <- stats::reformulate(c('log_effort',zs),response='n_species')
f_nonlinear <- stats::as.formula(paste('n_species ~ log_effort + splines::ns(z1,df=3) + splines::ns(z2,df=3) +',paste(zs[3:6],collapse=' + ')))
nb_linear <- MASS::glm.nb(f_linear,data=dat,control=stats::glm.control(maxit=150))
nb_nonlinear <- tryCatch(MASS::glm.nb(f_nonlinear,data=dat,control=stats::glm.control(maxit=150)),error=function(e)e)
if(!inherits(nb_nonlinear,'error')) {
  nonlinear <- data.frame(model=c('linear_full','splines_depth_temperature'),AIC=c(AIC(nb_linear),AIC(nb_nonlinear)),df=c(attr(logLik(nb_linear),'df'),attr(logLik(nb_nonlinear),'df')))
  write.csv(nonlinear,file.path(out,'06_NONLINEARITY_AIC.csv'),row.names=FALSE)
} else {
  nonlinear <- data.frame(note=paste('Spline fit failed:',conditionMessage(nb_nonlinear)))
  write.csv(nonlinear,file.path(out,'06_NONLINEARITY_AIC.csv'),row.names=FALSE)
}
cat('\n=== RQ3 MODEL COMPARISON ===\n');print(summary_df,row.names=FALSE)
cat('\n=== VIF COMPARISON ===\n');print(vifs_df,row.names=FALSE)
cat('\n=== NEGATIVE BINOMIAL COEFFICIENTS ===\n');print(coefs_df,row.names=FALSE)
cat('\n=== dbRDA MARGINAL TESTS ===\n');print(marginal_df[,intersect(c('model','predictor','F','Pr(>F)'),names(marginal_df))],row.names=FALSE)
cat('\n=== NONLINEARITY CHECK ===\n');print(nonlinear,row.names=FALSE)
cat('\nResults saved to: ',out,'\n',sep='')
cat('CAUTION: observational associations; unrestricted marginal permutations and latitude bands do not fully address spatial dependence.\n')

capture.output(sessionInfo(), file = file.path(result_dir, "sessionInfo.txt"))
