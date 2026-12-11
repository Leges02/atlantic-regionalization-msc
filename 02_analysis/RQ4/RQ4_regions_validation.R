# RQ4: Environmental regionalization and benthic validation.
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
# - POC_flux.tif (georeferenziertes einbandiges benthisches POC-Flussraster,
#   on a linear scale, NoData outside the coverage)
# Alternatively, the already created RQ3_RQ4_environment_1deg.csv can be placed in data/
# and reused for another run.

# R >= 4.2. Start: Rscript SCRIPT.R DATENORDNER [ERGEBNISORDNER]
# Without arguments, ./data and ./results/RQ4 are used.
# The inputs and required R packages are listed in the script header.

# Working directory: set only if the folder exists (keeps the script portable).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L || any(args %in% c("-h", "--help"))) {
  cat("Aufruf: Rscript SCRIPT.R DATENORDNER [ERGEBNISORDNER]\n")
  cat("Without arguments: ./data and ./results/RQ4. Inputs are listed in the script header.\n")
  quit(save = "no", status = if (length(args) > 2L) 2L else 0L)
}
data_dir <- if (length(args) >= 1L) args[1] else "data"
result_dir <- if (length(args) >= 2L) args[2] else file.path("results", "RQ4")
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

packages <- c("sf", "terra", "ncdf4", "dplyr", "tidyr", "data.table", "ggplot2", "vegan", "permute", "cluster")
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop(
  "R packages missing. Run in R: install.packages(c(",
  paste(shQuote(missing_packages), collapse = ", "), "))")
suppressPackageStartupMessages({library(sf); library(dplyr); library(ggplot2); library(vegan)})
set.seed(2026)
# v2: number of clusters of the main solution. Default 4; after the distance filter, check
# cluster_diagnostics_stability_k2_k10.csv and set via K_MAIN=3 Rscript ... if needed.
K_MAIN <- as.integer(Sys.getenv("K_MAIN", "4"))
if (!is.finite(K_MAIN) || K_MAIN < 2L || K_MAIN > 10L) stop("K_MAIN must be between 2 and 10.")

# Rebuild the common environmental grid from the original source layers.
build_environment <- function() {
  paths <- c(gebco = input("GEBCO_2026.nc"),
             atlantic = input("atlantic_polygon.shp"),
             temperature = input("woa23_decav91C0_t00_01.nc"),
             oxygen = input("woa23_all_o00_01.nc"),
             poc = input("POC_flux.tif"))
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
  poc <- terra::rast(paths[["poc"]])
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

# PCA to describe the environmental gradients. K-means uses all six
# standardized predictors. Cluster labels refer to this run.
X <- scale(env[vars])
if (any(!is.finite(X))) stop("At least one environmental predictor has no variance.")
pca <- prcomp(X, center = FALSE, scale. = FALSE)
write.csv(pca$rotation, file.path(result_dir, "PCA_loadings.csv"))
variance <- pca$sdev^2 / sum(pca$sdev^2)
write.csv(data.frame(PC = colnames(pca$rotation), explained = variance),
          file.path(result_dir, "PCA_variance.csv"), row.names = FALSE)
set.seed(2026)
ks <- 2:10
models <- setNames(lapply(ks, function(k) {
  fit <- kmeans(X, centers = k, nstart = 50, iter.max = 100)
  if (fit$ifault != 0L) warning("K-means meldet ifault = ", fit$ifault, " at k = ", k)
  fit
}), ks)
diagnostics <- do.call(rbind, lapply(models, function(fit) {
  k <- nrow(fit$centers)
  data.frame(k = k, WSS = fit$tot.withinss, smallest_cluster = min(fit$size),
             variance_explained = fit$betweenss / fit$totss,
             Calinski_Harabasz = (fit$betweenss / (k - 1)) /
               (fit$tot.withinss / (nrow(X) - k)))
}))
write.csv(diagnostics, file.path(result_dir, "kmeans_diagnostics_k2_k10.csv"), row.names = FALSE)
saveRDS(models, file.path(result_dir, "kmeans_models_k2_k10.rds"))

# ------------------------------------------------------------------------------
# v2: cluster stability, silhouette and comparison between k solutions
# ------------------------------------------------------------------------------
# Bootstrap stability: k-means on 80 % subsamples; all cells are assigned to the
# nearest subsample centre and compared with the main solution
# (ARI and smallest Jaccard value per cluster; Hennig logic, no extra package).
ari_partition <- function(a, b) {
  tab <- table(a, b)
  choose2 <- function(x) x * (x - 1) / 2
  n <- sum(tab)
  idx <- sum(choose2(tab)); sa <- sum(choose2(rowSums(tab))); sb <- sum(choose2(colSums(tab)))
  expected <- sa * sb / choose2(n); maxi <- (sa + sb) / 2
  if (isTRUE(all.equal(maxi, expected))) return(NA_real_)
  (idx - expected) / (maxi - expected)
}
nearest_center <- function(X, centers) {
  d <- vapply(seq_len(nrow(centers)), function(j)
    rowSums((X - matrix(centers[j, ], nrow(X), ncol(X), byrow = TRUE))^2), numeric(nrow(X)))
  max.col(-d, ties.method = "first")
}
cluster_jaccard <- function(a, b, k) {
  tab <- table(factor(a, levels = seq_len(k)), factor(b, levels = seq_len(k)))
  J <- tab / (outer(rowSums(tab), colSums(tab), "+") - tab)
  apply(J, 1, max)
}
N_BOOT <- 100L
BOOT_FRACTION <- 0.8
SIL_SAMPLE <- min(3000L, nrow(X))
set.seed(2027)
sil_idx <- sample.int(nrow(X), SIL_SAMPLE)
sil_dist <- dist(X[sil_idx, , drop = FALSE])
stab_rows <- lapply(ks, function(k) {
  full <- models[[as.character(k)]]
  boot <- vapply(seq_len(N_BOOT), function(b) {
    idx <- sample.int(nrow(X), floor(BOOT_FRACTION * nrow(X)))
    fit <- kmeans(X[idx, , drop = FALSE], centers = k, nstart = 10, iter.max = 100)
    lab <- nearest_center(X, fit$centers)
    jac <- cluster_jaccard(full$cluster, lab, k)
    c(ari = ari_partition(full$cluster, lab), min_jaccard = min(jac), jac)
  }, numeric(2 + k))
  sil <- cluster::silhouette(full$cluster[sil_idx], sil_dist)
  list(summary = data.frame(k = k, mean_silhouette = mean(sil[, "sil_width"]),
                            mean_ARI_bootstrap = mean(boot["ari", ]),
                            sd_ARI_bootstrap = sd(boot["ari", ]),
                            mean_min_cluster_jaccard = mean(boot["min_jaccard", ]),
                            n_boot = N_BOOT),
       by_cluster = data.frame(k = k, cluster = seq_len(k),
                               mean_jaccard = rowMeans(boot[-(1:2), , drop = FALSE]),
                               size = full$size))
})
stability <- do.call(rbind, lapply(stab_rows, `[[`, "summary"))
write.csv(merge(diagnostics, stability, by = "k"),
          file.path(result_dir, "cluster_diagnostics_stability_k2_k10.csv"), row.names = FALSE)
write.csv(do.call(rbind, lapply(stab_rows, `[[`, "by_cluster")),
          file.path(result_dir, "cluster_stability_by_cluster.csv"), row.names = FALSE)
ari_between_k <- outer(ks, ks, Vectorize(function(i, j)
  ari_partition(models[[as.character(i)]]$cluster, models[[as.character(j)]]$cluster)))
dimnames(ari_between_k) <- list(paste0("k", ks), paste0("k", ks))
write.csv(ari_between_k, file.path(result_dir, "cluster_ARI_between_k.csv"))
message("Stability analysis written (Jaccard < 0.6 counts as unstable, > 0.75 as stable).")
rq4 <- env
if (!"cell_id" %in% names(rq4)) rq4$cell_id <- seq_len(nrow(rq4))
rq4$cluster <- as.integer(models[[as.character(K_MAIN)]]$cluster)

# Four-neighbourhood: 1° horizontal/vertical; missing cells separate patches.
key <- function(lon, lat) paste(round(lon, 6), round(lat, 6), sep = "/")
keys <- key(rq4$longitude, rq4$latitude)
if (anyDuplicated(keys)) stop("Environmental cell coordinates are not unique after rounding.")
neighbors <- cbind(
  match(key(rq4$longitude - 1, rq4$latitude), keys),
  match(key(rq4$longitude + 1, rq4$latitude), keys),
  match(key(rq4$longitude, rq4$latitude - 1), keys),
  match(key(rq4$longitude, rq4$latitude + 1), keys)
)
patch <- integer(nrow(rq4))
queue <- integer(nrow(rq4))
patch_id <- 0L
for (i in seq_len(nrow(rq4))) {
  if (patch[i] != 0L) next
  patch_id <- patch_id + 1L
  patch[i] <- patch_id
  queue[1] <- i
  head_idx <- tail_idx <- 1L
  while (head_idx <= tail_idx) {
    adjacent <- neighbors[queue[head_idx], ]
    adjacent <- adjacent[!is.na(adjacent)]
    adjacent <- adjacent[patch[adjacent] == 0L & rq4$cluster[adjacent] == rq4$cluster[i]]
    if (length(adjacent)) {
      patch[adjacent] <- patch_id
      queue[tail_idx + seq_along(adjacent)] <- adjacent
      tail_idx <- tail_idx + length(adjacent)
    }
    head_idx <- head_idx + 1L
  }
}
rq4$patch <- patch
patch_sizes <- rq4 |> count(cluster, patch, name = "cells")
patch_summary <- patch_sizes |> group_by(cluster) |>
  summarise(n_cells = sum(cells), n_patches = n(), largest_patch = max(cells),
            largest_patch_fraction = max(cells) / sum(cells), .groups = "drop")
write.csv(patch_summary, file.path(result_dir, "cluster_spatial_coherence.csv"), row.names = FALSE)
write.csv(aggregate(rq4[fields[-c(1, 2)]], list(cluster = rq4$cluster), mean),
          file.path(result_dir, "cluster_environment_profiles.csv"), row.names = FALSE)
write.csv(rq4, file.path(result_dir, paste0("environmental_clusters_k", K_MAIN, ".csv")), row.names = FALSE)
cluster_map <- ggplot(rq4, aes(longitude, latitude, fill = factor(cluster))) +
  geom_tile(width = 1, height = 1) + coord_quickmap() + theme_minimal() +
  labs(x = "Longitude (°)", y = "Latitude (°)", fill = "Cluster")
ggsave(file.path(result_dir, paste0("environmental_clusters_k", K_MAIN, ".png")), cluster_map,
       width = 9, height = 8, dpi = 300)
out_dir <- file.path(result_dir, "SBA_comparison")
dir.create(out_dir, showWarnings = FALSE)

name_field <- "Name"
points_equal <- sf::st_as_sf(rq4, coords = c("longitude", "latitude"), crs = 4326) |>
  sf::st_transform(6933)
sba_matches <- sf::st_intersects(points_equal, sba_equal)
rq4$sba_matches <- lengths(sba_matches)
rq4$sba_name <- NA_character_
unique_assignment <- rq4$sba_matches == 1L
rq4$sba_name[unique_assignment] <-
  as.character(sba_equal[[name_field]][unlist(sba_matches[unique_assignment])])

qc <- c(
  paste('RQ4 cells:', nrow(rq4)),
  paste('SBA polygons:', nrow(sba_equal)),
  paste('SBA name field:', name_field),
  paste('Cells without SBA:', sum(rq4$sba_matches == 0)),
  paste('Cells with exactly one SBA:', sum(rq4$sba_matches == 1)),
  paste('Cells with multiple SBAs:', sum(rq4$sba_matches > 1)),
  paste('Distinct SBA names assigned:', length(unique(na.omit(rq4$sba_name))))
)
writeLines(qc, file.path(out_dir, 'RQ4_SBA_QC.txt'))
cat(paste(qc, collapse = '\n'), '\n')
write.csv(rq4, file.path(out_dir, 'RQ4_cells_with_SBA_assignment.csv'), row.names = FALSE)

valid <- rq4[!is.na(rq4$sba_name) & rq4$sba_matches == 1, ]
if (nrow(valid) < 2) stop('Too few uniquely assigned cells for comparison.')
ct <- as.data.frame.matrix(table(valid$sba_name, valid$cluster))
ct <- data.frame(SBA = rownames(ct), ct, row.names = NULL, check.names = FALSE)
write.csv(ct, file.path(out_dir, 'RQ4_SBA_cluster_counts.csv'), row.names = FALSE)

pct <- prop.table(table(valid$sba_name, valid$cluster), margin = 1) * 100
pct <- data.frame(SBA = rownames(pct), as.data.frame.matrix(round(pct, 2)), check.names = FALSE)
write.csv(pct, file.path(out_dir, 'RQ4_SBA_cluster_percentages.csv'), row.names = FALSE)

# Adjusted Rand Index implemented without an extra package.
ari <- function(a, b) {
  tab <- table(a,b)
  choose2 <- function(x) x * (x - 1) / 2
  n <- sum(tab)
  if (n < 2) return(NA_real_)
  index <- sum(choose2(tab))
  a_sum <- sum(choose2(rowSums(tab)))
  b_sum <- sum(choose2(colSums(tab)))
  expected <- a_sum * b_sum / choose2(n)
  max_index <- (a_sum + b_sum) / 2
  if (isTRUE(all.equal(max_index, expected))) return(NA_real_)
  (index - expected) / (max_index - expected)
}
ari_value <- ari(valid$sba_name, valid$cluster)
cat('Adjusted Rand Index (uniquely assigned cells only):', ari_value, '\n')
writeLines(c(qc, paste('Adjusted Rand Index:', ari_value)),
           file.path(out_dir, 'RQ4_SBA_summary.txt'))

plot_data <- as.data.frame(table(valid$sba_name, valid$cluster))
names(plot_data) <- c('SBA','Cluster','n')
p <- ggplot(plot_data, aes(x = SBA, y = n, fill = Cluster)) +
  geom_col(position = 'fill') +
  coord_flip() +
  scale_y_continuous(labels = function(x) paste0(round(x * 100), '%')) +
  labs(title = 'Environmental clusters within Atlantic Seabed Areas',
       subtitle = paste0('k = ', K_MAIN, '; uniquely assigned 1-degree cell centres'),
       x = NULL, y = 'Share of assigned cells', fill = 'Cluster') +
  theme_minimal(base_size = 11)
ggsave(file.path(out_dir, 'RQ4_SBA_cluster_composition.png'), p,
       width = 10, height = 7, dpi = 300)
cat('Outputs saved to:', out_dir, '\n')

outdir <- file.path(result_dir, "H5_benthic_validation")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
# Each square is 1 degree around its cell center; transformed to EPSG:6933.
make_cell <- function(lon,lat) sf::st_polygon(list(matrix(c(lon-.5,lat-.5, lon+.5,lat-.5, lon+.5,lat+.5, lon-.5,lat+.5, lon-.5,lat-.5),ncol=2,byrow=TRUE)))
polys <- sf::st_sfc(lapply(seq_len(nrow(rq4)), function(i) make_cell(rq4$longitude[i],rq4$latitude[i])),crs=4326)
rq4_sf <- sf::st_transform(sf::st_sf(rq4_index=seq_len(nrow(rq4)),cluster=rq4$cluster,geometry=polys),6933)

# Corrected assignment: sum intersection area across ALL RQ4 cells of the same class.
# Coverage is the fraction of the entire 100-km RQ2 cell represented by valid RQ4 cells.
intersections <- suppressWarnings(sf::st_intersection(
  grid[, 'grid_id'], rq4_sf[, c('rq4_index', 'cluster')]
))
intersections <- intersections[as.numeric(sf::st_area(intersections)) > 0, ]
if (!nrow(intersections)) stop('No RQ2/RQ4 overlaps; check coordinates.')
intersections$overlap_m2 <- as.numeric(sf::st_area(intersections))
areas <- sf::st_drop_geometry(intersections) |>
  dplyr::group_by(grid_id, cluster) |>
  dplyr::summarise(cluster_area_m2=sum(overlap_m2), .groups='drop')
write.csv(areas, file.path(outdir,'01a_cluster_overlap_areas.csv'),row.names=FALSE)

assignment <- areas |>
  dplyr::group_by(grid_id) |>
  dplyr::mutate(total_covered_m2=sum(cluster_area_m2)) |>
  dplyr::arrange(dplyr::desc(cluster_area_m2),cluster,.by_group=TRUE) |>
  dplyr::summarise(cluster=first(cluster),
                   dominant_cluster_area_m2=first(cluster_area_m2),
                   total_covered_m2=first(total_covered_m2),
                   second_cluster_area_m2=if(dplyr::n()>1) nth(cluster_area_m2,2) else 0,
                   .groups='drop')
assignment <- dplyr::left_join(data.frame(grid_id=selected_ids),assignment,by='grid_id')
assignment$grid_area_m2 <- 1e10
assignment$coverage_fraction <- pmin(1,assignment$total_covered_m2 / assignment$grid_area_m2)
assignment$dominant_fraction_of_covered <- assignment$dominant_cluster_area_m2 / assignment$total_covered_m2
assignment$dominant_fraction_of_cell <- assignment$dominant_cluster_area_m2 / assignment$grid_area_m2
assignment <- dplyr::left_join(assignment,meta,by='grid_id')
write.csv(assignment,file.path(outdir,'01_RQ2_cells_RQ4_cluster_assignments_corrected.csv'),row.names=FALSE)

cat('\n--- Corrected area-summed assignment ---\n')
cat('Selected RQ2 cells:',length(selected_ids),'\n')
cat('Assigned:',sum(!is.na(assignment$cluster)),'\n')
print(table(assignment$cluster,useNA='ifany'))
cat('Coverage of entire 100-km cell:\n');print(summary(assignment$coverage_fraction))
cat('Dominant cluster share of covered area:\n');print(summary(assignment$dominant_fraction_of_covered))
cat('Coverage >= 50%:',sum(assignment$coverage_fraction>=.5,na.rm=TRUE),'\n')
cat('Coverage >= 50% AND dominance >= 50%:',sum(assignment$coverage_fraction>=.5 & assignment$dominant_fraction_of_covered>=.5,na.rm=TRUE),'\n')

# Presence/absence matrix, preserving all selected cells and original taxon IDs.
comm <- comm[comm$grid_id %in% selected_ids & !is.na(comm$taxon_id),,drop=FALSE]
comm$presence <- suppressWarnings(as.numeric(comm$presence))
comm <- comm[!is.na(comm$presence) & comm$presence>0,,drop=FALSE]
comm <- unique(comm[,c('grid_id','taxon_id')])
if (!nrow(comm)) stop('No valid taxon presence records.')
wide <- tidyr::pivot_wider(dplyr::mutate(comm,presence=1L),names_from=taxon_id,values_from=presence,values_fill=0L)
wide <- as.data.frame(wide)
rownames(wide) <- wide$grid_id
wide$grid_id <- NULL
mat <- as.matrix(wide)
mode(mat) <- 'numeric'

# Three predefined analyses: all assigned, coverage >= 50%, and strict
# coverage >= 70% plus dominant cluster >= 70% of covered area.
# Keep full community matrix intact for every sensitivity run.
mat_all <- mat
run_h5 <- function(tag, min_coverage=0, min_dominance=0) {
  use <- assignment[
    !is.na(assignment$cluster) &
    assignment$grid_id %in% rownames(mat_all) &
    assignment$coverage_fraction >= min_coverage &
    assignment$dominant_fraction_of_covered >= min_dominance,
    ,drop=FALSE
  ]
  use <- use[!duplicated(use$grid_id),,drop=FALSE]
  community <- mat_all[use$grid_id,,drop=FALSE]
  use$cluster <- factor(use$cluster,levels=seq_len(K_MAIN))
  community <- community[,colSums(community)>0,drop=FALSE]
  counts <- table(use$cluster)
  if (nrow(community) < 10L || ncol(community) < 2L ||
      any(rowSums(community) == 0L) || any(counts < 2L)) {
    if (tag == "all_assigned") stop("Too little community data for the H5 main analysis.")
    warning('Fewer than 2 samples in a cluster for ',tag,'; skipping')
    return(data.frame(analysis=tag,n_cells=nrow(use),R2=NA_real_,p=NA_real_,disp_p=NA_real_))
  }
  d <- vegan::vegdist(community,method='bray',binary=TRUE)
  set.seed(2026)
  fit <- vegan::adonis2(d ~ cluster,data=use,permutations=999)
  set.seed(2026)
  dispersion <- vegan::betadisper(d,group=use$cluster,type='median')
  disp_fit <- vegan::permutest(dispersion,permutations=999)
  cat('\n=== ',tag,' ===\n',sep='')
  print(counts);print(fit);print(disp_fit)
  write.csv(use,file.path(outdir,paste0(tag,'_analysis_cells.csv')),row.names=FALSE)
  write.csv(as.data.frame(fit),file.path(outdir,paste0(tag,'_PERMANOVA.csv')))
  capture.output(disp_fit,file=file.path(outdir,paste0(tag,'_PERMDISP.txt')))
  data.frame(analysis=tag,n_cells=nrow(use),
             setNames(as.list(as.integer(counts)), paste0("n_C", seq_along(counts))),
             R2=fit$R2[1],F=fit$F[1],p=fit$`Pr(>F)`[1],
             disp_F=disp_fit$tab[1,'F'],disp_p=disp_fit$tab[1,'Pr(>F)'])
}

sensitivity <- dplyr::bind_rows(
  run_h5('all_assigned',0,0),
  run_h5('coverage50_dominance50',.5,.5),
  run_h5('coverage70_dominance70',.7,.7)
)
write.csv(sensitivity,file.path(outdir,'H5_sensitivity_comparison.csv'),row.names=FALSE)
cat('\n=== SENSITIVITY SUMMARY ===\n');print(sensitivity)

# Detailed main analysis on all assigned cells, with corrected assignments.
use <- assignment[!is.na(assignment$cluster) & assignment$grid_id %in% rownames(mat_all),,drop=FALSE]
use <- use[!duplicated(use$grid_id),,drop=FALSE]
mat <- mat_all[use$grid_id,,drop=FALSE]
use$cluster <- factor(use$cluster,levels=seq_len(K_MAIN))
mat <- mat[,colSums(mat)>0,drop=FALSE]
stopifnot(identical(rownames(mat),use$grid_id),all(rowSums(mat)>0))
write.csv(use,file.path(outdir,'02_H5_analysis_cells.csv'),row.names=FALSE)
write.csv(data.frame(cluster=names(table(use$cluster)),n_cells=as.integer(table(use$cluster))),file.path(outdir,'03_cluster_sample_sizes.csv'),row.names=FALSE)

set.seed(2026)
# Binary Bray-Curtis = Sorensen dissimilarity for presence/absence data.
d <- vegan::vegdist(mat,method='bray',binary=TRUE)
perm <- vegan::adonis2(d ~ cluster,data=use,permutations=999)
write.csv(as.data.frame(perm),file.path(outdir,'04_PERMANOVA_global.csv'))
cat('\n--- PERMANOVA ---\n'); print(perm)

# Dispersion test; significant results require caution in interpreting PERMANOVA.
disp <- vegan::betadisper(d,group=use$cluster,type='median')
disp_test <- vegan::permutest(disp,permutations=999)
write.csv(data.frame(grid_id=use$grid_id,cluster=use$cluster,distance_to_median=disp$distances),file.path(outdir,'05_PERMDISP_distances.csv'),row.names=FALSE)
capture.output(disp_test,file=file.path(outdir,'06_PERMDISP_test.txt'))
cat('\n--- PERMDISP ---\n'); print(disp_test)

# Pairwise PERMANOVA; BH adjustment; exploratory because of spatial dependence.
pairs <- combn(levels(use$cluster),2,simplify=FALSE)
pairwise <- lapply(pairs,function(p) {
  idx <- as.character(use$cluster) %in% p
  if (sum(idx)<4 || min(table(droplevels(use$cluster[idx])))<2) return(NULL)
  di <- as.dist(as.matrix(d)[idx,idx,drop=FALSE])
  fit <- vegan::adonis2(di ~ cluster,data=droplevels(use[idx,,drop=FALSE]),permutations=999)
  data.frame(cluster_1=p[1],cluster_2=p[2],n_1=sum(use$cluster==p[1]),n_2=sum(use$cluster==p[2]),
             R2=fit$R2[1],F=fit$F[1],p=fit$`Pr(>F)`[1])
})
pairwise <- dplyr::bind_rows(pairwise)
if(nrow(pairwise)) pairwise$p_BH <- p.adjust(pairwise$p,method='BH')
write.csv(pairwise,file.path(outdir,'07_PERMANOVA_pairwise_BH.csv'),row.names=FALSE)
cat('\n--- Pairwise PERMANOVA ---\n'); print(pairwise)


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

# Compare environmental distances of ORIGINAL k-means centroids with
# mean between-sample biological distances. Six cluster pairs are not independent.
centers <- models[[as.character(K_MAIN)]]$centers
if(is.null(rownames(centers))) rownames(centers) <- as.character(seq_len(nrow(centers)))
dmat <- as.matrix(d)
pair_env_bio <- lapply(pairs,function(p) {
  if(!all(p %in% as.character(unique(use$cluster)))) return(NULL)
  a <- which(as.character(use$cluster)==p[1]); b <- which(as.character(use$cluster)==p[2])
  data.frame(cluster_1=p[1],cluster_2=p[2],
             environmental_centroid_distance=sqrt(sum((centers[p[1],]-centers[p[2],])^2)),
             mean_between_community_dissimilarity=mean(dmat[a,b,drop=FALSE]),
             n_community_pairs=length(a)*length(b))
})
pair_env_bio <- dplyr::bind_rows(pair_env_bio)
write.csv(pair_env_bio,file.path(outdir,'08_environment_vs_community_distances.csv'),row.names=FALSE)
cat('\n--- Environmental versus biological pair distances ---\n');print(pair_env_bio)
if(nrow(pair_env_bio)>=3) {
  rho <- suppressWarnings(cor(pair_env_bio$environmental_centroid_distance,
                              pair_env_bio$mean_between_community_dissimilarity,
                              method='spearman'))
  cat('Descriptive Spearman rho across cluster pairs:',round(rho,3),'(no inferential p-value)\n')
  writeLines(paste('Descriptive Spearman rho:',rho,'\nOnly six non-independent cluster pairs; no inferential p-value.'),
             file.path(outdir,'09_distance_association.txt'))
  p <- ggplot(pair_env_bio,aes(environmental_centroid_distance,mean_between_community_dissimilarity))+
    geom_point(size=3)+geom_text(aes(label=paste(cluster_1,cluster_2,sep='–')),vjust=-.7)+
    labs(x='Distance between environmental cluster centroids (scaled predictor space)',
         y='Mean between-cell Sorensen dissimilarity',title='H5: environmental vs. benthic differences')+
    theme_minimal()
  ggsave(file.path(outdir,'10_environment_vs_community_distances.png'),p,width=8,height=5,dpi=300)
}


# ------------------------------------------------------------------------------
# v2: cell-based test of the H5 direction (Mantel / partial Mantel)
# ------------------------------------------------------------------------------
# Environmental distance between community cells: Euclidean in the standardized
# predictor space, area-weighted over the 1° environmental cells per 100 km cell.
# This replaces the rank correlation over six non-independent cluster pairs with
# a test at cell level; geographic distance is partialled out.
w_tab <- sf::st_drop_geometry(intersections)[, c("grid_id", "rq4_index", "overlap_m2")]
w_tab <- w_tab[w_tab$grid_id %in% use$grid_id, , drop = FALSE]
env_cell <- t(vapply(as.character(use$grid_id), function(g) {
  z <- w_tab[w_tab$grid_id == g, , drop = FALSE]
  colSums(X[z$rq4_index, , drop = FALSE] * z$overlap_m2) / sum(z$overlap_m2)
}, numeric(ncol(X))))
cell_xy <- sf::st_coordinates(sf::st_transform(sf::st_centroid(sf::st_geometry(grid)), 4326))
cell_lon <- cell_xy[match(use$grid_id, grid$grid_id), 1]
cell_lat <- cell_xy[match(use$grid_id, grid$grid_id), 2]
d_env <- dist(env_cell)
d_geo <- as.dist(haversine_km(cell_lon, cell_lat))
band <- factor(floor((cell_lat + 90) / 15))
set.seed(2026)
m_env  <- vegan::mantel(d, d_env, method = "spearman", permutations = 999)
set.seed(2026)
m_part <- vegan::mantel.partial(d, d_env, d_geo, method = "spearman", permutations = 999)
set.seed(2026)
m_geo  <- vegan::mantel(d, d_geo, method = "spearman", permutations = 999)
set.seed(2026)
m_part_lat <- vegan::mantel.partial(d, d_env, d_geo, method = "spearman",
                                    permutations = 999, strata = band)
mantel_out <- data.frame(
  test = c("Community ~ environment", "Community ~ environment | geography",
           "Gemeinschaft ~ Geografie", "Community ~ environment | geography (latitude-band permutation)"),
  n_cells = nrow(use),
  spearman_r = c(m_env$statistic, m_part$statistic, m_geo$statistic, m_part_lat$statistic),
  p = c(m_env$signif, m_part$signif, m_geo$signif, m_part_lat$signif))
write.csv(mantel_out, file.path(outdir, "11_Mantel_H5_cell_level.csv"), row.names = FALSE)
cat("\n--- Mantel-Tests (H5, Zellebene) ---\n"); print(mantel_out)

cat('\nDONE. Results saved to:\n',outdir,'\n')
cat('IMPORTANT: Unrestricted permutations do not account for spatial autocorrelation.\n')

xy <- sf::st_coordinates(sf::st_transform(sf::st_centroid(sf::st_geometry(grid)), 4326))
assignment$lon <- xy[match(assignment$grid_id, grid$grid_id), 1]
assignment$lat <- xy[match(assignment$grid_id, grid$grid_id), 2]
mat <- mat_all
outdir <- file.path(outdir, "spatial_sensitivity")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
# Set a fixed seed immediately before EVERY stochastic test.
# Latitude blocks restrict permutations to cells within 15-degree bands.
# This controls broad latitude differences, but NOT longitudinal/spatial autocorrelation.
run_one <- function(label, min_cov, min_dom, band_width=15L) {
  use <- assignment[!is.na(assignment$cluster) &
                    !is.na(assignment$coverage_fraction) &
                    !is.na(assignment$dominant_fraction_of_covered) &
                    assignment$coverage_fraction>=min_cov &
                    assignment$dominant_fraction_of_covered>=min_dom &
                    assignment$grid_id %in% rownames(mat),,drop=FALSE]
  use <- use[!duplicated(use$grid_id),,drop=FALSE]
  use$cluster <- factor(use$cluster,levels=seq_len(K_MAIN))
  use$lat_band <- factor(floor((use$lat+90)/band_width))
  community <- mat[use$grid_id,,drop=FALSE]
  community <- community[,colSums(community)>0,drop=FALSE]
  if (nrow(use) < 10L || ncol(community) < 2L ||
      any(rowSums(community) == 0L) || any(table(use$cluster) < 2L)) {
    warning(label, ": too few cells or taxa for the spatial sensitivity analysis.")
    return(data.frame(analysis = label, n_cells = nrow(use), n_lat_bands = NA_integer_,
                      n_mixed_bands = NA_integer_, n_cells_in_mixed_bands = NA_integer_,
                      R2 = NA_real_, F = NA_real_, p_unrestricted = NA_real_,
                      p_latitude_restricted = NA_real_, PERMDISP_F = NA_real_,
                      PERMDISP_p = NA_real_))
  }
  d <- vegan::vegdist(community,method='bray',binary=TRUE)

  set.seed(2026)
  free <- vegan::adonis2(d ~ cluster,data=use,permutations=999)
  set.seed(2026)
  dispersion <- vegan::betadisper(d,use$cluster,type='median')
  disp <- vegan::permutest(dispersion,permutations=999)

  band_tab <- table(use$lat_band,use$cluster)
  varying <- rowSums(band_tab>0)>=2
  n_varying <- sum(rowSums(band_tab)[varying])
  n_bands_varying <- sum(varying)
  # Restricted permutations cannot evaluate the cluster effect if every
  # latitude band contains only one cluster.
  restricted_F <- restricted_p <- NA_real_
  if(n_bands_varying>=2 && n_varying>=20) {
    ctrl <- permute::how(nperm=999,blocks=use$lat_band)
    set.seed(2026)
    restricted <- vegan::adonis2(d ~ cluster,data=use,permutations=ctrl)
    restricted_F <- restricted$F[1]
    restricted_p <- restricted$`Pr(>F)`[1]
    write.csv(as.data.frame(restricted),file.path(outdir,paste0(label,'_PERMANOVA_latitude_restricted.csv')))
  } else {
    warning('Insufficient within-band cluster mixing for ',label,
            ': restricted p-value not computed.')
  }

  write.csv(as.data.frame.matrix(band_tab),file.path(outdir,paste0(label,'_latitude_band_cluster_counts.csv')))
  write.csv(use[,c('grid_id','cluster','lat','lon','lat_band','coverage_fraction','dominant_fraction_of_covered')],
            file.path(outdir,paste0(label,'_analysis_cells_coordinates.csv')),row.names=FALSE)
  data.frame(analysis=label,n_cells=nrow(use),n_lat_bands=nrow(band_tab),
             n_mixed_bands=n_bands_varying,n_cells_in_mixed_bands=n_varying,
             R2=free$R2[1],F=free$F[1],p_unrestricted=free$`Pr(>F)`[1],
             p_latitude_restricted=restricted_p,
             PERMDISP_F=disp$tab[1,'F'],PERMDISP_p=disp$tab[1,'Pr(>F)'],
             check.names=FALSE)
}

results <- rbind(
  run_one('all_assigned',0,0),
  run_one('coverage50_dominance50',.5,.5),
  run_one('coverage70_dominance70',.7,.7)
)
write.csv(results,file.path(outdir,'H5_spatial_permutation_sensitivity_summary.csv'),row.names=FALSE)
cat('\n=== H5 SPATIAL PERMUTATION SENSITIVITY ===\n')
print(results,row.names=FALSE)
cat('\nSaved in: ',outdir,'\n',sep='')
cat('Caution: Latitude-restricted permutations do not fully account for spatial autocorrelation.\n')

capture.output(sessionInfo(), file = file.path(result_dir, "sessionInfo.txt"))
