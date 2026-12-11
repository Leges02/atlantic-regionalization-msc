# RQ1: Representation of benthic biodiversity in Atlantic EBSAs.
# Datenordner:
# - atlantic_benthos.csv: decimalLongitude, decimalLatitude,
#   aphiaID_accepted, taxonRank, genus, family, phylum, source, gebco_depth.
#   taxonRank is used as rank because the CSV has no separate accepted rank.
#   gebco_depth: positive water depth in metres (for negative convention DEPTH_SIGN <- -1).
#   If already filtered point by point to GEBCO >= 500 m: set DEPTH_COL <- NULL.
# - EBSA_Atlantic_2026.shp with .shx, .dbf and .prj, alternatively Atlantic_EBSA.gpkg.
#   The EBSA attribute table must contain GLOBAL_ID and NAME.
# - EEZ_land_union_v4_202410.shp with .shx, .dbf and .prj, alternatively EEZ.gpkg.
#   The layer is used for the point-exact ABNJ delimitation.
# - deep_abnj_mask.tif: prepared, aggregated GEBCO raster (one layer),
#   value 1 for depth >= 500 m outside the rasterized EEZ, otherwise 0 or NA.
#   Alternatively GEBCO.nc (variable elevation) or GEBCO.tif with negative
#   water depth. The script builds the mask from it and the EEZ layer.
#   GEBCO_AGGREGATION is configurable (default: factor 4).
#   The same mask is used for the total area and the area in occupied grid cells.

# R >= 4.2. Start: Rscript SCRIPT.R DATENORDNER [ERGEBNISORDNER]
# Without arguments, ./data and ./results/RQ1 are used.
# The inputs and required R packages are listed in the script header.

# Working directory: set only if the folder exists (keeps the script portable).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L || any(args %in% c("-h", "--help"))) {
  cat("Aufruf: Rscript SCRIPT.R DATENORDNER [ERGEBNISORDNER]\n")
  cat("Without arguments: ./data and ./results/RQ1. Inputs are listed in the script header.\n")
  quit(save = "no", status = if (length(args) > 2L) 2L else 0L)
}
data_dir <- if (length(args) >= 1L) args[1] else "data"
result_dir <- if (length(args) >= 2L) args[2] else file.path("results", "RQ1")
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

packages <- c("sf", "terra", "exactextractr", "data.table", "dplyr", "tidyr", "ggplot2", "iNEXT")
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop(
  "R packages missing. Run in R: install.packages(c(",
  paste(shQuote(missing_packages), collapse = ", "), "))")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})
DEPTH_COL <- "gebco_depth"
DEPTH_SIGN <- 1
GEBCO_AGGREGATION <- 4L
GEBCO_NC_VARIABLE <- "elevation"
SC_TARGET <- 0.80
EXTRAPOLATION_MULTIPLIER <- 2
SEED <- 2026L
CRS_EQUAL_AREA <- 6933L

occ <- data.table::fread(input("atlantic_benthos.csv"),
                        dec = "auto", encoding = "UTF-8", data.table = FALSE)
check_columns(occ, c("decimalLongitude", "decimalLatitude", "aphiaID_accepted",
                     "taxonRank", "genus", "family", "phylum", "source",
                     DEPTH_COL), "Benthos")
occ$aphia <- suppressWarnings(as.numeric(occ$aphiaID_accepted))
occ$is_species <- accepted_species(occ$taxonRank, occ$aphia)
valid_coords <- is.finite(occ$decimalLongitude) & is.finite(occ$decimalLatitude) &
  abs(occ$decimalLongitude) <= 180 & abs(occ$decimalLatitude) <= 90
input_count <- nrow(occ)
occ <- occ[valid_coords, , drop = FALSE]
if (!is.null(DEPTH_COL)) {
  raw_depth <- occ[[DEPTH_COL]]
  if (!is.numeric(raw_depth))
    stop("Die GEBCO-Tiefenspalte ", DEPTH_COL, " muss numerisch sein.")
  depth <- DEPTH_SIGN * raw_depth
  if (!any(is.finite(depth) & depth >= 500) &&
      any(is.finite(depth) & depth <= -500))
    stop("No GEBCO depths >= 500 m with DEPTH_SIGN = ", DEPTH_SIGN,
         ". Check the sign in ", DEPTH_COL, " and set DEPTH_SIGN to ",
         -DEPTH_SIGN, ".")
  occ <- occ[is.finite(depth) & depth >= 500, , drop = FALSE]
}
depth_filtered_count <- nrow(occ)
if (!nrow(occ)) stop("No benthic data after the coordinate and depth check.")

read_polygon <- function(filename) {
  x <- sf::st_read(input(filename), quiet = TRUE)
  if (is.na(sf::st_crs(x))) stop("CRS missing: ", filename)
  sf::st_transform(sf::st_make_valid(x), CRS_EQUAL_AREA)
}
find_polygon_input <- function(candidates, label) {
  available <- candidates[file.exists(file.path(data_dir, candidates))]
  if (!length(available))
    stop(label, " input missing in ", data_dir, ": expected ",
         paste(candidates, collapse = " or "), ".", call. = FALSE)
  available[1L]
}
ebsa_file <- find_polygon_input(c("EBSA_Atlantic_2026.shp", "Atlantic_EBSA.gpkg"), "EBSA")
eez_file <- find_polygon_input(c("EEZ_land_union_v4_202410.shp", "EEZ.gpkg"), "EEZ")
ebsa <- read_polygon(ebsa_file)
eez <- read_polygon(eez_file)
check_columns(ebsa, c("GLOBAL_ID", "NAME"), "EBSA")
ebsa$GLOBAL_ID <- as.character(ebsa$GLOBAL_ID)
if (!nrow(ebsa) || !nrow(eez) || anyNA(ebsa$GLOBAL_ID) ||
    anyDuplicated(ebsa$GLOBAL_ID) || any(sf::st_is_empty(ebsa)))
  stop("EBSA inventory or EEZ layer invalid. One geometry per EBSA is expected.")
points <- sf::st_as_sf(occ, coords = c("decimalLongitude", "decimalLatitude"),
                       crs = 4326, remove = FALSE) |>
  sf::st_transform(CRS_EQUAL_AREA)
points <- points[lengths(sf::st_intersects(points, eez)) == 0L, ]
# Overlapping EBSAs each keep the same observation once.
membership <- sf::st_intersects(ebsa, points)
xy <- sf::st_coordinates(points)
occ <- sf::st_drop_geometry(points)
occ$x <- xy[, 1]
occ$y <- xy[, 2]
occ$coordinates <- paste(sprintf("%.17g", occ$decimalLongitude),
                         sprintf("%.17g", occ$decimalLatitude), sep = "/")
groups <- lapply(membership, function(idx) occ[idx, , drop = FALSE])

# Input version and area settings separate the intermediate results per run.
data_files <- list.files(data_dir, full.names = TRUE)
polygon_files <- function(filename) {
  stem <- paste0(tools::file_path_sans_ext(filename), ".")
  data_files[startsWith(tolower(basename(data_files)), tolower(stem))]
}
raster_files <- c("deep_abnj_mask.tif", "GEBCO_2026.nc", "GEBCO.tif")
raster_files <- data_files[basename(data_files) %in%
  c(raster_files, paste0(raster_files, ".aux.xml"))]
dependencies <- sort(unique(c(input("atlantic_benthos.csv"), polygon_files(ebsa_file),
                              polygon_files(eez_file), raster_files)))
metadata <- file.info(dependencies)
signature <- tempfile(tmpdir = result_dir)
saveRDS(list(method = "exact-area-v1",
             paths = normalizePath(dependencies),
             bytes = metadata$size, modified = as.numeric(metadata$mtime),
             depth_col = DEPTH_COL, depth_sign = DEPTH_SIGN, aggregation = GEBCO_AGGREGATION,
             nc_variable = GEBCO_NC_VARIABLE, crs = CRS_EQUAL_AREA,
             packages = vapply(c("sf", "terra", "exactextractr"),
                               function(p) as.character(packageVersion(p)), character(1))),
        signature, version = 2)
cache_dir <- file.path(result_dir, "spatial_checkpoints", unname(tools::md5sum(signature)))
unlink(signature)
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
message("Area intermediate results: ", cache_dir)

publish_checkpoint <- function(temp, destination) {
  if (!file.exists(destination) && !file.rename(temp, destination) && !file.exists(destination))
    stop("Intermediate result could not be saved: ", destination)
  if (file.exists(temp)) unlink(temp)
}

build_area_raster <- function() {
  area_path <- file.path(cache_dir, "deep_abnj_cell_area.tif")
  if (file.exists(area_path)) return(terra::rast(area_path))
  message("Calculating the ABNJ cell areas once.")
  mask_path <- file.path(data_dir, "deep_abnj_mask.tif")
  if (file.exists(mask_path)) {
    mask <- terra::rast(mask_path)
  } else {
    # Standard GEBCO elevation is negative under water.
    nc_path <- file.path(data_dir, "GEBCO_2026.nc")
    tif_path <- file.path(data_dir, "GEBCO.tif")
    if (file.exists(nc_path)) {
      gebco <- tryCatch(
        terra::rast(nc_path, subds = GEBCO_NC_VARIABLE),
        error = function(e) stop("GEBCO_2026.nc: Variable '", GEBCO_NC_VARIABLE,
                                 "' could not be read. ",
                                 "Bei abweichendem Namen GEBCO_NC_VARIABLE anpassen. ",
                                 conditionMessage(e), call. = FALSE)
      )
    } else if (file.exists(tif_path)) {
      gebco <- terra::rast(tif_path)
    } else {
      stop("For RQ1, deep_abnj_mask.tif, GEBCO_2026.nc or GEBCO.tif is missing in ", data_dir)
    }
    if (terra::nlyr(gebco) != 1L || !nzchar(terra::crs(gebco)))
      stop("The GEBCO elevation must contain one raster layer with CRS.")
    gebco_ebsa <- terra::project(terra::vect(ebsa), terra::crs(gebco))
    gebco <- terra::crop(gebco, terra::ext(gebco_ebsa), snap = "out")
    if (GEBCO_AGGREGATION > 1L)
      gebco <- terra::aggregate(gebco, fact = GEBCO_AGGREGATION, fun = "mean", na.rm = TRUE)
    eez_raster <- terra::rasterize(terra::project(terra::vect(eez), terra::crs(gebco)),
                                  gebco, field = 1, background = 0, touches = FALSE)
    mask <- terra::ifel(gebco <= -500 & eez_raster == 0, 1, 0)
    terra::writeRaster(mask, file.path(result_dir, "deep_abnj_mask_generated.tif"), overwrite = TRUE)
  }
  if (terra::nlyr(mask) != 1L || !nzchar(terra::crs(mask)))
    stop("The ABNJ mask must contain one raster layer with CRS.")
  invalid <- terra::global(mask != 0 & mask != 1, "max", na.rm = TRUE)[1, 1]
  if (is.finite(invalid) && invalid > 0)
    stop("The ABNJ mask may only contain 0, 1 and NA.")
  temp <- tempfile(tmpdir = cache_dir, fileext = ".tif")
  on.exit(unlink(temp))
  # Value per pixel: area in km², already multiplied by the domain indicator.
  terra::writeRaster(mask * terra::cellSize(mask, unit = "km", mask = TRUE), temp,
                     datatype = "FLT8S", gdal = c("COMPRESS=DEFLATE", "TILED=YES"))
  publish_checkpoint(temp, area_path)
  terra::rast(area_path)
}
area_raster <- NULL
area_in_domain <- function(geometry) {
  if (!length(geometry) || all(sf::st_is_empty(geometry))) return(0)
  if (is.null(area_raster)) area_raster <<- build_area_raster()
  polygons <- sf::st_transform(geometry, terra::crs(area_raster))
  if (any(sf::st_geometry_type(polygons) == "GEOMETRYCOLLECTION"))
    polygons <- sf::st_collection_extract(polygons, "POLYGON")
  if (!length(polygons) || all(sf::st_is_empty(polygons))) return(0)
  sum(exactextractr::exact_extract(area_raster, polygons, "sum",
                                   max_cells_in_memory = 2e6, progress = FALSE),
      na.rm = TRUE)
}
grid_keys <- function(records, size) {
  paste(floor(records$x / size), floor(records$y / size), sep = "/")
}
occupied_area <- function(records, geometry, size) {
  if (!nrow(records)) return(0)
  occupied <- unique(cbind(floor(records$x / size), floor(records$y / size))) * size
  cells <- lapply(seq_len(nrow(occupied)), function(j) {
    x <- occupied[j, 1]
    y <- occupied[j, 2]
    sf::st_polygon(list(cbind(c(x, x + size, x + size, x, x),
                              c(y, y, y + size, y + size, y))))
  })
  occupied_geometry <- sf::st_union(sf::st_sfc(cells, crs = CRS_EQUAL_AREA))
  clipped <- sf::st_intersection(geometry, occupied_geometry)
  positive <- as.numeric(sf::st_area(clipped)) > 0
  area_in_domain(clipped[positive])
}
count_names <- function(x) length(unique(trimws(x[!is.na(x) & nzchar(trimws(x))])))
sp <- bind_rows(lapply(seq_len(nrow(ebsa)), function(i) {
  checkpoint <- file.path(cache_dir, sprintf("ebsa_%05d.rds", i))
  label <- sprintf("EBSA %d/%d – %s", i, nrow(ebsa), ebsa$NAME[i])
  if (file.exists(checkpoint)) {
    message(label, " (saved)")
    return(readRDS(checkpoint))
  }
  started <- proc.time()[["elapsed"]]
  message(label, " (in Arbeit)")
  geometry <- sf::st_geometry(ebsa)[i]
  domain <- area_in_domain(geometry)
  grid_km <- c(50, 75)
  occupied <- if (domain > 0) {
    vapply(grid_km, function(k) occupied_area(groups[[i]], geometry, k * 1000), numeric(1))
  } else numeric(length(grid_km))
  if (domain > 0 && any(occupied > domain * 1.005))
    stop("Occupied area exceeds the domain area for EBSA ", ebsa$GLOBAL_ID[i])
  rows <- data.frame(GLOBAL_ID = ebsa$GLOBAL_ID[i], NAME = ebsa$NAME[i], grid_km = grid_km,
             deep_abnj_area_km2 = domain, occupied_area_km2 = occupied,
             spatial_grid_coverage_pct = if (domain > 0) pmin(100, 100 * occupied / domain) else NA_real_)
  temp <- tempfile(tmpdir = cache_dir, fileext = ".rds")
  on.exit(unlink(temp))
  saveRDS(rows, temp)
  publish_checkpoint(temp, checkpoint)
  message(label, sprintf(" (done in %.1f s)", proc.time()[["elapsed"]] - started))
  rows
}))
geom_inventory <- sf::st_drop_geometry(ebsa)[c("GLOBAL_ID", "NAME")]
counts <- bind_rows(lapply(groups, function(d) {
  source_name <- toupper(trimws(d$source))
  data.frame(n_records = nrow(d), n_locations = length(unique(d$coordinates)),
             n_gbif = sum(source_name == "GBIF", na.rm = TRUE),
             n_obis = sum(source_name == "OBIS", na.rm = TRUE),
             n_species_records = sum(d$is_species),
             n_species = length(unique(d$aphia[d$is_species])),
             n_genera = count_names(d$genus), n_families = count_names(d$family),
             n_phyla = count_names(d$phylum))
}))
inventory <- bind_cols(geom_inventory, counts)
inventory$deep_abnj_area_km2 <- sp$deep_abnj_area_km2[sp$grid_km == 50]
inventory$QC_points_but_zero_domain_area <- inventory$n_records > 0 & inventory$deep_abnj_area_km2 == 0
write_result <- function(x, name) {
  write.table(x, file.path(result_dir, name), row.names = FALSE, sep = ";", dec = ".", na = "")
}
write_result(sp, "04_spatial_grid_coverage_long.csv")
effort <- inventory[inventory$deep_abnj_area_km2 > 0 & inventory$n_records > 0, ]
effort_metrics <- c("n_records", "n_locations")
effort_cor <- lapply(effort_metrics, function(col) {
  testable <- length(unique(effort[[col]])) >= 2L && length(unique(effort$n_species)) >= 2L
  if (!testable)
    return(data.frame(effort = col, n_ebsas = nrow(effort), spearman_rho = NA_real_, p_value = NA_real_))
  tst <- suppressWarnings(cor.test(effort[[col]], effort$n_species, method = "spearman", exact = FALSE))
  data.frame(effort = col, n_ebsas = nrow(effort), spearman_rho = unname(tst$estimate),
             p_value = tst$p.value)
})
write_result(do.call(rbind, effort_cor), "sampling_effort_spearman.csv")

# iNEXT uses incidences: at most one presence per species and unit.
# Twice the observed sample size is the configurable SC80 limit.
estimate_sc80 <- function(records, units, species_units_only, nboot) {
  detections <- unique(data.frame(unit = units[records$is_species],
                                  aphia = records$aphia[records$is_species]))
  n_units <- length(unique(if (species_units_only) detections$unit else units))
  incidence <- c(n_units, as.numeric(table(detections$aphia)))
  answer <- data.frame(sampling_units = n_units, observed_species = length(incidence) - 1L,
                       sample_coverage = NA_real_, max_sample_coverage = NA_real_,
                       eligible_SC80 = FALSE, standardized_richness_SC80 = NA_real_,
                       SC80_LCL = NA_real_, SC80_UCL = NA_real_, status = "insufficient_data")
  if (n_units < 2L || nrow(detections) == 0L) return(answer)
  limit <- floor(n_units * EXTRAPOLATION_MULTIPLIER)
  sizes <- iNEXT::estimateD(list(EBSA = incidence), q = 0, datatype = "incidence_freq",
                            base = "size", level = c(n_units, limit), nboot = 0)
  answer$sample_coverage <- sizes$SC[match(n_units, sizes$t)]
  answer$max_sample_coverage <- sizes$SC[match(limit, sizes$t)]
  if (!is.finite(answer$max_sample_coverage) || answer$max_sample_coverage < SC_TARGET) {
    answer$status <- "target_unreachable"
    return(answer)
  }
  fit <- iNEXT::estimateD(list(EBSA = incidence), q = 0, datatype = "incidence_freq",
                          base = "coverage", level = SC_TARGET, nboot = nboot, conf = 0.95)
  if (!nrow(fit) || !is.finite(fit$qD[1])) {
    answer$status <- "estimate_unavailable"
    return(answer)
  }
  if (is.finite(fit$t[1]) && fit$t[1] > limit + 1e-7) {
    answer$status <- "target_unreachable"
    return(answer)
  }
  answer$status <- tolower(fit$Method[1])
  answer$standardized_richness_SC80 <- fit$qD[1]
  answer$SC80_LCL <- fit$qD.LCL[1]
  answer$SC80_UCL <- fit$qD.UCL[1]
  answer$eligible_SC80 <- TRUE
  answer
}
variants <- c("A_all_benthos_units", "B_species_positive_units")
run_coverage <- function(nboot, coordinates_only = FALSE) {
  set.seed(SEED)
  bind_rows(lapply(seq_along(groups), function(i) {
    d <- groups[[i]]
    units <- list(coordinates = d$coordinates, grid_50km = grid_keys(d, 50000),
                  grid_75km = grid_keys(d, 75000))
    methods <- if (coordinates_only) "coordinates" else names(units)
    bind_rows(lapply(methods, function(method) {
      bind_rows(lapply(if (coordinates_only) variants[1] else variants, function(variant) {
        set.seed(SEED + 10L * i + 2L * match(method, names(units)) + match(variant, variants))
        data.frame(GLOBAL_ID = inventory$GLOBAL_ID[i], NAME = inventory$NAME[i],
                   sampling_method = method, unit_variant = variant,
                   estimate_sc80(d, units[[method]], variant == variants[2], nboot))
      }))
    }))
  }))
}
tx <- run_coverage(200)
sc <- tx[tx$unit_variant == variants[1], ]
coordinate_sc <- sc[sc$sampling_method == "coordinates", ]
bootstrap50 <- run_coverage(50, coordinates_only = TRUE)
compare_fields <- c("GLOBAL_ID", "standardized_richness_SC80", "SC80_LCL", "SC80_UCL", "status")
bootstrap <- merge(bootstrap50[compare_fields], coordinate_sc[compare_fields],
                   by = "GLOBAL_ID", suffixes = c("_50", "_200"))
bootstrap$CI_width_difference_200_minus_50 <-
  (bootstrap$SC80_UCL_200 - bootstrap$SC80_LCL_200) -
  (bootstrap$SC80_UCL_50 - bootstrap$SC80_LCL_50)
write_result(tx, "04_taxonomic_unit_definition_comparison_long.csv")
write_result(sc, "02_sampling_unit_sensitivity_full.csv")
write_result(bootstrap, "SC80_bootstrap_50_vs_200.csv")
thresholds <- c(2L, 10L, 20L)
write_result(data.frame(minimum_units = thresholds,
                        eligible_ebsas = vapply(thresholds, function(n) {
  sum(coordinate_sc$eligible_SC80 & coordinate_sc$sampling_units >= n)
}, integer(1))), "SC80_minimum_unit_sensitivity.csv")
inventory <- left_join(inventory,
                       select(coordinate_sc, -NAME, -sampling_method, -unit_variant),
                       by = "GLOBAL_ID")
write_result(inventory, "RQ1_FINAL_MASTER_TABLE.csv")
in_domain <- inventory$deep_abnj_area_km2 > 0
n_domain <- sum(in_domain)
n_data <- sum(in_domain & inventory$n_records > 0)
write_result(data.frame(input_records = input_count, valid_coordinates = sum(valid_coords),
                        records_after_depth_filter = depth_filtered_count,
                        abnj_records = nrow(occ), total_ebsas = nrow(inventory),
                        ebsas_in_domain = n_domain, ebsas_in_domain_with_data = n_data,
                        ebsas_in_domain_with_data_pct = if (n_domain) 100 * n_data / n_domain else NA_real_),
             "RQ1_key_indicators.csv")
out_dir <- file.path(result_dir, "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

export_plot <- function(p, basename, width = 10, height = 7) {
  ggsave(file.path(out_dir, paste0(basename, '.pdf')), plot = p,
         width = width, height = height, units = 'in', device = "pdf")
  ggsave(file.path(out_dir, paste0(basename, '.png')), plot = p,
         width = width, height = height, units = 'in', dpi = 300)
}
base_theme <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), plot.title.position = 'plot',
        legend.position = 'bottom')
method_levels <- c('coordinates','grid_50km','grid_75km')
method_labels <- c('Coordinates','50-km grid','75-km grid')

# F01: distribution across EBSAs with qualifying deep-sea ABNJ area.
sp1 <- sp %>% filter(!is.na(spatial_grid_coverage_pct), deep_abnj_area_km2 > 0) %>%
  mutate(grid = factor(grid_km, levels = c(50,75), labels = c('50-km grid','75-km grid')))
p1 <- ggplot(sp1, aes(x = grid, y = spatial_grid_coverage_pct, fill = grid)) +
  geom_boxplot(width = .45, outlier.shape = NA, alpha = .32) +
  geom_jitter(width = .12, height = 0, alpha = .6, size = 1.6) +
  scale_y_continuous(labels = function(x) paste0(x, '%'), limits = c(0,100)) +
  labs(title = 'Spatial grid coverage of deep-sea ABNJ within EBSAs',
       subtitle = 'Each point represents one EBSA; occupied cells are not surveyed seabed area',
       x = NULL, y = 'Qualifying deep-sea ABNJ area in occupied grid cells (%)') +
  guides(fill = 'none') + base_theme
if (nrow(sp1)) export_plot(p1, 'F01_spatial_grid_coverage', 8, 5.5)

# F02: coordinate-based eligible SC80, with bootstrap CI.
sc2 <- sc %>% filter(sampling_method == 'coordinates', eligible_SC80 %in% TRUE) %>%
  arrange(standardized_richness_SC80) %>%
  mutate(ebsa = factor(NAME, levels = unique(NAME)))

sc2 <- sc2 %>%
  mutate(
    NAME = ifelse(
      grepl("Abrolhos", NAME, ignore.case = TRUE),
      "Abrolhos Bank and Vitória-Trindade Chain",
      NAME
    ),
    # v2: number of sampling units (coordinates) in the label, so that estimates based on
    # few units (e.g. n = 3) are visible at once.
    ebsa_label = paste0(NAME, " (n = ", sampling_units, ")")
  ) %>%
  arrange(standardized_richness_SC80) %>%
  mutate(ebsa = factor(ebsa_label, levels = unique(ebsa_label)))

p2 <- ggplot(sc2, aes(x = standardized_richness_SC80, y = ebsa)) +
  geom_errorbarh(aes(xmin = SC80_LCL, xmax = SC80_UCL), height = .18, linewidth = .55) +
  geom_point(aes(shape = status), size = 2) +
  scale_shape_manual(values = c(rarefaction = 16, extrapolation = 1),
                     name = "SC80 by") +
  labs(title = 'Coverage-standardized species richness (SC80)',
       subtitle = 'Coordinates as sampling units; 95% bootstrap confidence intervals',
       x = 'Estimated species richness at 80% sample coverage', y = NULL) + base_theme
if (nrow(sc2)) export_plot(p2, 'F02_SC80_coordinates_CI', 10, 8)

# F03: paired comparisons ONLY for EBSAs eligible in all three definitions.
sc3 <- sc %>% filter(eligible_SC80 %in% TRUE, sampling_method %in% method_levels) %>%
  group_by(GLOBAL_ID) %>% filter(n_distinct(sampling_method) == 3L) %>% ungroup() %>%
  mutate(method = factor(sampling_method, levels = method_levels, labels = method_labels))
p3 <- ggplot(sc3, aes(x = method, y = standardized_richness_SC80, group = GLOBAL_ID)) +
  geom_line(alpha = .35, linewidth = .55) + geom_point(size = 1.7) +
  labs(title = 'Sensitivity of SC80 to sampling-unit definition',
       subtitle = paste(n_distinct(sc3$GLOBAL_ID), "EBSAs eligible under all three methods"),
       x = NULL, y = 'Estimated species richness at 80% sample coverage') + base_theme
if (nrow(sc3)) export_plot(p3, 'F03_SC80_sampling_unit_sensitivity', 8, 6)

# F04: compare taxonomic variants A/B, only pairs eligible under BOTH variants.
# Coordinates chosen for a transparent primary-method comparison.
tx4 <- tx %>% filter(sampling_method == 'coordinates') %>%
  select(GLOBAL_ID, unit_variant, standardized_richness_SC80) %>%
  pivot_wider(names_from = unit_variant, values_from = standardized_richness_SC80) %>%
  filter(!is.na(A_all_benthos_units), !is.na(B_species_positive_units))
p4 <- ggplot(tx4, aes(x = A_all_benthos_units, y = B_species_positive_units)) +
  geom_abline(slope = 1, intercept = 0, linetype = 'dashed', color = 'grey50') +
  geom_point(size = 2) + coord_equal() +
  labs(title = 'Sensitivity of SC80 to taxonomic sampling-unit inclusion criteria',
       subtitle = paste(nrow(tx4), "EBSAs eligible in both variants; coordinates"),
       x = 'Variant A: all benthos sampling units (SC80)',
       y = 'Variant B: units with accepted species records (SC80)') + base_theme
if (nrow(tx4)) export_plot(p4, 'F04_SC80_taxonomic_variant_sensitivity', 7.5, 7)


capture.output(sessionInfo(), file = file.path(result_dir, "sessionInfo.txt"))
