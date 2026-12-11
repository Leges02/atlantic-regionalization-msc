# RQ2: Benthic differentiation among Atlantic Seabed Areas.
# How do benthic diversity and community composition differ among Atlantic Seabed
# Areas characterized by distinct geomorphological and environmental conditions?
# H2: Benthic diversity and community composition are expected to differ among
# Atlantic Seabed Areas with contrasting environmental and geomorphological conditions.
# Based on RQ2_SBA_sensitivity_MIN1. The default minimum of two cells per
# species follows the thesis methods. Set it to 1 for the original sensitivity run.
# Benthos: atlantic_benthos.csv (comma or semicolon).
# Columns: aphiaID_accepted, taxonRank, species, genus, family, phylum,
# decimalLongitude, decimalLatitude, depth, source.
# taxonRank is used as rank because the CSV has no separate accepted rank.
# SBA: AtlanticSeabedAreas_WGS84.shp with companion files and original attributes.
# GEBCO_2026.nc: source raster for the upstream data preparation. RQ2 reads
# the prepared CSV and the SBA shapefile directly.

# R >= 4.2. Start: Rscript SCRIPT.R DATENORDNER [ERGEBNISORDNER]
# Without arguments, ./data and ./results/RQ2_H2 are used.
# The inputs and required R packages are listed in the script header.

# Working directory: set only if the folder exists (keeps the script portable).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L || any(args %in% c("-h", "--help"))) {
  cat("Aufruf: Rscript SCRIPT.R DATENORDNER [ERGEBNISORDNER]\n")
  cat("Without arguments: ./data and ./results/RQ2_H2. Inputs are listed in the script header.\n")
  quit(save = "no", status = if (length(args) > 2L) 2L else 0L)
}
in_data_folder <- length(args) == 0L && basename(getwd()) == "data" &&
  file.exists("atlantic_benthos.csv")
data_dir <- if (length(args) >= 1L) args[1] else if (in_data_folder) "." else "data"
project_dir <- if (in_data_folder) ".." else "."
result_dir <- if (length(args) >= 2L) args[2] else file.path(project_dir, "results", "RQ2_H2")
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

required_packages <- c(
  "data.table", "dplyr", "tidyr", "sf", "ggplot2", "vegan",
  "iNEXT", "Matrix", "scales"
)

missing_packages <- required_packages[!vapply(
  required_packages, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1)
)]

if (length(missing_packages) > 0) {
  stop(
    "Missing required R packages: ",
    paste(missing_packages, collapse = ", "),
    "\nInstall them first with:\ninstall.packages(c(",
    paste(sprintf('"%s"', missing_packages), collapse = ", "),
    "))"
  )
}

library(data.table)
library(dplyr)
library(tidyr)
library(sf)
library(ggplot2)
library(vegan)
library(iNEXT)
library(Matrix)
library(scales)

# ------------------------------------------------------------------------------
# USER SETTINGS — ADAPT PATHS IF NEEDED
# ------------------------------------------------------------------------------

# Example working directory used in the existing thesis workflow:


BENTHOS_FILE <- input("atlantic_benthos.csv")
SBA_SHP      <- input("AtlanticSeabedAreas_WGS84.shp")
OUTPUT_DIR   <- result_dir

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

# Analysis grid size: 100 km × 100 km in an equal-area CRS.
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

# NMDS / PERMANOVA settings
NMDS_K <- 2
NMDS_TRYMAX <- 100
N_PERMUTATIONS <- 999

# iNEXT bootstrap replicates. Increase to 100–200 for final publication-quality runs
# if computation time allows.
INEXT_NBOOT <- 50
RUN_INEXT <- FALSE  # TRUE also computes the optional iNEXT curves.

# Optional indicator-species analysis (can be computationally demanding).
RUN_INDICATOR_ANALYSIS <- FALSE

# Use spherical geometry for longitude/latitude operations.
sf_use_s2(TRUE)

# ==============================================================================
# 0A. HELPER FUNCTIONS
# ==============================================================================

analysis_started <- proc.time()[["elapsed"]]
stage_started <- analysis_started
stage_time <- function(seconds) {
  sprintf("%d min %02d s", floor(seconds / 60), floor(seconds %% 60))
}
progress_stage <- function(number, label) {
  now <- proc.time()[["elapsed"]]
  if (number > 1L)
    message("Previous step: ", stage_time(now - stage_started))
  stage_started <<- now
  message(sprintf("[%s] RQ2 · step %02d/14 · %s · total %s",
                  format(Sys.time(), "%H:%M:%S"), number, label,
                  stage_time(now - analysis_started)))
  flush.console()
}

safe_min <- function(x) {
  if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
}

safe_max <- function(x) {
  if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
}

safe_mean <- function(x) {
  if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
}

safe_median <- function(x) {
  if (all(is.na(x))) NA_real_ else median(x, na.rm = TRUE)
}

write_csv_semicolon <- function(x, filename) {
  fwrite(
    as.data.frame(x),
    file = file.path(OUTPUT_DIR, filename),
    sep = ";",
    quote = TRUE,
    na = "",
    bom = TRUE
  )
}

save_plot <- function(plot_object, filename, width = 10, height = 7, dpi = 300) {
  ggsave(
    filename = file.path(OUTPUT_DIR, filename),
    plot = plot_object,
    width = width,
    height = height,
    dpi = dpi
  )
}

# Pairwise PERMANOVA without requiring an additional package.
pairwise_permanova <- function(comm, groups, permutations = 999) {
  groups <- droplevels(as.factor(groups))
  combinations <- combn(levels(groups), 2, simplify = FALSE)

  results <- lapply(seq_along(combinations), function(i) {
    pair <- combinations[[i]]
    message(sprintf("Paarvergleich %d/%d · %s / %s",
                    i, length(combinations), pair[1L], pair[2L]))
    flush.console()
    idx <- groups %in% pair
    comm_sub <- comm[idx, , drop = FALSE]
    group_sub <- droplevels(groups[idx])

    # Remove taxa absent from both groups after subsetting.
    comm_sub <- comm_sub[, colSums(comm_sub) > 0, drop = FALSE]

    if (nrow(comm_sub) < 4 || any(table(group_sub) < 2) || nlevels(group_sub) < 2 || ncol(comm_sub) < 1) {
      return(data.frame(
        group1 = pair[1], group2 = pair[2],
        F = NA_real_, R2 = NA_real_, p = NA_real_
      ))
    }

    d <- vegan::vegdist(comm_sub, method = "jaccard", binary = TRUE)
    model <- vegan::adonis2(d ~ group_sub, permutations = permutations)

    data.frame(
      group1 = pair[1],
      group2 = pair[2],
      F = model$F[1],
      R2 = model$R2[1],
      p = model$`Pr(>F)`[1]
    )
  })

  out <- bind_rows(results)
  out$p_adj_BH <- p.adjust(out$p, method = "BH")
  out
}

# ==============================================================================
# 1. READ AND PREPARE INPUT DATA
# ==============================================================================

cat("\n============================================================\n")
progress_stage(1L, "Check inputs")
cat("============================================================\n")

# ------------------------------------------------------------------------------
# 1A. Read SBA polygons
# ------------------------------------------------------------------------------

cat("\nReading Atlantic Seabed Areas shapefile...\n")

sba <- st_read(SBA_SHP, quiet = TRUE) %>%
  st_make_valid()

required_sba_columns <- c(
  "DN", "area_km_2", "Descript", "Name", "TRI", "Depth", "Slope",
  "SedThick", "poc_flux", "O2", "Vel", "Sal", "Temp", "Phyc", "TPI"
)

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

cat(sprintf("SBA polygon features read: %d\n", nrow(sba)))
cat("SBA names:\n")
print(st_drop_geometry(sba) %>% select(DN, SBA, area_km_2, Descript))

write_csv_semicolon(
  st_drop_geometry(sba) %>%
    select(DN, SBA, area_km_2, Descript, TRI, Depth, Slope, SedThick,
           poc_flux, O2, Vel, Sal, Temp, Phyc, TPI),
  "00_SBA_attributes.csv"
)

# ------------------------------------------------------------------------------
# 1B. Read benthos dataset
# ------------------------------------------------------------------------------

message("Reading benthos CSV: ", normalizePath(BENTHOS_FILE, winslash = "/"))

benthos <- data.table::fread(
  BENTHOS_FILE, encoding = "UTF-8", dec = "auto", data.table = FALSE,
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

write_csv_semicolon(invalid_coordinates, "QC_invalid_coordinates.csv")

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

# AphiaID ↔ species-name lookup for later output.
taxon_lookup <- benthos_species %>%
  count(taxon_id, comparison_AphiaID, species, sort = TRUE, name = "n_records_name") %>%
  group_by(taxon_id) %>%
  slice_max(n_records_name, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(taxon_id, comparison_AphiaID, species)

# ------------------------------------------------------------------------------
# 1D. Convert benthos records to sf points
# ------------------------------------------------------------------------------

cat("\nConverting benthos records to sf points...\n")

benthos_sf <- benthos %>%
  as.data.frame() %>%
  st_as_sf(
    coords = c("decimalLongitude", "decimalLatitude"),
    crs = 4326,
    remove = FALSE
  )

cat(sprintf("sf points created: %d\n", nrow(benthos_sf)))

# ==============================================================================
# 2. SPATIAL JOIN: BENTHOS × SBA
# ==============================================================================

cat("\n============================================================\n")
progress_stage(2L, "Assign benthic data spatially")
cat("============================================================\n")

sba_join_fields <- sba %>%
  select(DN, SBA, area_km_2, Descript)

benthos_sba_joined <- st_join(
  benthos_sf,
  sba_join_fields,
  join = st_intersects,
  left = TRUE
)

benthos_sba_df_all <- st_drop_geometry(benthos_sba_joined)

# SBAs should be mutually exclusive. Points exactly on shared polygon boundaries can
# theoretically intersect >1 SBA. Save these cases for QC and retain one deterministic
# assignment (lowest DN) for analysis.
multiple_sba_assignments <- benthos_sba_df_all %>%
  filter(!is.na(DN)) %>%
  count(record_id, name = "n_sba_matches") %>%
  filter(n_sba_matches > 1) %>%
  left_join(
    benthos_sba_df_all %>%
      filter(!is.na(DN)) %>%
      select(record_id, decimalLongitude, decimalLatitude, DN, SBA),
    by = "record_id"
  ) %>%
  arrange(record_id, DN)

write_csv_semicolon(multiple_sba_assignments, "QC_points_with_multiple_SBA_matches.csv")

benthos_sba_df <- benthos_sba_df_all %>%
  arrange(record_id, DN) %>%
  group_by(record_id) %>%
  slice(1) %>%
  ungroup()

n_total <- n_distinct(benthos_sba_df$record_id)
n_inside_sba <- sum(!is.na(benthos_sba_df$SBA))
n_outside_sba <- sum(is.na(benthos_sba_df$SBA))

cat(sprintf("Benthos records total:       %d\n", n_total))
cat(sprintf(
  "Records assigned to an SBA: %d (%.1f%%)\n",
  n_inside_sba, 100 * n_inside_sba / n_total
))
cat(sprintf(
  "Records outside SBA areas:  %d (%.1f%%)\n",
  n_outside_sba, 100 * n_outside_sba / n_total
))
cat(sprintf(
  "Records with >1 SBA match:  %d\n",
  n_distinct(multiple_sba_assignments$record_id)
))

write_csv_semicolon(benthos_sba_df, "01_benthos_with_SBA.csv")

# Species-level joined subset.
benthos_sba_species <- benthos_sba_df %>%
  filter(
    !is.na(SBA),
    is_accepted_species
  ) %>%
  mutate(
    SBA = factor(SBA, levels = levels(sba$SBA)),
    taxon_id = paste0("Aphia_", as.integer(comparison_AphiaID))
  )

# ==============================================================================
# 3. RQ2A — DATA AND SAMPLING COVERAGE BY SBA
# ==============================================================================

cat("\n============================================================\n")
progress_stage(3L, "Sample coverage and species richness")
cat("============================================================\n")

# All records: useful for general data coverage.
sba_all_record_summary <- benthos_sba_df %>%
  filter(!is.na(SBA)) %>%
  group_by(DN, SBA, area_km_2) %>%
  summarise(
    n_records_all_taxonomic_levels = n_distinct(record_id),
    n_locations_all_taxonomic_levels = n_distinct(location_key),
    depth_min = safe_min(depth_m),
    depth_max = safe_max(depth_m),
    depth_median = safe_median(depth_m),
    depth_mean = safe_mean(depth_m),
    n_GBIF = sum(source == "GBIF", na.rm = TRUE),
    n_OBIS = sum(source == "OBIS", na.rm = TRUE),
    n_Benthic = sum(source == "Benthic", na.rm = TRUE),
    .groups = "drop"
  )

# Species-level data: use AphiaID as taxonomic identity.
sba_species_summary <- benthos_sba_species %>%
  group_by(DN, SBA, area_km_2) %>%
  summarise(
    n_species_records = n_distinct(record_id),
    n_species_locations = n_distinct(location_key),
    n_species = n_distinct(comparison_AphiaID),
    n_genera = n_distinct(genus[!is.na(genus) & genus != ""]),
    n_families = n_distinct(family[!is.na(family) & family != ""]),
    n_phyla = n_distinct(phylum[!is.na(phylum) & phylum != ""]),
    .groups = "drop"
  )

sba_attributes <- sba %>%
  st_drop_geometry() %>%
  select(
    DN, SBA, area_km_2, Descript,
    TRI, Depth, Slope, SedThick, poc_flux, O2, Vel, Sal, Temp, Phyc, TPI
  )

sba_summary <- sba_attributes %>%
  left_join(sba_all_record_summary, by = c("DN", "SBA", "area_km_2")) %>%
  left_join(sba_species_summary, by = c("DN", "SBA", "area_km_2")) %>%
  mutate(
    across(
      starts_with("n_"),
      ~ ifelse(is.na(.x), 0, .x)
    ),
    records_per_1000_km2 = ifelse(
      area_km_2 > 0,
      n_records_all_taxonomic_levels / area_km_2 * 1000,
      NA_real_
    ),
    sampled_locations_per_1000_km2 = ifelse(
      area_km_2 > 0,
      n_locations_all_taxonomic_levels / area_km_2 * 1000,
      NA_real_
    ),
    species_per_1000_km2 = ifelse(
      area_km_2 > 0,
      n_species / area_km_2 * 1000,
      NA_real_
    )
  ) %>%
  arrange(DN)

write_csv_semicolon(sba_summary, "02_SBA_dataset_and_richness_summary.csv")

# Full taxon list per SBA.
sba_species_list <- benthos_sba_species %>%
  group_by(
    DN, SBA, comparison_AphiaID, species, phylum, class, family, genus
  ) %>%
  summarise(
    n_records = n_distinct(record_id),
    n_locations = n_distinct(location_key),
    depth_min = safe_min(depth_m),
    depth_max = safe_max(depth_m),
    depth_median = safe_median(depth_m),
    .groups = "drop"
  ) %>%
  arrange(DN, desc(n_locations), species)

write_csv_semicolon(sba_species_list, "03_species_list_by_SBA.csv")

# Sampling effort vs raw observed richness at SBA level (descriptive only; n=9).
if (sum(sba_summary$n_species_locations > 0) >= 3) {
  sba_effort_richness_cor <- cor.test(
    sba_summary$n_species_locations,
    sba_summary$n_species,
    method = "spearman",
    exact = FALSE
  )

  effort_cor_output <- data.frame(
    variable_x = "n_species_locations",
    variable_y = "observed_n_species",
    spearman_rho = unname(sba_effort_richness_cor$estimate),
    p_value = sba_effort_richness_cor$p.value
  )

  write_csv_semicolon(effort_cor_output, "04_SBA_sampling_effort_vs_richness_spearman.csv")
}

# Figure: sampling locations and raw species richness by SBA.
p_sba_coverage <- sba_summary %>%
  select(SBA, n_species_locations, n_species) %>%
  pivot_longer(
    cols = c(n_species_locations, n_species),
    names_to = "metric",
    values_to = "value"
  ) %>%
  mutate(
    metric = recode(
      metric,
      n_species_locations = "Unique sampled locations",
      n_species = "Observed species richness"
    )
  ) %>%
  ggplot(aes(x = SBA, y = value, fill = metric)) +
  geom_col(position = "dodge") +
  scale_y_continuous(labels = comma) +
  labs(
    title = "Sampling coverage and observed species richness by Seabed Area",
    x = NULL,
    y = "Count",
    fill = NULL
  ) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

save_plot(p_sba_coverage, "Figure_01_SBA_coverage_and_raw_richness.png", 11, 7)

# ==============================================================================
# 4. CREATE 100-KM EQUAL-AREA ANALYSIS GRID
# ==============================================================================

cat("\n============================================================\n")
progress_stage(4L, "100-km-Raster erstellen")
cat("============================================================\n")

cat(sprintf("Grid resolution: %d km × %d km\n", GRID_SIZE_KM, GRID_SIZE_KM))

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

write_csv_semicolon(grid_sba_dominant, "05_grid_dominant_SBA_assignment.csv")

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

# Re-use the record-level SBA assignment already calculated from the original polygons.
point_grid_join <- point_grid_join %>%
  select(-any_of(c("DN", "SBA", "area_km_2", "Descript"))) %>%
  left_join(
    benthos_sba_df %>%
      select(record_id, DN_record = DN, SBA_record = SBA),
    by = "record_id"
  ) %>%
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

write_csv_semicolon(grid_cell_summary, "06_grid_cell_sampling_and_richness_summary.csv")

cat(sprintf("Sampled non-boundary grid cells: %d\n", nrow(grid_cell_summary)))
cat(sprintf(
  "Grid cells retained for community analysis: %d\n",
  sum(grid_cell_summary$retain_for_community)
))

# Figure: raw grid-cell richness by SBA.
p_grid_richness <- grid_cell_summary %>%
  filter(retain_for_community) %>%
  ggplot(aes(x = SBA_grid, y = n_species)) +
  geom_boxplot(outlier.alpha = 0.25) +
  geom_jitter(width = 0.15, alpha = 0.25, size = 1) +
  scale_y_continuous(labels = comma) +
  labs(
    title = sprintf("Observed species richness in %d-km grid cells", GRID_SIZE_KM),
    subtitle = "Descriptive only: richness remains affected by sampling effort",
    x = NULL,
    y = "Observed species per retained grid cell"
  ) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

save_plot(p_grid_richness, "Figure_02_grid_cell_raw_species_richness_by_SBA.png", 10, 7)

# ------------------------------------------------------------------------------
# 4C. Map sampling effort across the Atlantic
# ------------------------------------------------------------------------------

grid_map <- grid %>%
  left_join(
    grid_cell_summary %>% select(grid_id, n_records, n_locations, n_species),
    by = "grid_id"
  )

p_sampling_map <- ggplot() +
  geom_sf(
    data = grid_map %>% filter(!is.na(n_locations)),
    aes(fill = log10(n_locations + 1)),
    color = NA
  ) +
  geom_sf(data = sba_equal, fill = NA, color = "black", linewidth = 0.35) +
  scale_fill_viridis_c(
    name = "log10(locations + 1)",
    option = "C",
    na.value = "white"
  ) +
  labs(
    title = sprintf("Spatial sampling effort in %d-km equal-area grid cells", GRID_SIZE_KM)
  ) +
  theme_void()

save_plot(p_sampling_map, "Figure_03_Atlantic_sampling_effort_grid.png", 10, 9)

# ==============================================================================
# 5. RQ2B — SAMPLE COMPLETENESS / COVERAGE-STANDARDIZED RICHNESS
# ==============================================================================

cat("\n============================================================\n")
progress_stage(5L, "iNEXT per Seabed Area")
cat("============================================================\n")

# We treat unique coordinates as incidence sampling units. For each SBA, iNEXT gets:
# first element = number of sampling units (locations),
# remaining elements = number of locations in which each species occurred.
incidence_data <- benthos_sba_species %>%
  distinct(SBA, location_key, taxon_id)

inext_list <- list()
inext_taxon_frequency <- list()

for (s in levels(sba$SBA)) {
  d <- incidence_data %>% filter(SBA == s)

  if (n_distinct(d$location_key) < 2L) next

  n_sampling_units <- n_distinct(d$location_key)
  freq <- d %>%
    count(taxon_id, name = "incidence_frequency") %>%
    arrange(desc(incidence_frequency))

  # iNEXT incidence-frequency input: c(number of sampling units, species frequencies)
  inext_list[[s]] <- c(n_sampling_units, freq$incidence_frequency)

  inext_taxon_frequency[[s]] <- freq %>%
    mutate(
      SBA = s,
      n_sampling_units = n_sampling_units
    )
}

frequency_rows <- if (length(inext_taxon_frequency)) bind_rows(inext_taxon_frequency) else
  tibble::tibble(taxon_id = character(), incidence_frequency = integer(),
                SBA = character(), n_sampling_units = integer())
inext_frequency_table <- frequency_rows %>%
  left_join(taxon_lookup, by = "taxon_id") %>%
  select(SBA, taxon_id, comparison_AphiaID, species,
         incidence_frequency, n_sampling_units)

write_csv_semicolon(inext_frequency_table, "07_iNEXT_species_incidence_frequency_by_SBA.csv")

# Export input sizes before the expensive curves, so the failing SBA can be identified.
inext_qc <- data.frame(
  SBA = as.character(names(inext_list)),
  n_sampling_units = vapply(inext_list, function(x) x[1L], numeric(1)),
  n_taxa = lengths(inext_list) - 1L,
  total_incidences = vapply(inext_list, function(x) sum(x[-1L]), numeric(1)),
  status = rep(if (RUN_INEXT) "pending" else "disabled", length(inext_list)),
  detail = rep("", length(inext_list)), row.names = NULL
)
inext_qc_file <- "07b_iNEXT_input_and_status.csv"
write_csv_semicolon(inext_qc, inext_qc_file)

inext_results <- vector("list", length(inext_list))
if (length(inext_list)) {
  write_csv_semicolon(iNEXT::DataInfo(inext_list, datatype = "incidence_freq"),
                      "08_iNEXT_DataInfo_sample_coverage.csv")
}
if (RUN_INEXT) {
  set.seed(RANDOM_SEED)
  for (i in seq_along(inext_list)) {
    sba_name <- names(inext_list)[i]
    sba_started <- proc.time()[["elapsed"]]
    message(sprintf("iNEXT %d/%d · %s · %d Koordinaten, %d Arten",
                    i, length(inext_list), sba_name, inext_qc$n_sampling_units[i],
                    inext_qc$n_taxa[i]))
    flush.console()
    inext_qc$status[i] <- "running"
    write_csv_semicolon(inext_qc, inext_qc_file)
    invisible(gc())
    fit <- tryCatch(
      iNEXT::iNEXT(x = inext_list[i], q = 0, datatype = "incidence_freq",
                   se = TRUE, conf = 0.95, nboot = INEXT_NBOOT),
      error = function(e) e
    )
    if (inherits(fit, "error")) {
      inext_qc$status[i] <- "failed"
      inext_qc$detail[i] <- conditionMessage(fit)
      warning("iNEXT ", sba_name, ": ", inext_qc$detail[i], call. = FALSE, immediate. = TRUE)
    } else {
      inext_results[[i]] <- fit
      inext_qc$status[i] <- "completed"
    }
    rm(fit)
    message("iNEXT ", sba_name, " · ", inext_qc$status[i], " · ",
            stage_time(proc.time()[["elapsed"]] - sba_started))
    flush.console()
    write_csv_semicolon(inext_qc, inext_qc_file)
  }
}
completed <- Filter(Negate(is.null), inext_results)
if (length(completed)) {
  # Keep the iNEXT object structure for its plotting methods.
  inext_result <- completed[[1L]]
  for (field in names(inext_result$iNextEst)) {
    inext_result$iNextEst[[field]] <- bind_rows(lapply(completed, function(x) x$iNextEst[[field]]))
  }
  inext_result$DataInfo <- bind_rows(lapply(completed, function(x) x$DataInfo))
  inext_result$AsyEst <- bind_rows(lapply(completed, function(x) x$AsyEst))

  # Full estimates along rarefaction / extrapolation curves.
  inext_estimates <- inext_result$iNextEst$size_based
  write_csv_semicolon(inext_estimates, "09_iNEXT_rarefaction_extrapolation_estimates.csv")

  p_inext_size <- ggiNEXT(inext_result, type = 1) +
    labs(
      title = "Sample-size-based species rarefaction/extrapolation by SBA",
      x = "Number of sampled locations",
      y = "Species richness (q = 0)"
    ) +
    theme_bw()

  p_inext_completeness <- ggiNEXT(inext_result, type = 2) +
    labs(
      title = "Sample completeness by SBA",
      x = "Number of sampled locations",
      y = "Sample coverage"
    ) +
    theme_bw()

  p_inext_coverage <- ggiNEXT(inext_result, type = 3) +
    labs(
      title = "Coverage-based species richness by SBA",
      x = "Sample coverage",
      y = "Species richness (q = 0)"
    ) +
    theme_bw()

  save_plot(p_inext_size, "Figure_04_iNEXT_sample_size_rarefaction.png", 11, 8)
  save_plot(p_inext_completeness, "Figure_05_iNEXT_sample_completeness.png", 11, 8)
  save_plot(p_inext_coverage, "Figure_06_iNEXT_coverage_based_richness.png", 11, 8)
} else if (RUN_INEXT) {
  warning("No iNEXT curves available. See ", inext_qc_file, call. = FALSE)
}

# ==============================================================================
# 6. RQ2C — COMMUNITY MATRIX: GRID CELL × SPECIES PRESENCE/ABSENCE
# ==============================================================================

cat("\n============================================================\n")
progress_stage(6L, "Build presence-absence matrix")
cat("============================================================\n")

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
# Save prevalence information before constructing the matrix.
taxon_grid_prevalence <- community_long %>%
  count(taxon_id, name = "n_grid_cells") %>%
  left_join(taxon_lookup, by = "taxon_id") %>%
  arrange(desc(n_grid_cells))

write_csv_semicolon(taxon_grid_prevalence, "10_species_grid_cell_prevalence.csv")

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

# Sparse presence/absence matrix first, to minimize memory use.
community_sparse <- Matrix::sparseMatrix(
  i = match(community_long$grid_id, cell_levels),
  j = match(community_long$taxon_id, taxon_levels),
  x = 1,
  dims = c(length(cell_levels), length(taxon_levels)),
  dimnames = list(cell_levels, taxon_levels)
)

community_sparse[community_sparse > 0] <- 1

# Metadata aligned with rows of community matrix.
community_metadata <- retained_cells %>%
  filter(grid_id %in% cell_levels) %>%
  distinct(grid_id, .keep_all = TRUE) %>%
  arrange(match(grid_id, cell_levels))

stopifnot(identical(community_metadata$grid_id, rownames(community_sparse)))

# Save the long presence/absence form rather than a huge wide CSV.
community_long_output <- community_long %>%
  mutate(presence = 1L) %>%
  left_join(taxon_lookup, by = "taxon_id")

write_csv_semicolon(community_long_output, "11_community_matrix_long_presence_absence.csv")
write_csv_semicolon(community_metadata, "12_community_matrix_grid_metadata.csv")

# ==============================================================================
# 7. CONTROL MATRIX SIZE FOR DISTANCE-BASED ANALYSES
# ==============================================================================

cat("\n============================================================\n")
progress_stage(7L, "Select cells for community tests")
cat("============================================================\n")

# Distance matrices can become very large. If needed, use reproducible stratified
# sampling by SBA. This does NOT alter the descriptive coverage/richness outputs above.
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

write_csv_semicolon(
  community_metadata %>% mutate(selected_for_NMDS_PERMANOVA = grid_id %in% selected_ids),
  "13_cells_selected_for_NMDS_PERMANOVA.csv"
)

community_test_sparse <- community_sparse[selected_ids, , drop = FALSE]

write_csv_semicolon(
  community_metadata %>%
    group_by(SBA_grid) %>%
    summarise(retained = n(), selected = sum(grid_id %in% selected_ids), .groups = "drop"),
  "13b_SBA_sample_sizes.csv"
)

# Remove species absent after potential cell subsampling.
community_test_sparse <- community_test_sparse[
  , Matrix::colSums(community_test_sparse) > 0, drop = FALSE
]

metadata_test <- community_metadata %>%
  filter(grid_id %in% selected_ids) %>%
  arrange(match(grid_id, selected_ids))

community_test_sparse <- community_test_sparse[metadata_test$grid_id, , drop = FALSE]

cat(sprintf("Cells used for NMDS/PERMANOVA: %d\n", nrow(metadata_test)))
cat(sprintf("Species used for NMDS/PERMANOVA: %d\n", ncol(community_test_sparse)))

# Convert only the filtered/subsampled matrix to a standard matrix for vegan.
# If your computer runs out of memory here, increase GRID_SIZE_KM or lower
# MAX_CELLS_FOR_COMMUNITY_TESTS.
community_test <- as.matrix(community_test_sparse)
storage.mode(community_test) <- "numeric"

# Remove any zero-sum rows defensively.
nonempty_rows <- rowSums(community_test) > 0
community_test <- community_test[nonempty_rows, , drop = FALSE]
metadata_test <- metadata_test[nonempty_rows, , drop = FALSE]

# ==============================================================================
# 8. RQ2D — JACCARD DISSIMILARITY + NMDS
# ==============================================================================

cat("\n============================================================\n")
progress_stage(8L, "Jaccard distances and NMDS")
cat("============================================================\n")

cat("Calculating Jaccard dissimilarity...\n")
jaccard_dist <- vegan::vegdist(
  community_test,
  method = "jaccard",
  binary = TRUE
)

set.seed(RANDOM_SEED)
cat("Running NMDS...\n")

nmds <- vegan::metaMDS(
  jaccard_dist,
  k = NMDS_K,
  trymax = NMDS_TRYMAX,
  autotransform = FALSE,
  trace = 1
)

cat(sprintf("NMDS stress: %.4f\n", nmds$stress))

nmds_scores <- as.data.frame(vegan::scores(nmds, display = "sites")) %>%
  mutate(grid_id = rownames(.)) %>%
  left_join(metadata_test, by = "grid_id")

write_csv_semicolon(nmds_scores, "14_NMDS_site_scores.csv")

nmds_summary <- data.frame(
  k = NMDS_K,
  stress = nmds$stress,
  n_cells = nrow(community_test),
  n_species = ncol(community_test),
  distance = "Jaccard presence/absence"
)
write_csv_semicolon(nmds_summary, "15_NMDS_summary.csv")

# Plot with ellipses only where enough cells are available.
p_nmds <- ggplot(nmds_scores, aes(x = NMDS1, y = NMDS2, color = SBA_grid)) +
  geom_point(alpha = 0.65, size = 1.8) +
  stat_ellipse(
    aes(group = SBA_grid),
    type = "t",
    level = 0.80,
    linewidth = 0.7,
    na.rm = TRUE
  ) +
  labs(
    title = "Benthic community composition among Atlantic Seabed Areas",
    subtitle = sprintf(
      "NMDS of Jaccard presence/absence; stress = %.3f; %d-km grid",
      nmds$stress, GRID_SIZE_KM
    ),
    x = "NMDS1",
    y = "NMDS2",
    color = "Seabed Area"
  ) +
  theme_bw()

save_plot(p_nmds, "Figure_07_NMDS_Jaccard_by_SBA.png", 10, 8)

# ==============================================================================
# 9. RQ2E — GLOBAL PERMANOVA
# ==============================================================================

cat("\n============================================================\n")
progress_stage(9L, "Globale PERMANOVA")
cat("============================================================\n")

metadata_test$SBA_grid <- droplevels(as.factor(metadata_test$SBA_grid))
if (nlevels(metadata_test$SBA_grid) < 2L)
  stop("PERMANOVA requires at least two SBAs.")

# The distance object and metadata rows are aligned because both derive from the
# same ordered community_test matrix.
set.seed(RANDOM_SEED)
permanova <- vegan::adonis2(
  jaccard_dist ~ SBA_grid,
  data = metadata_test,
  permutations = N_PERMUTATIONS,
  by = "terms"
)

permanova_output <- as.data.frame(permanova) %>%
  tibble::rownames_to_column("term")

write_csv_semicolon(permanova_output, "16_PERMANOVA_global_SBA.csv")

cat("\nGlobal PERMANOVA result:\n")
print(permanova)

# ------------------------------------------------------------------------------
# 9B. Sensitivity analyses for PERMANOVA (v2)
# ------------------------------------------------------------------------------
# (a) Saturation: share of cell pairs without a shared species (Jaccard = 1). For very
#     species-poor cells almost every distance is ~1; NMDS and R2 are then of
#     limited value.
# (b) SBA effect after controlling for effort (log(1 + records)) as first term.
# (c) Permutations within 15° latitude bands (similar to RQ3/RQ4).
# (d) Only cells with >= MIN_SPECIES_SENS observed species (before the species filter).
MIN_SPECIES_SENS <- 10L
cell_xy <- sf::st_coordinates(sf::st_transform(sf::st_centroid(sf::st_geometry(grid)), 4326))
metadata_test$longitude   <- cell_xy[match(metadata_test$grid_id, grid$grid_id), 1]
metadata_test$latitude    <- cell_xy[match(metadata_test$grid_id, grid$grid_id), 2]
metadata_test$log_records <- log1p(metadata_test$n_records)
metadata_test$lat_band    <- factor(floor((metadata_test$latitude + 90) / 15))

write_csv_semicolon(data.frame(
  n_cells = nrow(community_test), n_species = ncol(community_test),
  mean_jaccard = mean(jaccard_dist),
  share_pairs_without_shared_species = mean(as.numeric(jaccard_dist) >= 1 - 1e-12),
  median_species_per_cell = median(rowSums(community_test))),
  "15b_Jaccard_saturation.csv")

tidy_adonis <- function(fit, label, n) {
  out <- as.data.frame(fit)
  data.frame(analysis = label, n_cells = n, term = rownames(out), R2 = out$R2,
             F = out$F, p = out[["Pr(>F)"]], row.names = NULL)
}
sens <- list()
set.seed(RANDOM_SEED)
sens$effort <- tidy_adonis(
  vegan::adonis2(jaccard_dist ~ log_records + SBA_grid, data = metadata_test,
                 permutations = N_PERMUTATIONS, by = "terms"),
  "effort_then_SBA", nrow(metadata_test))
band_tab <- table(metadata_test$lat_band, metadata_test$SBA_grid)
if (sum(rowSums(band_tab > 0) >= 2L) >= 2L) {
  ctrl <- permute::how(nperm = N_PERMUTATIONS, blocks = metadata_test$lat_band)
  set.seed(RANDOM_SEED)
  sens$lat <- tidy_adonis(
    vegan::adonis2(jaccard_dist ~ log_records + SBA_grid, data = metadata_test,
                   permutations = ctrl, by = "terms"),
    "effort_then_SBA_latitude_restricted", nrow(metadata_test))
}
keep_rich <- metadata_test$n_species >= MIN_SPECIES_SENS
meta_rich <- droplevels(metadata_test[keep_rich, , drop = FALSE])
if (nrow(meta_rich) >= 20L && all(table(meta_rich$SBA_grid) >= 2L)) {
  comm_rich <- community_test[keep_rich, , drop = FALSE]
  comm_rich <- comm_rich[rowSums(comm_rich) > 0, colSums(comm_rich) > 0, drop = FALSE]
  meta_rich <- meta_rich[match(rownames(comm_rich), meta_rich$grid_id), , drop = FALSE]
  d_rich <- vegan::vegdist(comm_rich, method = "jaccard", binary = TRUE)
  set.seed(RANDOM_SEED)
  sens$rich <- tidy_adonis(
    vegan::adonis2(d_rich ~ log_records + SBA_grid, data = meta_rich,
                   permutations = N_PERMUTATIONS, by = "terms"),
    paste0("cells_with_at_least_", MIN_SPECIES_SENS, "_species"), nrow(meta_rich))
  disp_rich <- vegan::permutest(vegan::betadisper(d_rich, meta_rich$SBA_grid, type = "median"),
                                permutations = N_PERMUTATIONS)
  sens$rich_disp <- data.frame(analysis = paste0("PERMDISP_cells_with_at_least_", MIN_SPECIES_SENS, "_species"),
                               n_cells = nrow(meta_rich), term = "SBA_grid", R2 = NA_real_,
                               F = disp_rich$tab[1, "F"], p = disp_rich$tab[1, "Pr(>F)"])
  nmds_rich <- tryCatch(vegan::metaMDS(d_rich, k = NMDS_K, trymax = NMDS_TRYMAX,
                                       autotransform = FALSE, trace = 0), error = function(e) NULL)
  if (!is.null(nmds_rich)) {
    sc_rich <- as.data.frame(vegan::scores(nmds_rich, display = "sites"))
    sc_rich$SBA_grid <- meta_rich$SBA_grid
    p_rich <- ggplot(sc_rich, aes(NMDS1, NMDS2, color = SBA_grid)) +
      geom_point(alpha = 0.7, size = 1.8) + theme_bw() +
      labs(title = paste0("NMDS (Jaccard), only cells with >= ", MIN_SPECIES_SENS, " Arten"),
           subtitle = sprintf("stress = %.3f; n = %d cells", nmds_rich$stress, nrow(sc_rich)),
           color = "Seabed Area")
    save_plot(p_rich, "Figure_07b_NMDS_Jaccard_min_species.png", 10, 8)
  }
}
sens_out <- do.call(rbind, unname(sens))
write_csv_semicolon(sens_out, "16b_PERMANOVA_sensitivity.csv")
cat("\nPERMANOVA sensitivity:\n"); print(sens_out)

# ==============================================================================
# 10. PERMDISP / BETADISPER — REQUIRED CHECK FOR PERMANOVA
# ==============================================================================

cat("\n============================================================\n")
progress_stage(10L, "PERMDISP")
cat("============================================================\n")

beta_disp <- vegan::betadisper(
  jaccard_dist,
  group = metadata_test$SBA_grid,
  type = "median",
  bias.adjust = TRUE
)

beta_anova <- anova(beta_disp)
set.seed(RANDOM_SEED)
beta_perm <- permutest(beta_disp, permutations = N_PERMUTATIONS)

beta_anova_output <- as.data.frame(beta_anova) %>%
  tibble::rownames_to_column("term")

beta_perm_output <- as.data.frame(beta_perm$tab) %>%
  tibble::rownames_to_column("term")

write_csv_semicolon(beta_anova_output, "17_betadisper_ANOVA.csv")
write_csv_semicolon(beta_perm_output, "18_betadisper_permutation_test.csv")

beta_distances <- data.frame(
  grid_id = rownames(community_test),
  SBA = metadata_test$SBA_grid,
  distance_to_group_centroid = beta_disp$distances
)
write_csv_semicolon(beta_distances, "19_betadisper_distances_to_centroid.csv")

# --- Sensitivity: Sørensen (binary Bray-Curtis) instead of Jaccard ---------------
sor_dist <- vegan::vegdist(community_test, method = "bray", binary = TRUE)
set.seed(RANDOM_SEED)
perm_sor <- vegan::adonis2(sor_dist ~ SBA_grid, data = metadata_test,
                           permutations = N_PERMUTATIONS, by = "terms")
set.seed(RANDOM_SEED)
disp_sor <- vegan::permutest(
  vegan::betadisper(sor_dist, metadata_test$SBA_grid, type = "median", bias.adjust = TRUE),
  permutations = N_PERMUTATIONS)
sor_out <- data.frame(
  index = c("Jaccard", "Sorensen"),
  PERMANOVA_R2 = c(permanova$R2[1], perm_sor$R2[1]),
  PERMANOVA_F  = c(permanova$F[1],  perm_sor$F[1]),
  PERMANOVA_p  = c(permanova$`Pr(>F)`[1], perm_sor$`Pr(>F)`[1]),
  PERMDISP_F   = c(beta_perm$tab$F[1], disp_sor$tab$F[1]),
  PERMDISP_p   = c(beta_perm$tab$`Pr(>F)`[1], disp_sor$tab$`Pr(>F)`[1]))
write_csv_semicolon(sor_out, "16c_PERMANOVA_PERMDISP_Jaccard_vs_Sorensen.csv")
print(sor_out)

cat("\nBetadisper permutation test:\n")
print(beta_perm)

p_beta <- ggplot(beta_distances, aes(x = SBA, y = distance_to_group_centroid)) +
  geom_boxplot(outlier.alpha = 0.25) +
  geom_jitter(width = 0.15, alpha = 0.20, size = 1) +
  labs(
    title = "Multivariate dispersion of benthic communities by SBA",
    x = NULL,
    y = "Distance to group spatial median (Jaccard space)"
  ) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

save_plot(p_beta, "Figure_08_multivariate_dispersion_by_SBA.png", 10, 7)

# ==============================================================================
# 11. PAIRWISE PERMANOVA
# ==============================================================================

cat("\n============================================================\n")
progress_stage(11L, "Paarweise PERMANOVA")
cat("============================================================\n")

# Run pairwise comparisons if the global SBA term is testable. We calculate them
# regardless of p-value for transparency, but interpretation should prioritize them
# only when the global result supports community differentiation.
set.seed(RANDOM_SEED)
pairwise_results <- pairwise_permanova(
  comm = community_test,
  groups = metadata_test$SBA_grid,
  permutations = N_PERMUTATIONS
)

write_csv_semicolon(pairwise_results, "20_PERMANOVA_pairwise_SBA_BH_adjusted.csv")

# ==============================================================================
# 12. SPECIES PREVALENCE / CHARACTERISTIC TAXA BY SBA
# ==============================================================================

cat("\n============================================================\n")
progress_stage(12L, "Species prevalence by SBA")
cat("============================================================\n")

# A transparent descriptive alternative to an abundance-based indicator analysis:
# proportion of retained grid cells within each SBA containing each species.
retained_presence <- community_long %>%
  inner_join(
    retained_cells %>% select(grid_id, SBA_grid),
    by = "grid_id"
  ) %>%
  distinct(grid_id, SBA_grid, taxon_id)

sba_n_cells <- retained_cells %>%
  count(SBA_grid, name = "n_cells_in_SBA")

species_prevalence_sba <- retained_presence %>%
  count(SBA_grid, taxon_id, name = "n_cells_with_species") %>%
  left_join(sba_n_cells, by = "SBA_grid") %>%
  mutate(
    prevalence = n_cells_with_species / n_cells_in_SBA
  ) %>%
  left_join(taxon_lookup, by = "taxon_id") %>%
  arrange(SBA_grid, desc(prevalence), desc(n_cells_with_species))

write_csv_semicolon(species_prevalence_sba, "21_species_prevalence_by_SBA.csv")

# Top 20 most spatially prevalent species in each SBA.
top_species_by_sba <- species_prevalence_sba %>%
  group_by(SBA_grid) %>%
  slice_max(order_by = prevalence, n = 20, with_ties = FALSE) %>%
  ungroup()

write_csv_semicolon(top_species_by_sba, "22_top20_prevalent_species_by_SBA.csv")

# ------------------------------------------------------------------------------
# 12A. Optional formal indicator-species analysis
# ------------------------------------------------------------------------------

if (RUN_INDICATOR_ANALYSIS) {
  if (!requireNamespace("indicspecies", quietly = TRUE)) {
    warning(
      "RUN_INDICATOR_ANALYSIS = TRUE but package 'indicspecies' is not installed. ",
      "Install it with install.packages('indicspecies')."
    )
  } else {
    cat("Running optional indicator-species analysis...\n")

    set.seed(RANDOM_SEED)
    indicator_result <- indicspecies::multipatt(
      community_test,
      metadata_test$SBA_grid,
      func = "IndVal.g",
      duleg = TRUE,
      control = permute::how(nperm = N_PERMUTATIONS)
    )

    indicator_table <- as.data.frame(indicator_result$sign) %>%
      tibble::rownames_to_column("taxon_id") %>%
      left_join(taxon_lookup, by = "taxon_id")

    write_csv_semicolon(indicator_table, "23_indicator_species_IndVal.csv")
  }
}

# ==============================================================================
# 13. SENSITIVITY / QUALITY-CONTROL TABLES
# ==============================================================================

cat("\n============================================================\n")
progress_stage(13L, "Quality control and sensitivity")
cat("============================================================\n")

# How many cells were lost because they cross SBA boundaries?
grid_qc <- grid %>%
  st_drop_geometry() %>%
  summarise(
    n_grid_cells_total = n(),
    n_cells_with_SBA_assignment = sum(!is.na(SBA)),
    n_boundary_cells_below_threshold = sum(boundary_cell %in% TRUE, na.rm = TRUE),
    min_required_dominant_SBA_fraction = MIN_SBA_AREA_FRACTION,
    grid_size_km = GRID_SIZE_KM
  )

write_csv_semicolon(grid_qc, "24_grid_QC_summary.csv")

# Sampling-filter retention by SBA.
cell_filter_summary <- grid_cell_summary %>%
  group_by(SBA_grid) %>%
  summarise(
    n_sampled_cells = n(),
    n_retained_cells = sum(retain_for_community),
    percent_retained = 100 * n_retained_cells / n_sampled_cells,
    median_locations_per_cell = median(n_locations),
    median_species_per_cell = median(n_species),
    .groups = "drop"
  )

write_csv_semicolon(cell_filter_summary, "25_grid_cell_filter_retention_by_SBA.csv")

# ==============================================================================
# 14. FINAL SUMMARY FOR CONSOLE / METHODS NOTES
# ==============================================================================

cat("\n============================================================\n")
progress_stage(14L, "H2 evaluation and summary")
# H2: summarize sampling, diversity and composition on their respective units.
# Alpha model uses the same selected 100-km cells as the community tests.
h2_cells <- metadata_test %>%
  mutate(log_records = log1p(n_records))
h2_by_sba <- grid_cell_summary %>%
  group_by(SBA_grid, .drop = FALSE) %>%
  summarise(
    n_sampled_cells = n(),
    n_cells_meeting_location_and_richness_thresholds = sum(retain_for_community),
    median_observed_species = safe_median(n_species),
    .groups = "drop"
  ) %>%
  left_join(h2_cells %>% count(SBA_grid, name = "n_cells_in_community_tests"),
            by = "SBA_grid") %>%
  mutate(n_cells_in_community_tests = coalesce(n_cells_in_community_tests, 0L))
write_csv_semicolon(h2_by_sba, "H2_01_SBA_sampling_and_diversity.csv")

# Marginal association with SBA after accounting for occurrence-record effort.
# The model uses observed richness before excluding locally rare species.
richness_null <- glm(n_species ~ log_records, family = quasipoisson(), data = h2_cells)
richness_sba <- glm(n_species ~ log_records + SBA_grid, family = quasipoisson(), data = h2_cells)
richness_test <- as.data.frame(anova(richness_null, richness_sba, test = "F"))
write_csv_semicolon(richness_test, "H2_02_richness_global_effort_adjusted.csv")
richness_coef <- as.data.frame(coef(summary(richness_sba))) %>%
  tibble::rownames_to_column("term") %>%
  mutate(richness_ratio = exp(Estimate))
write_csv_semicolon(richness_coef, "H2_03_richness_coefficients.csv")

# --- Sensitivity: negative binomial instead of quasi-Poisson ---------------------
nb_null <- MASS::glm.nb(n_species ~ log_records, data = h2_cells)
nb_sba  <- MASS::glm.nb(n_species ~ log_records + SBA_grid, data = h2_cells)
nb_test <- anova(nb_null, nb_sba)   # likelihood-ratio test
qp_disp <- summary(richness_sba)$dispersion
nb_out <- data.frame(
  model = c("quasi-Poisson", "negative binomial"),
  test = c("F test", "likelihood-ratio test"),
  statistic = c(richness_test$F[2], nb_test$`LR stat.`[2]),
  p = c(richness_test$`Pr(>F)`[2], nb_test$`Pr(Chi)`[2]),
  dispersion_or_theta = c(qp_disp, nb_sba$theta),
  AIC_NB = c(NA, AIC(nb_sba)))
coef_nb <- data.frame(term = names(coef(nb_sba)), ratio_NB = exp(coef(nb_sba)))
nb_out_coef <- merge(richness_coef[, c("term", "richness_ratio")], coef_nb, by = "term")
write_csv_semicolon(nb_out, "H2_04_richness_QP_vs_NB.csv")
write_csv_semicolon(nb_out_coef, "H2_05_richness_ratios_QP_vs_NB.csv")
print(nb_out); print(nb_out_coef)

# Compare SBA pools at SC = 0.80 only within the available iNEXT curve.
# Values are interpolated on the curve and are descriptive.
sc_target <- 0.80
coverage_curve <- if (length(completed)) inext_result$iNextEst$coverage_based else NULL
same_coverage <- bind_rows(lapply(levels(sba$SBA), function(sba_name) {
  curve <- if (is.null(coverage_curve)) NULL else
    coverage_curve[as.character(coverage_curve$Assemblage) == sba_name &
                     coverage_curve$Order.q == 0, , drop = FALSE]
  observed <- if (is.null(curve)) numeric() else curve$SC[curve$Method == "Observed"]
  fit <- data.frame(SBA = sba_name, target = sc_target,
                    observed_coverage = if (length(observed)) observed[1L] else NA_real_,
                    max_curve_coverage = NA_real_, richness = NA_real_,
                    CI_lower = NA_real_, CI_upper = NA_real_, status = "no_curve")
  if (is.null(curve) || !nrow(curve)) return(fit)
  curve <- curve[is.finite(curve$SC) & is.finite(curve$qD), , drop = FALSE]
  if (!nrow(curve)) return(fit)
  fit$max_curve_coverage <- max(curve$SC)
  if (sc_target < min(curve$SC) || sc_target > max(curve$SC)) {
    fit$status <- "outside_curve"
    return(fit)
  }
  interpolate <- function(y) {
    valid <- is.finite(y)
    exact <- which(valid & abs(curve$SC - sc_target) < 1e-12)
    if (length(exact)) return(y[exact[1L]])
    if (length(unique(curve$SC[valid])) < 2L) return(NA_real_)
    approx(curve$SC[valid], y[valid], xout = sc_target, ties = mean)$y
  }
  fit$richness <- interpolate(curve$qD)
  fit$CI_lower <- interpolate(curve$qD.LCL)
  fit$CI_upper <- interpolate(curve$qD.UCL)
  fit$status <- "estimated_from_curve"
  fit
}))
# v2: Without iNEXT curves (RUN_INEXT = FALSE) this file would be empty ("no_curve").
# The SC80 values of the thesis then come from RQ2_iNEXT_estimateD.R (SC80_by_SBA.csv).
if (RUN_INEXT) {
  write_csv_semicolon(same_coverage, "H2_04_SBA_richness_at_80_percent_coverage.csv")
} else {
  message("H2_04 skipped (RUN_INEXT = FALSE): for SC80 per SBA see RQ2_iNEXT_estimateD.R.")
}
if (any(is.finite(same_coverage$richness))) {
  p_sc80 <- ggplot(same_coverage, aes(x = SBA, y = richness)) +
    geom_point(na.rm = TRUE) +
    geom_errorbar(aes(ymin = CI_lower, ymax = CI_upper), width = 0.15, na.rm = TRUE) +
    labs(x = "Atlantic Seabed Area", y = "Estimated species richness at 80% coverage") +
    theme_bw()
  save_plot(p_sc80, "Figure_H2_SBA_richness_at_80_percent_coverage.png", 9, 6)
}

h2_tests <- data.frame(
  endpoint = c("Observed grid-cell richness adjusted for log(1 + records)",
               "Community composition (binary Jaccard)", "Multivariate dispersion"),
  test = c("Quasipoisson nested-model F test", "PERMANOVA", "PERMDISP"),
  n_cells = nrow(h2_cells),
  statistic = c(richness_test[2L, "F"], permanova_output$F[1L], beta_perm_output$F[1L]),
  p = c(richness_test[2L, "Pr(>F)"], permanova_output[["Pr(>F)"]][1L],
        beta_perm_output[["Pr(>F)"]][1L]),
  R2 = c(NA_real_, permanova_output$R2[1L], NA_real_)
)
write_csv_semicolon(h2_tests, "H2_00_global_results.csv")
writeLines(c(
  "RQ2: How do benthic diversity and community composition differ among Atlantic Seabed Areas",
  "characterized by distinct geomorphological and environmental conditions?",
  "H2: Benthic diversity and community composition are expected to differ among",
  "Atlantic Seabed Areas characterized by contrasting environmental and geomorphological conditions.",
  "",
  "Use the SBA source attributes (00_SBA_attributes.csv) to describe environmental context.",
  "The tests estimate associations with SBA membership. Effects of individual environmental",
  "predictors are addressed in RQ3.",
  "Read the richness model alongside coverage and sampling effort. Richness is observed",
  "species count in the selected 100-km cells, conditional on the sampling thresholds.",
  "SC80 is descriptive and derived by interpolation of available iNEXT curves.",
  "Read PERMANOVA R2 and p together with PERMDISP and NMDS stress.",
  "The tests use observational data. Spatial dependence and sampling differences can affect inference."
), file.path(OUTPUT_DIR, "H2_interpretation.txt"))

cat("============================================================\n")

cat(sprintf("SBA polygons:                         %d\n", nrow(sba)))
cat(sprintf("Benthos records analysed:             %d\n", n_total))
cat(sprintf("Records assigned to an SBA:           %d (%.1f%%)\n",
            n_inside_sba, 100 * n_inside_sba / n_total))
cat(sprintf("Species-level records inside SBAs:    %d\n", nrow(benthos_sba_species)))
cat(sprintf("Unique species inside SBAs:           %d\n",
            n_distinct(benthos_sba_species$comparison_AphiaID)))
cat(sprintf("Grid resolution:                      %d km\n", GRID_SIZE_KM))
cat(sprintf("Minimum locations per retained cell:  %d\n", MIN_LOCATIONS_PER_CELL))
cat(sprintf("Minimum species per retained cell:    %d\n", MIN_SPECIES_PER_CELL))
cat(sprintf("Minimum cells per species:            %d\n", MIN_CELLS_PER_SPECIES))
cat(sprintf("Sampled grid cells:                   %d\n", nrow(grid_cell_summary)))
cat(sprintf("Retained community grid cells:        %d\n",
            sum(grid_cell_summary$retain_for_community)))
cat(sprintf("Cells used for NMDS/PERMANOVA:        %d\n", nrow(metadata_test)))
cat(sprintf("Species used for NMDS/PERMANOVA:      %d\n", ncol(community_test)))
cat(sprintf("NMDS stress:                          %.4f\n", nmds$stress))

# Pull global PERMANOVA values where possible.
if ("SBA_grid" %in% rownames(permanova)) {
  cat(sprintf("Global PERMANOVA R2 (SBA):             %.4f\n", permanova["SBA_grid", "R2"]))
  cat(sprintf("Global PERMANOVA p-value:              %.4g\n", permanova["SBA_grid", "Pr(>F)"]))
}

cat("\nINTERPRETATION CHECKLIST:\n")
cat("1. First inspect 02_SBA_dataset_and_richness_summary.csv for unequal sampling.\n")
cat("2. Use iNEXT Figures 04–06 to assess sampling completeness before comparing richness.\n")
cat("3. Use NMDS Figure 07 to visualize community separation among SBAs.\n")
cat("4. Interpret PERMANOVA (16) together with betadisper (17–19).\n")
cat("5. If betadisper is significant, community dispersion differs among SBAs and the\n")
cat("   PERMANOVA result needs cautious interpretation.\n")
cat("6. Pairwise PERMANOVA p-values in file 20 are BH-corrected.\n")
cat("7. Do not interpret occurrence counts as biological abundance.\n")
cat("8. For the final thesis, repeat key analyses with an alternative grid size\n")
cat("   (e.g. 50 km or 150/200 km) as a spatial sensitivity analysis if feasible.\n")

cat("\nAll outputs were written to: ", normalizePath(OUTPUT_DIR), "\n", sep = "")
cat("============================================================\n")

capture.output(sessionInfo(), file = file.path(result_dir, "sessionInfo.txt"))

message("RQ2 completed · total run time: ", stage_time(proc.time()[["elapsed"]] - analysis_started))
