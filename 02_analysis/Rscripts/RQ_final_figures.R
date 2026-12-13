# ==============================================================================
# RQ_final_figures.R  -  all figures and tables for the thesis draft
# ==============================================================================
# Reads the result files of scripts RQ1 to RQ4 (v2) and creates
#   - maps (study area, data density, community cells, clusters)
#   - plots (choice of k, SBA x cluster, dbRDA, IRR, NMDS, SC80 per SBA, filter sensitivity)
#   - tables (CSV, directly transferable to Word/LaTeX)
# Each figure runs on its own: if an input is missing, it is skipped and
# listed at the end in INDEX.csv as "SKIPPED" with the reason.
#
# Start:   Rscript RQ_final_figures.R [PROJECT_FOLDER] [ONLY]
#          ONLY (optional): comma-separated figure names; only these steps run,
#          e.g. Fig_R3_IRR_forest,Fig_R3_dbRDA_marginal
# Standard: ~/masterthesis
#
# Expected folders (as in your scripts):
#   <ROOT>/RQ1/results/RQ1                 <ROOT>/RQ2/results/RQ2_H2
#   <ROOT>/RQ2/results/RQ2_iNEXT_SC80      <ROOT>/RQ3/results/RQ3 (500 m), RQ3_gap1000, RQ3_nofilter (optional)
#   <ROOT>/RQ4/results/RQ4 (500 m), RQ4_gap1000
#   shapefiles/benthos CSV in <ROOT>/RQ1/data, RQ2/data, RQ3/data, RQ4/data or <ROOT>/data
# Packages: ggplot2, dplyr, tidyr (required); sf (maps); data.table (data density, faster).
# All figure texts are in English (as the thesis).
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
ROOT <- if (length(args) >= 1L) args[1] else "~/masterthesis_final_version/02_analysis"
if (!dir.exists(ROOT)) stop("Project folder not found: ", ROOT, call. = FALSE)
ONLY <- if (length(args) >= 2L) trimws(strsplit(args[2], ",")[[1]]) else character(0)

# Which distance filter is the main analysis in the thesis? (500 or 1000)
PRIMARY_GAP <- 500
# Clusters with fewer cells per SBA are marked in the heatmap.
MIN_CELLS_HEATMAP <- 30

OUT <- file.path(ROOT, "figures_final")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

res <- function(rq, ...) file.path(ROOT, rq, "results", ...)
DIRS <- list(
  rq1      = res("RQ1", "RQ1"),
  rq2      = res("RQ2", "RQ2_H2"),
  inext    = res("RQ2", "RQ2_iNEXT_SC80"),
  rq3      = res("RQ3", if (PRIMARY_GAP == 1000) "RQ3_gap1000" else "RQ3"),
  rq4      = res("RQ4", if (PRIMARY_GAP == 1000) "RQ4_gap1000" else "RQ4")
)
# Runs for comparing the distance filters (missing ones are left out).
GAP_LABELS <- c("No filter (v1)", "Gap \u2264 500 m", "Gap \u2264 1000 m")
GAP_RUNS_RQ3 <- setNames(list(res("RQ3", "RQ3_nofilter"), res("RQ3", "RQ3"), res("RQ3", "RQ3_gap1000")), GAP_LABELS)
GAP_RUNS_RQ4 <- setNames(list(res("RQ4", "RQ4_nofilter"), res("RQ4", "RQ4"), res("RQ4", "RQ4_gap1000")), GAP_LABELS)
DATA_DIRS <- c(file.path(ROOT, c("RQ1", "RQ2", "RQ3", "RQ4"), "data"), file.path(ROOT, "data"))

suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr) })
HAS_SF <- requireNamespace("sf", quietly = TRUE)
HAS_DT <- requireNamespace("data.table", quietly = TRUE)

# ---- Colours (validated, colour-blind-safe order; colour follows the entity) ----
PAL8 <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948")
SBA_LEVELS <- paste("SBA", as.character(utils::as.roman(1:9)))
# SBA original colours from Schumacher et al. (2022), PANGAEA 10.1594/PANGAEA.946690
# (field ColCode in the SBA dataset) - identical to ArcGIS/Affinity (04_maps)
SBA_COL <- setNames(c("#486F37", "#982F2F", "#4E8DE4", "#D3AD13", "#0B17F9",
                      "#80ACB8", "#73E2E7", "#A6C386", "#D8FBD8"), SBA_LEVELS)
# Environmental clusters C1-C4 (C1 brown, so that it does not look like SBA IV)
CLUSTER_COL <- c("#8C510A", "#eda100", "#e87ba4", "#1baf7a")
INK <- "#0b0b0b"; INK2 <- "#52514e"; GRID <- "#e6e5e1"
SEQ_LOW <- "#eaf2fb"; SEQ_HIGH <- "#1f4e8c"

theme_thesis <- function(base = 9) {   # 9 pt at print size: axes approx. 7 pt, never below 6 pt
  theme_minimal(base_size = base) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
          plot.title.position = "plot", legend.position = "bottom",
          axis.text = element_text(colour = INK2), axis.title = element_text(colour = INK),
          strip.text = element_text(face = "bold", hjust = 0, colour = INK),
          plot.background = element_rect(fill = "white", colour = NA))
}

# ---- Hilfsfunktionen ----------------------------------------------------------
LOG <- data.frame(item = character(), status = character(), note = character(),
                  stringsAsFactors = FALSE)
step <- function(item, expr) {
  if (length(ONLY) && !any(vapply(ONLY, grepl, logical(1), x = item, fixed = TRUE))) return(invisible(NULL))
  r <- tryCatch({ force(expr); list(ok = TRUE, note = "") },
                error = function(e) list(ok = FALSE, note = conditionMessage(e)))
  LOG[nrow(LOG) + 1L, ] <<- list(item, if (r$ok) "OK" else "SKIPPED", r$note)
  message(sprintf("[%-8s] %s %s", if (r$ok) "OK" else "SKIPPED", item,
                  if (r$ok) "" else paste0("- ", r$note)))
}
need <- function(path) {
  if (!file.exists(path)) stop("input missing: ", path, call. = FALSE)
  path
}
need_pkg <- function(pkg) if (!requireNamespace(pkg, quietly = TRUE))
  stop("package missing: ", pkg, call. = FALSE)
rd <- function(path) {  # comma or semicolon, BOM- and encoding-safe, names unchanged
  need(path)
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  lines <- iconv(lines, "UTF-8", "UTF-8", sub = "")        # remove invalid bytes
  lines[1] <- sub("^\ufeff", "", lines[1])
  sep <- if (grepl(";", lines[1], fixed = TRUE)) ";" else ","
  x <- read.csv(text = lines, sep = sep, check.names = FALSE, stringsAsFactors = FALSE,
                encoding = "UTF-8")
  if (identical(names(x)[1], "") || is.na(names(x)[1])) names(x)[1] <- "term"
  x
}
# Repair double-encoded names (e.g. "GuinÃ©e") from the shapefile.
fix_mojibake <- function(x) {
  vapply(x, function(s) {
    if (is.na(s) || !grepl("\u00c3|\u00c2", s)) return(s)
    y <- tryCatch(iconv(s, "UTF-8", "latin1"), error = function(e) NA_character_)
    if (is.na(y)) return(s)
    Encoding(y) <- "UTF-8"
    if (validUTF8(y)) gsub("\u00a0", " ", y) else s
  }, character(1), USE.NAMES = FALSE)
}
# Export at print size: width = share of the LaTeX text width (16 cm) at which the
# figure is included in the thesis. So nothing is scaled down any more and the
# font size in the plot is the font size in print (at least 6 pt).
TEXT_W_CM <- 16
PRINT_FRAC <- c(Fig_R2_SC80_by_SBA = 0.8, Fig_R3_IRR_forest = 0.8, Fig_R3_gap_cells = 0.75,
                Fig_R4_k_selection = 0.75, Fig_R4_SBA_cluster_heatmap = 0.95)
PRINT_H_CM <- c(Fig_R3_dbRDA_marginal = 7.5, Fig_R4_k_selection = 5, Fig_R2_NMDS_zoom = 8.5,
                Fig_R4_SBA_cluster_heatmap = 9.5)
save_fig <- function(p, name, w, h) {
  fr <- if (name %in% names(PRINT_FRAC)) PRINT_FRAC[[name]] else 1
  W <- TEXT_W_CM * fr
  H <- if (name %in% names(PRINT_H_CM)) PRINT_H_CM[[name]] else W * h / w
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = W, height = H, units = "cm",
         dpi = 600, bg = "white")
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = W, height = H, units = "cm",
         device = if (capabilities("cairo")) cairo_pdf else "pdf")
}
write_tab <- function(x, name) {
  write.csv(x, file.path(OUT, paste0(name, ".csv")), row.names = FALSE, na = "",
            fileEncoding = "UTF-8")
}
fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
sba_factor <- function(x) factor(x, levels = SBA_LEVELS)
pred_labels <- c(gebco_mean_bottom_depth_m = "Depth", temperature_C = "Temperature",
                 oxygen_umol_kg = "Oxygen", log10_poc_flux = "log10(POC flux)",
                 log1p_slope = "log(1 + slope)", local_relief_mean_m = "Local relief")

find_data <- function(...) {
  for (d in DATA_DIRS) for (f in c(...)) {
    p <- file.path(d, f); if (file.exists(p)) return(p)
  }
  NULL
}

# ---- Geodata (only if sf is available) ----------------------------------------
CACHE <- new.env()
read_sf_file <- function(..., label, wkt = NULL) {
  need_pkg("sf")
  p <- find_data(...)
  if (is.null(p)) stop(label, " not found in: ", paste(DATA_DIRS, collapse = ", "), call. = FALSE)
  suppressMessages(sf::sf_use_s2(FALSE))
  x <- if (is.null(wkt)) sf::st_read(p, quiet = TRUE) else sf::st_read(p, quiet = TRUE, wkt_filter = wkt)
  if (is.na(sf::st_crs(x))) stop("CRS missing: ", p, call. = FALSE)
  sf::st_transform(sf::st_make_valid(x), 4326)
}
get_sba <- function() {
  if (is.null(CACHE$sba)) {
    x <- read_sf_file("AtlanticSeabedAreas_WGS84.shp", label = "SBA shapefile")
    x$SBA <- sba_factor(x$Name)
    CACHE$sba <- x
  }
  CACHE$sba
}
get_ebsa <- function() {
  if (is.null(CACHE$ebsa))
    CACHE$ebsa <- read_sf_file("EBSA_Atlantic_2026.shp", "Atlantic_EBSA.gpkg", label = "EBSA layer")
  CACHE$ebsa
}
get_limits <- function() {
  if (is.null(CACHE$lim)) {
    atl <- tryCatch(read_sf_file("atlantic_polygon.shp", label = "Atlantic polygon"),
                    error = function(e) NULL)
    b <- if (!is.null(atl)) sf::st_bbox(atl) else sf::st_bbox(get_sba())
    CACHE$atl <- atl
    CACHE$lim <- list(x = c(b[["xmin"]], b[["xmax"]]), y = c(b[["ymin"]], b[["ymax"]]))
  }
  CACHE$lim
}
get_background <- function() {  # Land + EEZ (Union), optional
  if (!is.null(CACHE$bg_done)) return(CACHE$bg)
  CACHE$bg_done <- TRUE
  CACHE$bg <- tryCatch({
    lim <- get_limits()
    message("  loading background map (EEZ/land, map extent only; can take 1-2 minutes)")
    bb <- sf::st_bbox(c(xmin = lim$x[1] - 2, xmax = lim$x[2] + 2,
                        ymin = lim$y[1] - 2, ymax = lim$y[2] + 2), crs = sf::st_crs(4326))
    x <- read_sf_file("EEZ_land_union_v4_202410.shp", "EEZ.gpkg", label = "EEZ/land layer",
                      wkt = sf::st_as_text(sf::st_as_sfc(bb)))
    g <- suppressWarnings(sf::st_crop(sf::st_geometry(x), bb))
    sf::st_simplify(g, dTolerance = 0.05)
  }, error = function(e) { message("  (no background: ", conditionMessage(e), ")"); NULL })
  CACHE$bg
}
map_base <- function() {
  lim <- get_limits(); bg <- get_background()
  p <- ggplot()
  if (!is.null(bg))
    p <- p + geom_sf(data = bg, fill = "#e3e2dd", colour = "#c9c8c2", linewidth = 0.15)
  list(plot = p, lim = lim)
}
map_theme <- function() {
  theme_thesis() + theme(panel.grid.major = element_line(colour = "#ecebe7", linewidth = 0.25),
                         axis.title = element_blank())
}

# ==============================================================================
# 1. METHODS: Untersuchungsgebiet
# ==============================================================================
step("Fig_M1_study_area_map", {
  need_pkg("sf")
  sba <- get_sba(); ebsa <- get_ebsa(); b <- map_base()
  sba_u <- sba |> group_by(SBA) |> summarise(geometry = sf::st_union(geometry), .groups = "drop")
  lab <- suppressWarnings(sf::st_coordinates(sf::st_point_on_surface(sba_u)))
  lab <- data.frame(X = lab[, 1], Y = lab[, 2], lab = sub("SBA ", "", as.character(sba_u$SBA)))
  p <- b$plot +
    geom_sf(data = sba_u, aes(fill = SBA), colour = "white", linewidth = 0.2, alpha = 0.85) +
    geom_sf(data = ebsa, aes(colour = "EBSA boundary"), fill = NA, linewidth = 0.3) +
    geom_label(data = lab, aes(X, Y, label = lab), size = 3, fontface = "bold",
               label.size = 0, alpha = 0.85, label.padding = unit(0.12, "lines"), colour = INK) +
    scale_fill_manual(values = SBA_COL, name = "Atlantic Seabed Area", drop = FALSE) +
    scale_colour_manual(values = c("EBSA boundary" = INK), name = NULL) +
    coord_sf(xlim = b$lim$x, ylim = b$lim$y, expand = FALSE) + map_theme() +
    guides(fill = guide_legend(nrow = 2, order = 1), colour = guide_legend(order = 2))
  save_fig(p, "Fig_M1_study_area_map", 9, 7.5)
})

# ==============================================================================
# 2. RESULTS 1.9.1: data density, depth and source distribution
# ==============================================================================
read_benthos_min <- function() {
  if (!is.null(CACHE$benthos)) return(CACHE$benthos)
  p <- find_data("atlantic_benthos.csv")
  if (is.null(p)) stop("atlantic_benthos.csv not found", call. = FALSE)
  cols <- c("decimalLongitude", "decimalLatitude", "gebco_depth", "source")
  if (HAS_DT) {
    hdr <- names(data.table::fread(p, nrows = 0L))
    x <- data.table::fread(p, select = intersect(cols, hdr), encoding = "UTF-8", data.table = FALSE)
  } else x <- read.csv(p)[, cols[cols %in% names(read.csv(p, nrows = 1))], drop = FALSE]
  CACHE$benthos <- x
  x
}
step("Fig_R1_data_density_map", {
  x <- read_benthos_min()
  if ("gebco_depth" %in% names(x)) x <- x[is.finite(x$gebco_depth) & x$gebco_depth >= 500, ]
  x <- x[is.finite(x$decimalLongitude) & is.finite(x$decimalLatitude), ]
  bin <- 2
  d <- x |> mutate(lon = floor(decimalLongitude / bin) * bin + bin / 2,
                   lat = floor(decimalLatitude / bin) * bin + bin / 2) |>
    count(lon, lat) |> mutate(l10 = log10(n))
  brks <- seq(0, ceiling(max(d$l10)))
  b <- if (HAS_SF) map_base() else list(plot = ggplot(), lim = list(x = range(d$lon), y = range(d$lat)))
  p <- b$plot +
    geom_tile(data = d, aes(lon, lat, fill = l10), width = bin, height = bin) +
    scale_fill_gradient(low = SEQ_LOW, high = SEQ_HIGH, breaks = brks,
                        labels = function(v) format(10^v, big.mark = ",", scientific = FALSE),
                        name = "Records per 2° cell", guide = guide_colourbar(barwidth = 12)) +
    (if (HAS_SF) coord_sf(xlim = b$lim$x, ylim = b$lim$y, expand = FALSE)
     else coord_quickmap(xlim = b$lim$x, ylim = b$lim$y, expand = FALSE)) + map_theme()
  save_fig(p, "Fig_R1_data_density_map", 9, 7)
})
step("Fig_R1_depth_by_source", {
  x <- read_benthos_min()
  if (!all(c("gebco_depth", "source") %in% names(x))) stop("columns gebco_depth/source missing")
  x <- x[is.finite(x$gebco_depth) & x$gebco_depth >= 500, ]
  x$source <- toupper(trimws(x$source))
  x$source <- ifelse(x$source %in% c("GBIF", "OBIS"), x$source, "Other")
  lv <- c("GBIF", "OBIS", "Other")
  x$source <- factor(x$source, levels = lv)
  cols <- setNames(c(PAL8[1], PAL8[2], "#8d8c85"), lv)
  p <- ggplot(x, aes(gebco_depth, fill = source)) +
    geom_histogram(binwidth = 250, boundary = 500, colour = "white", linewidth = 0.15) +
    scale_fill_manual(values = cols, name = "Source", drop = TRUE) +
    scale_y_continuous(labels = scales::label_comma(), expand = expansion(mult = c(0, 0.05))) +
    labs(x = "GEBCO depth at record location (m)", y = "Records") + theme_thesis()
  save_fig(p, "Fig_R1_depth_by_source", 8, 5)
})

# ==============================================================================
# 3. RQ1: EBSA overview table (appendix)
# ==============================================================================
step("Table_A1_EBSA_overview", {
  m <- rd(file.path(DIRS$rq1, "RQ1_FINAL_MASTER_TABLE.csv"))
  g <- rd(file.path(DIRS$rq1, "04_spatial_grid_coverage_long.csv")) |>
    select(GLOBAL_ID, grid_km, spatial_grid_coverage_pct) |>
    pivot_wider(names_from = grid_km, values_from = spatial_grid_coverage_pct,
                names_prefix = "grid_coverage_pct_")
  t <- m |> filter(deep_abnj_area_km2 > 0) |> left_join(g, by = "GLOBAL_ID") |>
    arrange(desc(deep_abnj_area_km2)) |>
    transmute(EBSA = fix_mojibake(NAME), ID = GLOBAL_ID,
              deep_ABNJ_area_km2 = round(deep_abnj_area_km2),
              records = n_records, locations = n_locations, species = n_species,
              sampling_units = sampling_units,
              sample_coverage = round(sample_coverage, 2),
              SC80_richness = round(standardized_richness_SC80, 1),
              SC80_CI = ifelse(is.na(SC80_LCL), "",
                               sprintf("%.1f-%.1f", SC80_LCL, SC80_UCL)),
              SC80_method = status,
              grid_coverage_50km_pct = round(grid_coverage_pct_50, 1),
              grid_coverage_75km_pct = round(grid_coverage_pct_75, 1))
  write_tab(t, "Table_A1_EBSA_overview")
})

# ==============================================================================
# 4. RQ2
# ==============================================================================
step("Fig_R2_NMDS_zoom", {
  n <- rd(file.path(DIRS$rq2, "14_NMDS_site_scores.csv"))
  n$SBA_grid <- sba_factor(n$SBA_grid)
  q1 <- quantile(n$NMDS1, c(0.025, 0.975)); q2 <- quantile(n$NMDS2, c(0.025, 0.975))
  central <- n$NMDS1 >= q1[1] & n$NMDS1 <= q1[2] & n$NMDS2 >= q2[1] & n$NMDS2 <= q2[2]
  lab_a <- sprintf("All cells (n = %d)", nrow(n))
  lab_b <- sprintf("Central 95 %% of each axis (n = %d)", sum(central))
  d <- bind_rows(mutate(n, panel = lab_a), mutate(n[central, ], panel = lab_b))
  d$panel <- factor(d$panel, levels = c(lab_a, lab_b))
  stress <- tryCatch(rd(file.path(DIRS$rq2, "15_NMDS_summary.csv"))$stress[1], error = function(e) NA)
  p <- ggplot(d, aes(NMDS1, NMDS2, colour = SBA_grid)) +
    geom_point(alpha = 0.7, size = 1.5) +
    facet_wrap(~panel, scales = "free") +
    scale_colour_manual(values = SBA_COL, name = "Atlantic Seabed Area", drop = TRUE) +
    labs(caption = if (is.finite(stress)) sprintf("Binary Jaccard NMDS, stress = %.3f", stress) else NULL) +
    guides(colour = guide_legend(nrow = 2, override.aes = list(alpha = 1, size = 2.5))) +
    theme_thesis() + theme(plot.margin = margin(5, 15, 5, 5))
  save_fig(p, "Fig_R2_NMDS_zoom", 11, 5.2)
})
step("Fig_R2_SC80_by_SBA", {
  s <- rd(file.path(need(DIRS$inext), "SC80_by_SBA.csv"))
  s$SBA <- sba_factor(s$SBA)
  est <- s |> filter(status == "estimated") |>
    mutate(label = sprintf("%s (n = %d)", SBA, units))
  est$label <- factor(est$label, levels = est$label[order(est$richness)])
  miss <- s |> filter(status != "estimated")
  cap <- if (nrow(miss)) paste0("SC80 not reachable within 2x sample size: ",
                                paste(miss$SBA, collapse = ", ")) else NULL
  p <- ggplot(est, aes(richness, label)) +
    geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper), height = 0.25, linewidth = 0.55, colour = INK2) +
    geom_point(aes(colour = SBA), size = 3) +
    scale_colour_manual(values = SBA_COL, guide = "none") +
    labs(x = "Species richness at 80 % sample coverage (95 % CI)",
         y = NULL, caption = cap) + theme_thesis()
  save_fig(p, "Fig_R2_SC80_by_SBA", 8, 5)
  out <- s |> transmute(SBA, sampling_units = units, observed_species = species,
                        observed_coverage = round(observed_coverage, 3),
                        SC80_richness = round(richness, 1),
                        SC80_CI = ifelse(is.na(CI_lower), "", sprintf("%.1f-%.1f", CI_lower, CI_upper)),
                        status)
  write_tab(out, "Table_1_2_SC80_by_SBA")
})
step("Table_RQ2_PERMANOVA_summary", {
  g <- rd(file.path(DIRS$rq2, "16_PERMANOVA_global_SBA.csv"))
  gl <- g[g$term == "SBA_grid", ]
  rows <- list(data.frame(analysis = "SBA (global PERMANOVA, Jaccard)", n_cells = g$Df[g$term == "Total"] + 1,
                          R2 = gl$R2, F = gl$F, p = gl[["Pr(>F)"]]))
  bd <- tryCatch(rd(file.path(DIRS$rq2, "18_betadisper_permutation_test.csv")), error = function(e) NULL)
  if (!is.null(bd)) rows[[2]] <- data.frame(analysis = "PERMDISP (SBA)", n_cells = NA, R2 = NA,
                                            F = bd$F[1], p = bd[["Pr(>F)"]][1])
  s <- tryCatch(rd(file.path(DIRS$rq2, "16b_PERMANOVA_sensitivity.csv")), error = function(e) NULL)
  if (!is.null(s)) {
    s <- s[s$term == "SBA_grid", ]
    rows[[3]] <- data.frame(analysis = s$analysis, n_cells = s$n_cells, R2 = s$R2, F = s$F, p = s$p)
  } else message("  (16b_PERMANOVA_sensitivity.csv fehlt: RQ2-Neulauf ausstehend)")
  sat <- tryCatch(rd(file.path(DIRS$rq2, "15b_Jaccard_saturation.csv")), error = function(e) NULL)
  t <- bind_rows(rows)
  t <- t |> mutate(across(c(R2, F), ~ round(.x, 3)), p = fmt_p(p))
  write_tab(t, "Table_RQ2_PERMANOVA_summary")
  if (!is.null(sat)) write_tab(sat, "Table_RQ2_Jaccard_saturation")
})

# ==============================================================================
# 5. RQ2/RQ3: community cells on the map
# ==============================================================================
step("Fig_R3_cells_map_and_table", {
  need_pkg("sf")
  all_c <- rd(file.path(DIRS$rq3, "01_RQ3_grid_environment_metadata.csv"))
  used  <- rd(file.path(DIRS$rq3, "all_matched_01_analysis_cells.csv"))
  all_c$SBA_grid <- sba_factor(all_c$SBA_grid)
  all_c$used <- all_c$grid_id %in% used$grid_id
  b <- map_base()
  p <- b$plot +
    geom_point(data = filter(all_c, !used), aes(longitude, latitude, shape = "Excluded by gap filter"),
               colour = "#8d8c85", size = 1.6, stroke = 0.4) +
    geom_point(data = filter(all_c, used), aes(longitude, latitude, colour = SBA_grid, shape = "Used in RQ3"),
               size = 1.8) +
    scale_shape_manual(values = c("Used in RQ3" = 15, "Excluded by gap filter" = 1), name = NULL) +
    scale_colour_manual(values = SBA_COL, name = "Atlantic Seabed Area", drop = TRUE) +
    coord_sf(xlim = b$lim$x, ylim = b$lim$y, expand = FALSE) + map_theme() +
    theme(legend.box = "vertical") +
    guides(colour = guide_legend(nrow = 2, order = 1), shape = guide_legend(order = 2))
  save_fig(p, "Fig_R3_cells_map", 9, 7.5)
  t <- all_c |> group_by(SBA = SBA_grid, .drop = FALSE) |>
    summarise(cells_RQ2 = n(), cells_RQ3 = sum(used), .groups = "drop") |>
    mutate(pct_retained = round(100 * cells_RQ3 / pmax(cells_RQ2, 1), 0))
  write_tab(t, "Table_cells_per_SBA_RQ2_RQ3")
})

# ==============================================================================
# 6. RQ3: tables and plots
# ==============================================================================
MODEL_LABELS <- c(full_slope_relief = "Full (slope + relief)", slope_only = "Slope only",
                  relief_only = "Relief only")
step("Table_RQ3_NB_IRR + Fig_R3_IRR_forest", {
  mc <- file.path(DIRS$rq3, "model_comparison")
  cf <- rd(file.path(mc, "03_NB_COEFFICIENTS.csv"))
  vf <- rd(file.path(mc, "02_PREDICTOR_VIF.csv"))
  cf <- cf |> mutate(IRR_low = exp(estimate - 1.96 * SE), IRR_high = exp(estimate + 1.96 * SE)) |>
    left_join(vf, by = c("model", "predictor"))
  tab <- cf |> transmute(model = MODEL_LABELS[model], predictor = ifelse(predictor %in% names(pred_labels), pred_labels[predictor], predictor),
                         IRR = round(IRR, 3), CI_low = round(IRR_low, 3), CI_high = round(IRR_high, 3),
                         p = fmt_p(p), VIF = round(VIF, 1))
  write_tab(tab, "Table_RQ3_NB_IRR")
  d <- cf |> filter(predictor %in% names(pred_labels)) |>
    mutate(predictor = factor(pred_labels[predictor], levels = rev(unname(pred_labels))),
           model = factor(MODEL_LABELS[model], levels = unname(MODEL_LABELS)))
  p <- ggplot(d, aes(IRR, predictor, colour = model)) +
    geom_vline(xintercept = 1, colour = INK2, linetype = "dashed", linewidth = 0.4) +
    geom_errorbarh(aes(xmin = IRR_low, xmax = IRR_high), height = 0.0, linewidth = 0.6,
                   position = position_dodge(width = 0.6)) +
    geom_point(size = 2.6, position = position_dodge(width = 0.6)) +
    scale_x_log10() +
    scale_colour_manual(values = setNames(PAL8[1:3], levels(d$model)), name = "Model") +
    labs(x = "Incidence rate ratio per 1 SD (95% Wald CI; sampling effort in model)", y = NULL) +
    theme_thesis()
  save_fig(p, "Fig_R3_IRR_forest", 8, 5)
})
step("Fig_R3_dbRDA_marginal", {
  runs <- c(all_matched = "All matched cells", coverage50 = "Coverage \u2265 50 %", coverage70 = "Coverage \u2265 70 %")
  sm <- rd(file.path(DIRS$rq3, "00_RQ3_ANALYSIS_SUMMARY.csv"))
  d <- bind_rows(lapply(names(runs), function(tg) {
    m <- rd(file.path(DIRS$rq3, paste0(tg, "_05_dbRDA_marginal.csv")))
    r <- rd(file.path(DIRS$rq3, paste0(tg, "_06_dbRDA_latitude_restricted_marginal.csv")))
    m <- m[m$predictor %in% names(pred_labels), ]
    r <- r[r$term %in% m$term, ]
    n <- sm$n_cells[sm$analysis == tg]
    data.frame(panel = sprintf("%s (n = %d)", runs[[tg]], n), predictor = m$predictor, F = m$F,
               p_free = m[["Pr(>F)"]], p_lat = r[["Pr(>F)"]][match(m$term, r$term)])
  }))
  d$panel <- factor(d$panel, levels = unique(d$panel))
  d$predictor <- factor(pred_labels[d$predictor], levels = rev(unname(pred_labels)))
  d$robust <- factor(ifelse(d$p_lat < 0.05, "p < 0.05", "p \u2265 0.05"), levels = c("p < 0.05", "p \u2265 0.05"))
  d$lab <- sprintf("%s | %s", fmt_p(d$p_free), fmt_p(d$p_lat))
  p <- ggplot(d, aes(F, predictor, fill = robust)) +
    geom_col(width = 0.6) +
    geom_text(aes(label = lab), hjust = -0.08, size = 2.3, colour = INK2) +
    facet_wrap(~panel, nrow = 1) +
    scale_fill_manual(values = setNames(c(PAL8[1], "#b9b8b0"), c("p < 0.05", "p \u2265 0.05")),
                      name = "Latitude-restricted permutation test") +
    scale_x_continuous(expand = expansion(mult = c(0, 1.05)), breaks = 0:3) +
    labs(x = "Pseudo-F (marginal test, effort conditioned out)", y = NULL,
         caption = "Labels: p unrestricted | p with permutations within 15\u00b0 latitude bands") +
    theme_thesis()
  save_fig(p, "Fig_R3_dbRDA_marginal", 12, 4.6)
})
step("Table_RQ3_gap_sensitivity + Fig_R3_gap_cells", {
  ok <- GAP_RUNS_RQ3[vapply(GAP_RUNS_RQ3, function(d) file.exists(file.path(d, "all_matched_01_analysis_cells.csv")), logical(1))]
  if (length(ok) < 2L) stop("need at least 2 RQ3 runs (found ", length(ok), ": ", paste(names(ok), collapse = ", "), ")")
  rows <- lapply(names(ok), function(nm) {
    d <- ok[[nm]]
    sm <- rd(file.path(d, "00_RQ3_ANALYSIS_SUMMARY.csv")); sm <- sm[sm$analysis == "all_matched", ]
    nb <- rd(file.path(d, "all_matched_04_negative_binomial_coefficients.csv"))
    mg <- rd(file.path(d, "all_matched_06_dbRDA_latitude_restricted_marginal.csv"))
    mg <- mg[grepl("^z_", mg$term), ]
    pr <- c(gebco_mean_bottom_depth_m = "z_1", temperature_C = "z_2", oxygen_umol_kg = "z_3",
            log10_poc_flux = "z_4", log1p_slope = "z_5", local_relief_mean_m = "z_6")
    out <- data.frame(run = nm, n_cells = sm$n_cells, n_taxa = sm$n_taxa,
                      dbRDA_adj_R2 = round(sm$dbRDA_adjusted_R2, 4),
                      Moran_I_NB_residuals = if ("NB_resid_Moran_I" %in% names(sm)) round(sm$NB_resid_Moran_I, 4) else NA)
    for (k in names(pr)) {
      out[[paste0("NB_p_", k)]] <- round(nb$p[nb$term == pr[[k]]], 3)
      out[[paste0("dbRDA_p_lat_", k)]] <- mg[["Pr(>F)"]][mg$term == pr[[k]]]
    }
    out
  })
  write_tab(bind_rows(rows), "Table_RQ3_gap_sensitivity")
  cells <- bind_rows(lapply(names(ok), function(nm) {
    x <- rd(file.path(ok[[nm]], "all_matched_01_analysis_cells.csv"))
    data.frame(run = nm, SBA = sba_factor(x$SBA_grid))
  })) |> count(run, SBA, .drop = FALSE)
  cells$run <- factor(cells$run, levels = names(ok))
  tot <- cells |> group_by(run) |> summarise(n = sum(n), .groups = "drop")
  p <- ggplot(cells, aes(run, n, fill = SBA)) +
    geom_col(colour = "white", linewidth = 0.6, width = 0.65) +
    geom_text(data = tot, aes(run, n, label = n), inherit.aes = FALSE, vjust = -0.4, colour = INK, size = 3.4) +
    scale_fill_manual(values = SBA_COL, name = "Atlantic Seabed Area", drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.14))) +
    labs(x = NULL, y = "Community cells (RQ3)") +
    guides(fill = guide_legend(nrow = 3, title.position = "top",
                               override.aes = list(colour = "grey55", linewidth = 0.3))) + theme_thesis()
  save_fig(p, "Fig_R3_gap_cells", 8, 5)
})

# ==============================================================================
# 7. RQ4
# ==============================================================================
find_k <- function(dir) {
  f <- list.files(dir, pattern = "^environmental_clusters_k[0-9]+\\.csv$")
  if (!length(f)) stop("environmental_clusters_k*.csv missing in ", dir, call. = FALSE)
  list(file = file.path(dir, f[1]), k = as.integer(sub("\\D*(\\d+)\\.csv$", "\\1", f[1])))
}
# Names of the four environmental classes as in map, text and table (k = 4)
CLUSTER_NAMES <- c("1" = "C1 shallow\nmargin", "2" = "C2 abyssal\nplain",
                   "3" = "C3 cold low-\noxygen basin", "4" = "C4 rugged ridge\nand slope")
cluster_labels <- function(dir, k) {
  if (k == 4) return(CLUSTER_NAMES)
  pr <- rd(file.path(dir, "cluster_environment_profiles.csv"))
  setNames(sprintf("C%d: %s m, %.1f \u00b0C", pr$cluster,
                   format(round(pr$gebco_mean_bottom_depth_m / 10) * 10, big.mark = ",", trim = TRUE),
                   pr$temperature_C), pr$cluster)
}
step("Fig_R4_k_selection", {
  dg <- rd(file.path(DIRS$rq4, "cluster_diagnostics_stability_k2_k10.csv"))
  kk <- find_k(DIRS$rq4)$k
  d <- dg |> transmute(k, `Calinski-Harabasz index` = Calinski_Harabasz,
                       `Mean silhouette width` = mean_silhouette,
                       `Bootstrap stability (mean min. Jaccard)` = mean_min_cluster_jaccard) |>
    pivot_longer(-k, names_to = "metric", values_to = "value")
  d$metric <- factor(d$metric, levels = unique(d$metric))
  p <- ggplot(d, aes(k, value)) +
    geom_vline(xintercept = kk, colour = PAL8[2], linewidth = 0.5, linetype = "dashed") +
    geom_line(colour = PAL8[1], linewidth = 0.7) + geom_point(colour = PAL8[1], size = 1.8) +
    facet_wrap(~metric, scales = "free_y", nrow = 1, labeller = label_wrap_gen(22)) +
    scale_x_continuous(breaks = c(2, 4, 6, 8, 10)) + labs(x = "Number of clusters (k)", y = NULL,
      caption = sprintf("Dashed line: selected solution k = %d", kk)) + theme_thesis()
  save_fig(p, "Fig_R4_k_selection", 11, 3.8)
})
step("Fig_R4_cluster_map", {
  need_pkg("sf")
  kf <- find_k(DIRS$rq4); cl <- rd(kf$file)
  labs_k <- cluster_labels(DIRS$rq4, kf$k)
  cl$cluster <- factor(cl$cluster, levels = seq_len(kf$k), labels = gsub("\n", " ", labs_k[as.character(seq_len(kf$k))], fixed = TRUE))
  b <- map_base()
  p <- b$plot +
    geom_tile(data = cl, aes(longitude, latitude, fill = cluster), width = 1, height = 1) +
    scale_fill_manual(values = setNames(if (kf$k == 4) CLUSTER_COL else PAL8[seq_len(kf$k)], levels(cl$cluster)), name = "Environmental class") +
    coord_sf(xlim = b$lim$x, ylim = b$lim$y, expand = FALSE) + map_theme() +
    guides(fill = guide_legend(nrow = 2))
  save_fig(p, "Fig_R4_cluster_map", 9, 7.5)
})
step("Fig_R4_SBA_cluster_heatmap", {
  ct <- rd(file.path(DIRS$rq4, "SBA_comparison", "RQ4_SBA_cluster_counts.csv"))
  kk <- find_k(DIRS$rq4)$k
  labs_k <- cluster_labels(DIRS$rq4, kk)
  long <- ct |> pivot_longer(-SBA, names_to = "cluster", values_to = "n")
  all_row <- long |> group_by(cluster) |> summarise(n = sum(n), .groups = "drop") |> mutate(SBA = "All cells")
  long <- bind_rows(long, all_row) |> group_by(SBA) |>
    mutate(total = sum(n), pct = 100 * n / total) |> ungroup()
  ylev <- c("All cells", rev(SBA_LEVELS))
  long$ylab <- sprintf("%s (n = %s)%s", long$SBA, format(long$total, big.mark = ",", trim = TRUE),
                       ifelse(long$total < MIN_CELLS_HEATMAP & long$SBA != "All cells", "*", ""))
  ord <- unique(long[, c("SBA", "ylab")])
  ord$SBA <- factor(ord$SBA, levels = ylev); ord <- ord[order(ord$SBA), ]
  long$ylab <- factor(long$ylab, levels = ord$ylab)
  long$cluster <- factor(labs_k[long$cluster], levels = labs_k[as.character(seq_len(kk))])
  small <- long$total < MIN_CELLS_HEATMAP & long$SBA != "All cells"
  long$fill_pct <- ifelse(small, NA_real_, long$pct)      # small SBAs grey, cell counts only
  long$txt <- ifelse(long$n == 0, "", ifelse(small, sprintf("n=%d", long$n), sprintf("%.0f%%", long$pct)))
  p <- ggplot(long, aes(cluster, ylab, fill = fill_pct)) +
    geom_tile(colour = "white", linewidth = 1.2) +
    geom_text(aes(label = txt, colour = !is.na(fill_pct) & fill_pct > 55), size = 3.2, show.legend = FALSE) +
    scale_colour_manual(values = c("TRUE" = "white", "FALSE" = INK)) +
    scale_fill_gradient(low = SEQ_LOW, high = SEQ_HIGH, limits = c(0, 100), na.value = "#ecebe7",
                        name = "Share of SBA cells (%)") +
    scale_x_discrete(position = "top") +
    labs(x = NULL, y = NULL, caption = sprintf("* fewer than %d cells (grey, counts shown). Bottom row: share in the whole study area (base rate).", MIN_CELLS_HEATMAP)) +
    theme_thesis() + theme(panel.grid = element_blank(), axis.text.x = element_text(colour = INK))
  save_fig(p, "Fig_R4_SBA_cluster_heatmap", 9, 5.5)
})
step("Table_1_3_cluster_profiles", {
  kf <- find_k(DIRS$rq4)
  pr <- rd(file.path(DIRS$rq4, "cluster_environment_profiles.csv"))
  co <- rd(file.path(DIRS$rq4, "cluster_spatial_coherence.csv"))
  st <- rd(file.path(DIRS$rq4, "cluster_stability_by_cluster.csv")); st <- st[st$k == kf$k, ]
  t <- pr |> left_join(co, by = "cluster") |> left_join(select(st, cluster, bootstrap_Jaccard = mean_jaccard), by = "cluster") |>
    transmute(cluster, cells = n_cells, pct_of_cells = round(100 * n_cells / sum(n_cells), 1),
              depth_m = round(gebco_mean_bottom_depth_m), temperature_C = round(temperature_C, 2),
              oxygen_umol_kg = round(oxygen_umol_kg, 1), POC_flux = signif(poc_flux, 3),
              slope_deg = round(slope_mean_deg, 2), relief_m = round(local_relief_mean_m),
              patches = n_patches, largest_patch_cells = largest_patch,
              largest_patch_share = round(largest_patch_fraction, 3),
              bootstrap_Jaccard = round(bootstrap_Jaccard, 3))
  dg <- rd(file.path(DIRS$rq4, "cluster_diagnostics_stability_k2_k10.csv")); dg <- dg[dg$k == kf$k, ]
  write_tab(t, "Table_1_3_cluster_profiles")
  write_tab(data.frame(k = kf$k, mean_silhouette = round(dg$mean_silhouette, 3),
                       Calinski_Harabasz = round(dg$Calinski_Harabasz, 1),
                       variance_explained = round(dg$variance_explained, 3),
                       bootstrap_ARI = round(dg$mean_ARI_bootstrap, 3)), "Table_1_3_cluster_overall")
})
step("Table_H5_PERMANOVA + Table_H5_Mantel", {
  hd <- file.path(DIRS$rq4, "H5_benthic_validation")
  a <- rd(file.path(hd, "H5_sensitivity_comparison.csv"))
  b <- rd(file.path(hd, "spatial_sensitivity", "H5_spatial_permutation_sensitivity_summary.csv"))
  t <- a |> left_join(select(b, analysis, p_latitude_restricted), by = "analysis") |>
    transmute(analysis, cells = n_cells, R2 = round(R2, 3), F = round(F, 2), p = fmt_p(p),
              p_latitude_restricted = fmt_p(p_latitude_restricted),
              PERMDISP_F = round(disp_F, 2), PERMDISP_p = fmt_p(disp_p))
  write_tab(t, "Table_H5_PERMANOVA")
  m <- rd(file.path(hd, "11_Mantel_H5_cell_level.csv"))
  m$spearman_r <- round(m$spearman_r, 3); m$p <- fmt_p(m$p)
  write_tab(m, "Table_H5_Mantel")
})
step("Table_RQ4_gap_sensitivity", {
  ok <- GAP_RUNS_RQ4[vapply(GAP_RUNS_RQ4, function(d) dir.exists(d) && length(list.files(d, "^environmental_clusters_k")) > 0, logical(1))]
  if (length(ok) < 2L) stop("need at least 2 RQ4 runs (found ", length(ok), ": ", paste(names(ok), collapse = ", "), ")")
  rows <- lapply(names(ok), function(nm) {
    d <- ok[[nm]]; kf <- find_k(d)
    dg <- rd(file.path(d, "cluster_diagnostics_stability_k2_k10.csv")); dg <- dg[dg$k == kf$k, ]
    n_env <- nrow(rd(kf$file))
    sm <- readLines(file.path(d, "SBA_comparison", "RQ4_SBA_summary.txt"))
    ari <- as.numeric(sub(".*Index: *", "", sm[grepl("Adjusted Rand Index", sm)][1]))
    ct <- rd(file.path(d, "SBA_comparison", "RQ4_SBA_cluster_counts.csv"))
    nsba <- rowSums(ct[, -1, drop = FALSE]); names(nsba) <- ct$SBA
    h <- rd(file.path(d, "H5_benthic_validation", "H5_sensitivity_comparison.csv")); h <- h[h$analysis == "all_assigned", ]
    sp <- rd(file.path(d, "H5_benthic_validation", "spatial_sensitivity", "H5_spatial_permutation_sensitivity_summary.csv"))
    sp <- sp[sp$analysis == "all_assigned", ]
    mt <- rd(file.path(d, "H5_benthic_validation", "11_Mantel_H5_cell_level.csv"))
    data.frame(run = nm, k = kf$k, env_cells = n_env,
               cells_SBA_IV = unname(nsba["SBA IV"]), cells_SBA_IX = unname(nsba["SBA IX"]),
               CH = round(dg$Calinski_Harabasz, 1), silhouette = round(dg$mean_silhouette, 3),
               bootstrap_ARI = round(dg$mean_ARI_bootstrap, 3), ARI_vs_SBA = round(ari, 3),
               H5_cells = h$n_cells, H5_R2 = round(h$R2, 3), H5_p = fmt_p(h$p),
               H5_p_lat = fmt_p(sp$p_latitude_restricted),
               Mantel_r_env = round(mt$spearman_r[1], 3), Mantel_partial_r = round(mt$spearman_r[2], 3),
               Mantel_partial_p = fmt_p(mt$p[2]))
  })
  write_tab(bind_rows(rows), "Table_RQ4_gap_sensitivity")
})

# ==============================================================================
# Abschluss
# ==============================================================================
files <- sort(list.files(OUT, pattern = "\\.(png|pdf|csv)$"))
if (!length(ONLY)) write.csv(LOG, file.path(OUT, "INDEX_status.csv"), row.names = FALSE, fileEncoding = "UTF-8")
cat("\n==================== ZUSAMMENFASSUNG ====================\n")
print(LOG, row.names = FALSE, right = FALSE)
cat(sprintf("\n%d files in %s\n", length(files), OUT))
cat("Skipped items: check inputs/folders (see column note) and run the script again.\n")
