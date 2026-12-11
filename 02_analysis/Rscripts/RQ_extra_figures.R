# ==============================================================================
# RQ_extra_figures.R  -  export for ArcGIS Pro + new diagrams (supplement to
#                         RQ_final_figures.R)
# ==============================================================================
# Part A  exports all map data as GeoPackage for ArcGIS Pro
#         (figures_final/arcgis_layers.gpkg) and a colour table.
# Part B  creates the new diagrams D1-D9 as PNG and PDF in figures_final/.
#
# Start:   Rscript RQ_extra_figures.R [PROJECT_FOLDER]
#
# Each step runs on its own. If a file or column is missing, it is skipped;
# the reason is listed at the end in figures_final/INDEX_extra_status.csv (column note),
# incl. the column names actually present in the file. Then enter the correct path /
# column name in the CONFIGURATION section above.
#
# Pakete: ggplot2, dplyr, tidyr (Pflicht); sf (Export, Distanzen); vegan (D4, D8);
#         patchwork (optional, D1 in one figure)
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
ROOT <- if (length(args) >= 1L) args[1] else "~/masterthesis_final_version/02_analysis"
if (!dir.exists(ROOT)) stop("Project folder not found: ", ROOT, call. = FALSE)

# ---- CONFIGURATION (only change if a step is skipped) -----------
PRIMARY_GAP <- 500
# Optional feste Pfade; NULL = automatisch suchen
ENV_FILE        <- NULL  # 1° cells with cluster AND the six environmental variables
TERRAIN_FILE    <- NULL  # 1° cells with terrain class; NULL = recomputed here (as in the thesis)
COMM_FILE       <- file.path(ROOT, "RQ2", "results", "RQ2_H2", "11_community_matrix_long_presence_absence.csv")
H5_ASSIGN_FILE  <- NULL  # NULL = RQ4/.../H5_benthic_validation/02_H5_analysis_cells.csv
PAIRWISE_FILE   <- file.path(ROOT, "RQ2", "results", "RQ2_H2", "20_PERMANOVA_pairwise_SBA_BH_adjusted.csv")
RICHNESS_FILE   <- file.path(ROOT, "RQ2", "results", "RQ2_H2", "12_community_matrix_grid_metadata.csv")
GRID_KM <- 100           # edge length of the community cells
# -------------------------------------------------------------------------------

OUT <- file.path(ROOT, "figures_final")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
res <- function(rq, ...) file.path(ROOT, rq, "results", ...)
DIRS <- list(rq1 = res("RQ1", "RQ1"), rq2 = res("RQ2", "RQ2_H2"),
             rq3 = res("RQ3", if (PRIMARY_GAP == 1000) "RQ3_gap1000" else "RQ3"),
             rq4 = res("RQ4", if (PRIMARY_GAP == 1000) "RQ4_gap1000" else "RQ4"))
DATA_DIRS <- c(file.path(ROOT, c("RQ1", "RQ2", "RQ3", "RQ4"), "data"), file.path(ROOT, "data"))

suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr) })

# ---- Colours: identical in R and ArcGIS ---------------------------------------
PAL8 <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948")
SBA_LEVELS <- paste("SBA", as.character(utils::as.roman(1:9)))
# SBA original colours (Schumacher et al. 2022, field ColCode in the SBA dataset)
SBA_COL <- setNames(c("#486F37", "#982F2F", "#4E8DE4", "#D3AD13", "#0B17F9",
                      "#80ACB8", "#73E2E7", "#A6C386", "#D8FBD8"), SBA_LEVELS)
# Clusters get their OWN colours (not those of SBA I-IV)
CL_NAMES <- c("1" = "C1 shallow margin", "2" = "C2 abyssal plain",
              "3" = "C3 cold low-oxygen basin", "4" = "C4 rugged ridge and slope")
CL_COL <- setNames(c("#8C510A", "#eda100", "#e87ba4", "#1baf7a"), CL_NAMES)  # as in ArcGIS (C1 brown)
TERRAIN_COL <- c(T1 = "#d9e6f2", T2 = "#7fa7cf", T3 = "#1f4e8c")
INK <- "#0b0b0b"; INK2 <- "#52514e"; GRID <- "#e6e5e1"
SEQ_LOW <- "#eaf2fb"; SEQ_HIGH <- "#1f4e8c"

theme_thesis <- function(base = 9) {   # 9 pt at print size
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
  r <- tryCatch({ force(expr); list(ok = TRUE, note = "") },
                error = function(e) list(ok = FALSE, note = conditionMessage(e)))
  LOG[nrow(LOG) + 1L, ] <<- list(item, if (r$ok) "OK" else "SKIPPED", r$note)
  message(sprintf("[%-7s] %s %s", if (r$ok) "OK" else "SKIPPED", item,
                  if (r$ok) "" else paste0("- ", r$note)))
}
need_pkg <- function(pkg) if (!requireNamespace(pkg, quietly = TRUE))
  stop("package missing: ", pkg, call. = FALSE)
rd <- function(path) {
  if (is.null(path) || !file.exists(path)) stop("input missing: ", path, call. = FALSE)
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  lines <- iconv(lines, "UTF-8", "UTF-8", sub = "")
  lines[1] <- sub("^\ufeff", "", lines[1])
  sep <- if (grepl(";", lines[1], fixed = TRUE)) ";" else ","
  x <- read.csv(text = lines, sep = sep, check.names = FALSE, stringsAsFactors = FALSE)
  if (identical(names(x)[1], "") || is.na(names(x)[1])) names(x)[1] <- "term"
  x
}
# search file (recursive); a fixed path takes precedence
find_file <- function(fixed, dir, pattern) {
  if (!is.null(fixed)) return(fixed)
  f <- list.files(dir, pattern = pattern, recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  f <- f[grepl("\\.csv$", f, ignore.case = TRUE)]
  if (!length(f)) stop("no file matching '", pattern, "' in ", dir,
                       " - set the path in KONFIGURATION", call. = FALSE)
  f[1]
}
# first matching column; otherwise error message with the existing columns
pick <- function(df, cands, what) {
  hit <- cands[cands %in% names(df)]
  if (!length(hit)) stop(what, " column not found (tried: ", paste(cands, collapse = ", "),
                         "). Available: ", paste(head(names(df), 40), collapse = ", "), call. = FALSE)
  hit[1]
}
# Export at print size (as in RQ_final_figures.R): width = share of the text width (16 cm)
# at which the figure is included in LaTeX -> font in print at least 6 pt.
TEXT_W_CM <- 16
PRINT_FRAC <- c(Fig_D1_explained_variance = 0.75, F01_spatial_grid_coverage = 0.92,
                F02_SC80_coordinates_CI = 0.92, rq2_richness_per_cell = 0.92)
PRINT_H_CM <- c(Fig_R1_record_histograms = 6, Fig_R4_distance_decay = 7.5,
                F01_spatial_grid_coverage = 8, F02_SC80_coordinates_CI = 10, rq2_richness_per_cell = 9)
save_fig <- function(p, name, w, h) {
  fr <- if (name %in% names(PRINT_FRAC)) PRINT_FRAC[[name]] else 1
  W <- TEXT_W_CM * fr
  H <- if (name %in% names(PRINT_H_CM)) PRINT_H_CM[[name]] else W * h / w
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = W, height = H, units = "cm",
         dpi = 600, bg = "white")
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = W, height = H, units = "cm",
         device = if (capabilities("cairo")) cairo_pdf else "pdf")
}
write_tab <- function(x, name) write.csv(x, file.path(OUT, paste0(name, ".csv")),
                                          row.names = FALSE, na = "", fileEncoding = "UTF-8")
find_data <- function(f) { for (d in DATA_DIRS) { p <- file.path(d, f); if (file.exists(p)) return(p) }; NULL }

PRED <- c("Depth", "Temperature", "Oxygen", "POC flux (log10)", "Slope (log1p)", "Local relief")

# Get six predictors from a table (raw or transformed columns)
get_predictors <- function(df) {
  out <- data.frame(
    Depth       = df[[pick(df, c("gebco_mean_bottom_depth_m", "depth_m", "mean_depth_m", "depth"), "depth")]],
    Temperature = df[[pick(df, c("temperature_C", "temperature", "temp_C"), "temperature")]],
    Oxygen      = df[[pick(df, c("oxygen_umol_kg", "oxygen", "O2"), "oxygen")]])
  out[["POC flux (log10)"]] <- if ("log10_poc_flux" %in% names(df)) df$log10_poc_flux else
    log10(df[[pick(df, c("poc_flux", "poc", "POC_flux"), "POC flux")]])
  out[["Slope (log1p)"]] <- if ("log1p_slope" %in% names(df)) df$log1p_slope else
    log1p(df[[pick(df, c("slope_mean_deg", "slope_deg", "slope"), "slope")]])
  out[["Local relief"]] <- df[[pick(df, c("local_relief_mean_m", "local_relief_m", "relief"), "relief")]]
  out
}
lonlat <- function(df) data.frame(
  longitude = df[[pick(df, c("longitude", "lon", "x", "decimalLongitude"), "longitude")]],
  latitude  = df[[pick(df, c("latitude", "lat", "y", "decimalLatitude"), "latitude")]])

# 1° environmental cells with cluster and predictors
get_env <- function() {
  f <- if (!is.null(ENV_FILE)) ENV_FILE else {
    k <- list.files(DIRS$rq4, pattern = "^environmental_clusters_k[0-9]+\\.csv$", full.names = TRUE)
    if (!length(k)) stop("environmental_clusters_k*.csv missing in ", DIRS$rq4, call. = FALSE)
    k[1]
  }
  x <- rd(f)
  data.frame(lonlat(x),
             cluster = factor(CL_NAMES[as.character(x[[pick(x, c("cluster", "Cluster"), "cluster")]])], levels = CL_NAMES),
             get_predictors(x),
             x[, setdiff(names(x), c("longitude", "latitude", "cluster")), drop = FALSE],
             check.names = FALSE)
}

# Polygons from cell centres: 1° cells in WGS84, 100 km cells in EPSG:6933
square_polys <- function(df, half, crs_in, crs_out = crs_in) {
  need_pkg("sf")
  pts <- sf::st_transform(sf::st_as_sf(df, coords = c("longitude", "latitude"), crs = 4326, remove = FALSE), crs_in)
  xy <- sf::st_coordinates(pts)
  g <- lapply(seq_len(nrow(xy)), function(i) {
    x <- xy[i, 1]; y <- xy[i, 2]
    sf::st_polygon(list(rbind(c(x - half, y - half), c(x + half, y - half),
                              c(x + half, y + half), c(x - half, y + half), c(x - half, y - half))))
  })
  sf::st_transform(sf::st_sf(sf::st_drop_geometry(pts), geometry = sf::st_sfc(g, crs = crs_in)), crs_out)
}

# Community cells (RQ3) with predictors, effort and SBA
get_comm_cells <- function() {
  x <- rd(file.path(DIRS$rq3, "all_matched_01_analysis_cells.csv"))
  x$grid_id <- x[[pick(x, c("grid_id", "cell_id", "id"), "grid id")]]
  x
}
# Community matrix (0/1), rows = grid_id
get_comm_matrix <- function(ids) {
  f <- find_file(COMM_FILE, c(DIRS$rq3, DIRS$rq4), "comm|incidence|presence|species_matrix")
  m <- rd(f)
  idc <- pick(m, c("grid_id", "cell_id", "id", "term"), "grid id")
  spc <- intersect(c("taxon_id", "AphiaID", "aphia_id", "comparison_AphiaID", "acceptedNameUsageID", "species", "scientificName", "taxon"), names(m))
  if (length(spc) && ncol(m) < 20) {                       # langes Format
    m <- unique(m[, c(idc, spc[1])]); m$v <- 1L
    m <- tidyr::pivot_wider(m, names_from = all_of(spc[1]), values_from = v, values_fill = 0L)
  }
  ids_m <- as.character(m[[idc]])
  mat <- as.matrix(m[, setdiff(names(m), idc), drop = FALSE]); mode(mat) <- "numeric"
  mat[mat > 0] <- 1; rownames(mat) <- ids_m
  keep <- intersect(as.character(ids), rownames(mat))
  if (length(keep) < 10) stop("community matrix and RQ3 cells share only ", length(keep), " grid ids", call. = FALSE)
  mat <- mat[keep, colSums(mat[keep, , drop = FALSE]) > 0, drop = FALSE]
  mat
}

# ==============================================================================
# PART A: export for ArcGIS Pro
# ==============================================================================
GPKG <- file.path(OUT, "arcgis_layers.gpkg")
wlayer <- function(x, layer) sf::st_write(x, GPKG, layer = layer, delete_layer = TRUE, quiet = TRUE)

step("A1 env_clusters_1deg (Cluster + 6 Variablen)", {
  need_pkg("sf")
  e <- get_env()
  names(e) <- make.unique(gsub("[^A-Za-z0-9_]", "_", names(e)))   # ArcGIS-taugliche Feldnamen
  wlayer(square_polys(e, 0.5, 4326), "env_clusters_1deg")
})
step("A2 terrain_classes_1deg", {
  need_pkg("sf")
  f <- tryCatch(find_file(TERRAIN_FILE, DIRS$rq4, "terrain.*(class|cluster)"), error = function(e) NULL)
  if (!is.null(f)) {
    t <- rd(f)
    cls <- t[[pick(t, c("terrain_class", "class", "cluster", "terrain_cluster"), "terrain class")]]
    d <- cbind(lonlat(t), terrain_class = if (is.numeric(cls)) paste0("T", cls) else as.character(cls))
  } else {
    # as in the thesis: k-means (k = 3) on standardized log(1+slope) and log(1+relief),
    # seed 2026, nstart 50; classes ordered by mean relief (T1 = smooth)
    k <- list.files(DIRS$rq4, pattern = "^environmental_clusters_k[0-9]+\\.csv$", full.names = TRUE)
    e <- rd(if (!is.null(ENV_FILE)) ENV_FILE else k[1])
    X <- scale(cbind(log1p(e$slope_mean_deg), log1p(e$local_relief_mean_m)))
    set.seed(2026); fit <- kmeans(X, centers = 3, nstart = 50, iter.max = 100)
    ord <- order(tapply(e$local_relief_mean_m, fit$cluster, mean))
    cls <- match(fit$cluster, ord)
    message("  terrain classes recomputed: ", paste(paste0("T", 1:3, " = ", tabulate(cls, 3)), collapse = ", "),
            " (thesis: 1538, 2004, 803)")
    d <- data.frame(lonlat(e), terrain_class = paste0("T", cls), cluster = e$cluster)
  }
  wlayer(square_polys(d, 0.5, 4326), "terrain_classes_1deg")
})
step("A3 community_cells (RQ2/RQ3, 100 km)", {
  need_pkg("sf")
  meta <- rd(file.path(DIRS$rq3, "01_RQ3_grid_environment_metadata.csv"))
  used <- rd(file.path(DIRS$rq3, "all_matched_01_analysis_cells.csv"))
  meta$used_RQ3 <- meta$grid_id %in% used$grid_id
  rich <- tryCatch(rd(find_file(RICHNESS_FILE, DIRS$rq2, "richness")), error = function(e) NULL)
  if (!is.null(rich) && "grid_id" %in% names(rich)) {
    rc <- intersect(c("observed_richness", "n_species", "richness", "species"), names(rich))
    if (length(rc)) meta <- left_join(meta, data.frame(grid_id = rich$grid_id, richness = rich[[rc[1]]]), by = "grid_id")
  }
  d <- cbind(lonlat(meta), meta[, setdiff(names(meta), c("longitude", "latitude")), drop = FALSE])
  names(d) <- make.unique(gsub("[^A-Za-z0-9_]", "_", names(d)))
  wlayer(square_polys(d, GRID_KM * 500, 6933, 4326), "community_cells")
})
step("A4 community_cells_h5 (cell -> cluster)", {
  need_pkg("sf")
  a <- rd(if (!is.null(H5_ASSIGN_FILE)) H5_ASSIGN_FILE else
          file.path(DIRS$rq4, "H5_benthic_validation", "02_H5_analysis_cells.csv"))
  a$grid_id <- a[[pick(a, c("grid_id", "cell_id", "id"), "grid id")]]
  cl <- a[[pick(a, c("cluster", "assigned_cluster", "winning_cluster"), "cluster")]]
  cells <- get_comm_cells()
  d <- inner_join(lonlat(cells) |> mutate(grid_id = cells$grid_id),
                  data.frame(grid_id = a$grid_id, cluster = CL_NAMES[as.character(cl)]), by = "grid_id")
  wlayer(square_polys(d, GRID_KM * 500, 6933, 4326), "community_cells_h5")
})
step("A5 record_density_2deg", {
  need_pkg("sf")
  p <- find_data("atlantic_benthos.csv"); if (is.null(p)) stop("atlantic_benthos.csv not found")
  x <- if (requireNamespace("data.table", quietly = TRUE))
    data.table::fread(p, select = c("decimalLongitude", "decimalLatitude", "gebco_depth"), data.table = FALSE)
  else rd(p)[, c("decimalLongitude", "decimalLatitude", "gebco_depth")]
  x <- x[is.finite(x$gebco_depth) & x$gebco_depth >= 500, ]
  d <- x |> mutate(longitude = floor(decimalLongitude / 2) * 2 + 1, latitude = floor(decimalLatitude / 2) * 2 + 1) |>
    count(longitude, latitude, name = "records") |> mutate(log10_records = log10(records))
  wlayer(square_polys(d, 1, 4326), "record_density_2deg")
})
step("A6 arcgis_colors.csv", {
  write_tab(data.frame(layer = c(rep("SBA", 9), rep("cluster", 4), rep("terrain", 3)),
                       class = c(SBA_LEVELS, CL_NAMES, names(TERRAIN_COL)),
                       hex = c(unname(SBA_COL), unname(CL_COL), unname(TERRAIN_COL))), "arcgis_colors")
})

# ==============================================================================
# TEIL B: Diagramme
# ==============================================================================

# D1 records by depth, decade, phylum -----------------------------------------
step("D1 Fig_R1_record_histograms", {
  p <- find_data("atlantic_benthos.csv"); if (is.null(p)) stop("atlantic_benthos.csv not found")
  hdr <- if (requireNamespace("data.table", quietly = TRUE)) names(data.table::fread(p, nrows = 0L)) else {
    l1 <- sub("^\ufeff", "", readLines(p, n = 1L, warn = FALSE))
    gsub('"', "", strsplit(l1, if (grepl(";", l1, fixed = TRUE)) ";" else ",", fixed = TRUE)[[1]])
  }
  ycol <- intersect(c("year", "eventYear", "eventDate"), hdr)[1]
  phc  <- intersect(c("phylum", "Phylum"), hdr)[1]
  if (is.na(ycol) || is.na(phc)) stop("year/eventDate or phylum column missing. Available: ", paste(hdr, collapse = ", "))
  sel <- c("gebco_depth", ycol, phc)
  x <- if (requireNamespace("data.table", quietly = TRUE)) data.table::fread(p, select = sel, data.table = FALSE)
       else rd(p)[, sel]
  x <- x[is.finite(x$gebco_depth) & x$gebco_depth >= 500, ]
  x$year <- suppressWarnings(as.integer(substr(as.character(x[[ycol]]), 1, 4)))
  x$decade <- floor(x$year / 10) * 10
  x$phylum <- ifelse(is.na(x[[phc]]) | x[[phc]] == "", "Unknown", x[[phc]])
  top <- names(sort(table(x$phylum), decreasing = TRUE))[1:8]
  x$phylum <- ifelse(x$phylum %in% top, x$phylum, "Other")
  pa <- ggplot(x, aes(gebco_depth)) + geom_histogram(binwidth = 500, boundary = 500, fill = PAL8[1], colour = "white") +
    scale_y_continuous(labels = scales::label_comma()) + labs(title = "(a)", x = "Depth (m)", y = "Records") + theme_thesis()
  pb <- ggplot(filter(x, !is.na(decade), decade >= 1850), aes(decade)) +
    geom_bar(fill = PAL8[1], width = 8) + scale_y_continuous(labels = scales::label_comma()) +
    labs(title = "(b)", x = "Decade of collection", y = "Records") + theme_thesis()
  ph <- as.data.frame(table(x$phylum)); names(ph) <- c("phylum", "n")
  pc <- ggplot(ph, aes(n, reorder(phylum, n))) + geom_col(fill = PAL8[1]) +
    scale_x_continuous(labels = scales::label_number(scale = 1e-3, suffix = "k"), breaks = scales::breaks_extended(3)) +
    labs(title = "(c)", x = "Records", y = NULL) + theme_thesis()
  write_tab(ph[order(-ph$n), ], "Table_records_by_phylum")
  write_tab(as.data.frame(table(decade = x$decade)), "Table_records_by_decade")
  if (requireNamespace("patchwork", quietly = TRUE)) {
    save_fig(patchwork::wrap_plots(pa, pb, pc, nrow = 1), "Fig_R1_record_histograms", 12, 4)
  } else {
    save_fig(pa, "Fig_R1_record_histograms_a", 4.5, 4); save_fig(pb, "Fig_R1_record_histograms_b", 4.5, 4)
    save_fig(pc, "Fig_R1_record_histograms_c", 4.5, 4)
  }
})

# D2 Paarweise PERMANOVA zwischen SBAs ------------------------------------------
step("D2 Fig_R2_pairwise_R2_heatmap", {
  pw <- rd(find_file(PAIRWISE_FILE, DIRS$rq2, "pairwise"))
  if (all(c("group1", "group2") %in% names(pw))) { g1 <- pw$group1; g2 <- pw$group2 } else {
    pc <- pick(pw, c("pair", "pairs", "comparison", "term"), "pair")
    sp <- strsplit(as.character(pw[[pc]]), "\\s*(vs\\.?|_vs_|-)\\s*")
    g1 <- vapply(sp, `[`, "", 1); g2 <- vapply(sp, `[`, "", 2)
  }
  norm <- function(s) { s <- trimws(s); ifelse(grepl("^SBA", s), s, paste("SBA", s)) }
  d <- data.frame(a = norm(g1), b = norm(g2),
                  R2 = 100 * pw[[pick(pw, c("R2", "R2_pair", "r2"), "R2")]])
  d <- bind_rows(d, transmute(d, a = b, b = a, R2))
  d$a <- factor(d$a, levels = SBA_LEVELS); d$b <- factor(d$b, levels = rev(SBA_LEVELS))
  p <- ggplot(d, aes(a, b, fill = R2)) + geom_tile(colour = "white", linewidth = 0.8) +
    geom_text(aes(label = sprintf("%.1f", R2), colour = R2 > 5), size = 3, show.legend = FALSE) +
    scale_colour_manual(values = c("TRUE" = "white", "FALSE" = INK)) +
    scale_fill_gradient(low = SEQ_LOW, high = SEQ_HIGH, name = expression("Pairwise "*R^2*" (%)")) +
    coord_equal() + labs(x = NULL, y = NULL) + theme_thesis() + theme(panel.grid = element_blank())
  save_fig(p, "Fig_R2_pairwise_R2_heatmap", 7, 6.5)
})

# D3 Korrelationsmatrix -----------------------------------------------------------
step("D3 Fig_R3_predictor_correlation", {
  # on the 190 community cells (as the values in the text: slope-relief r = 0.94, depth-POC r = -0.61)
  r <- cor(get_predictors(get_comm_cells()), use = "pairwise.complete.obs")
  write_tab(cbind(predictor = rownames(r), round(as.data.frame(r), 3)), "Table_predictor_correlation")
  d <- as.data.frame(as.table(r)); names(d) <- c("a", "b", "r")
  d$a <- factor(d$a, levels = PRED); d$b <- factor(d$b, levels = rev(PRED))
  p <- ggplot(d, aes(a, b, fill = r)) + geom_tile(colour = "white", linewidth = 0.8) +
    geom_text(aes(label = sprintf("%.2f", r), colour = abs(r) > 0.6), size = 3.2, show.legend = FALSE) +
    scale_colour_manual(values = c("TRUE" = "white", "FALSE" = INK)) +
    scale_fill_gradient2(low = "#b2182b", mid = "white", high = SEQ_HIGH, limits = c(-1, 1), name = "Pearson r") +
    coord_equal() + labs(x = NULL, y = NULL) + theme_thesis() +
    theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 35, hjust = 1))
  save_fig(p, "Fig_R3_predictor_correlation", 7, 6.5)
})

# D4 dbRDA-Triplot ------------------------------------------------------------------
step("D4 Fig_R3_dbRDA_triplot", {
  need_pkg("vegan")
  cells <- get_comm_cells()
  comm <- get_comm_matrix(cells$grid_id)
  cells <- cells[match(rownames(comm), as.character(cells$grid_id)), ]
  env <- as.data.frame(scale(get_predictors(cells)))
  names(env) <- c("Depth", "Temperature", "Oxygen", "POC", "Slope", "Relief")
  env$effort <- log1p(cells[[pick(cells, c("n_records_species", "n_species_records", "n_records", "records"), "record count")]])
  dis <- vegan::vegdist(comm, method = "bray", binary = TRUE)
  m <- vegan::dbrda(dis ~ Depth + Temperature + Oxygen + POC + Slope + Relief + Condition(effort),
                    data = env, add = "lingoes")
  prop <- 100 * m$CCA$eig / m$tot.chi
  write_tab(data.frame(axis = names(prop), pct_of_total = round(prop, 2)), "Table_dbRDA_axes")
  s  <- as.data.frame(vegan::scores(m, display = "sites", choices = 1:2, scaling = 2))
  bp <- as.data.frame(vegan::scores(m, display = "bp", choices = 1:2, scaling = 2))
  write_tab(cbind(predictor = rownames(bp), round(bp, 3)), "Table_dbRDA_biplot_scores")
  mult <- 0.8 * max(abs(as.matrix(s))) / max(abs(as.matrix(bp)))
  bp <- bp * mult; bp$lab <- rownames(bp)
  s$SBA <- factor(cells$SBA_grid, levels = SBA_LEVELS)
  p <- ggplot(s, aes(dbRDA1, dbRDA2)) +
    geom_hline(yintercept = 0, colour = GRID) + geom_vline(xintercept = 0, colour = GRID) +
    geom_point(aes(colour = SBA), size = 1.8, alpha = 0.8) +
    geom_segment(data = bp, aes(0, 0, xend = dbRDA1, yend = dbRDA2), inherit.aes = FALSE,
                 arrow = grid::arrow(length = grid::unit(2, "mm")), colour = INK) +
    geom_text(data = bp, aes(dbRDA1 * 1.1, dbRDA2 * 1.1, label = lab), inherit.aes = FALSE, size = 3.3, colour = INK) +
    scale_colour_manual(values = SBA_COL, name = "Atlantic Seabed Area", drop = TRUE) +
    labs(x = sprintf("dbRDA1 (%.1f%%)", prop[1]), y = sprintf("dbRDA2 (%.1f%%)", prop[2])) +
    coord_equal() + theme_thesis() + guides(colour = guide_legend(nrow = 1))
  save_fig(p, "Fig_R3_dbRDA_triplot", 8, 7)
})

# D5 variance partitioning (values from table tab:varpart) ---------------------------
step("D5 Fig_R3_varpart", {
  d <- data.frame(fraction = c("Effort only", "Water column and food, pure", "Shared", "Terrain, pure"),
                  R2 = c(1.54, 2.17, 0.75, 0.71))
  d$fraction <- factor(d$fraction, levels = rev(d$fraction))
  p <- ggplot(d, aes(R2, fraction)) + geom_col(fill = PAL8[1], width = 0.6) +
    geom_text(aes(label = sprintf("%.2f %%", R2)), hjust = -0.15, size = 3.4, colour = INK) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
    labs(x = expression("Adjusted "*R^2*" (%)"), y = NULL,
         caption = "Unexplained: 94.8 % (190 cells, binary Bray-Curtis)") + theme_thesis()
  save_fig(p, "Fig_R3_varpart", 7, 3.2)
})

# D6 PCA-Biplot ---------------------------------------------------------------------
step("D6 Fig_R4_PCA_biplot", {
  e <- get_env(); ok <- complete.cases(e[, PRED]); e <- e[ok, ]
  pc <- prcomp(e[, PRED], scale. = TRUE)
  ve <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  write_tab(cbind(predictor = rownames(pc$rotation), round(as.data.frame(pc$rotation[, 1:3]), 3)), "Table_PCA_loadings")
  write_tab(data.frame(PC = paste0("PC", seq_along(ve)), variance_pct = round(ve, 1)), "Table_PCA_variance")
  sc <- as.data.frame(pc$x[, 1:2]); sc$cluster <- e$cluster
  ld <- as.data.frame(pc$rotation[, 1:2]) * 0.85 * max(abs(pc$x[, 1:2])); ld$lab <- rownames(pc$rotation)
  p <- ggplot(sc, aes(PC1, PC2)) +
    geom_point(aes(colour = cluster), size = 0.9, alpha = 0.5) +
    geom_segment(data = ld, aes(0, 0, xend = PC1, yend = PC2), inherit.aes = FALSE,
                 arrow = grid::arrow(length = grid::unit(2, "mm")), colour = INK, linewidth = 0.6) +
    geom_label(data = ld, aes(PC1 * 1.12, PC2 * 1.12, label = lab), inherit.aes = FALSE, size = 3,
               label.size = 0, fill = "white", alpha = 0.85, colour = INK) +
    scale_colour_manual(values = CL_COL, name = NULL) +
    labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2])) +
    coord_equal() + theme_thesis() +
    guides(colour = guide_legend(nrow = 2, override.aes = list(size = 3, alpha = 1)))
  save_fig(p, "Fig_R4_PCA_biplot", 8, 7.5)
})

# D7 variables per cluster -----------------------------------------------------------
step("D7 Fig_R4_cluster_boxplots", {
  e <- get_env()
  d <- e[, c("cluster", PRED)] |> pivot_longer(-cluster, names_to = "variable", values_to = "value")
  d$variable <- factor(d$variable, levels = PRED)
  p <- ggplot(d, aes(cluster, value, fill = cluster)) +
    geom_boxplot(outlier.size = 0.4, outlier.alpha = 0.4, linewidth = 0.35) +
    facet_wrap(~variable, scales = "free_y", nrow = 2) +
    scale_fill_manual(values = CL_COL, name = NULL) +
    scale_x_discrete(labels = function(x) sub(" .*", "", x)) +
    labs(x = NULL, y = NULL) + theme_thesis() + guides(fill = guide_legend(nrow = 2))
  save_fig(p, "Fig_R4_cluster_boxplots", 10, 6.5)
})

# D8 Distance decay -----------------------------------------------------------------
step("D8 Fig_R4_distance_decay", {
  need_pkg("vegan"); need_pkg("sf")
  cells <- get_comm_cells()
  comm <- get_comm_matrix(cells$grid_id)
  cells <- cells[match(rownames(comm), as.character(cells$grid_id)), ]
  dis <- as.matrix(vegan::vegdist(comm, method = "bray", binary = TRUE))
  ll <- lonlat(cells)
  pts <- sf::st_as_sf(ll, coords = c("longitude", "latitude"), crs = 4326)
  suppressMessages(sf::sf_use_s2(TRUE))
  geo <- matrix(as.numeric(sf::st_distance(pts)), nrow(ll)) / 1000
  envd <- as.matrix(dist(scale(get_predictors(cells))))
  ut <- upper.tri(dis)
  d <- data.frame(dissim = dis[ut], geo = geo[ut], env = envd[ut])
  long <- bind_rows(
    data.frame(panel = "(a) Geographic distance (km)", x = d$geo, y = d$dissim),
    data.frame(panel = "(b) Environmental distance (standardized)", x = d$env, y = d$dissim))
  p <- ggplot(long, aes(x, y)) +
    geom_point(size = 0.3, alpha = 0.08, colour = INK2) +
    geom_smooth(colour = PAL8[2], linewidth = 0.9, se = TRUE) +
    facet_wrap(~panel, scales = "free_x") +
    labs(x = NULL, y = "Community dissimilarity (binary S\u00f8rensen)",
         caption = sprintf("%d cells, %s cell pairs", nrow(comm), format(nrow(d), big.mark = ","))) +
    theme_thesis()
  save_fig(p, "Fig_R4_distance_decay", 10, 4.6)
})

# D9 synthesis of explained variance (values from the results) -------------------------
step("D9 Fig_D1_explained_variance", {
  d <- data.frame(grouping = c("Six environmental variables (190 cells)", "Atlantic Seabed Areas (472 cells)",
                               "Environmental clusters (190 cells)", "Terrain classes (190 cells)"),
                  R2 = c(6.09, 4.05, 3.77, 1.62))
  d$grouping <- factor(d$grouping, levels = rev(d$grouping))
  p <- ggplot(d, aes(R2, grouping)) + geom_col(fill = PAL8[1], width = 0.6) +
    geom_text(aes(label = sprintf("%.1f %%", R2)), hjust = -0.15, size = 2.5, colour = INK) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
    labs(x = expression("Explained variation, unadjusted "*R^2*" (%)"), y = NULL) + theme_thesis()
  save_fig(p, "Fig_D1_explained_variance", 8, 3.2)
})


# ==============================================================================
# Part C  figures from RQ1 and RQ2 at print size (without built-in titles)
# ==============================================================================
# F01 share of the qualifying deep-sea ABNJ area in occupied cells (Fig. 3.4)
step("C1 F01_spatial_grid_coverage", {
  sp <- rd(file.path(DIRS$rq1, "04_spatial_grid_coverage_long.csv"))
  sp <- sp[is.finite(sp$spatial_grid_coverage_pct) & sp$deep_abnj_area_km2 > 0, ]
  sp$grid <- factor(sp$grid_km, levels = c(50, 75), labels = c("50-km grid", "75-km grid"))
  set.seed(1)
  p <- ggplot(sp, aes(grid, spatial_grid_coverage_pct)) +
    geom_boxplot(width = 0.45, outlier.shape = NA, fill = "#dfe9f5", colour = INK2, linewidth = 0.4) +
    geom_jitter(width = 0.12, height = 0, alpha = 0.7, size = 1.3, colour = PAL8[1]) +
    scale_y_continuous(labels = function(x) paste0(x, " %"), limits = c(0, 100)) +
    labs(x = NULL, y = "Qualifying deep-sea ABNJ area\nin occupied grid cells") + theme_thesis()
  save_fig(p, "F01_spatial_grid_coverage", 8, 5.5)
})

# F02 SC80 per EBSA, coordinates as sampling units (Fig. 3.5)
step("C2 F02_SC80_coordinates_CI", {
  sc <- rd(file.path(DIRS$rq1, "02_sampling_unit_sensitivity_full.csv"))
  sc <- sc[sc$unit_variant == sc$unit_variant[1] & sc$sampling_method == "coordinates" &
             as.logical(sc$eligible_SC80) %in% TRUE, ]
  sc$NAME <- ifelse(grepl("Abrolhos", sc$NAME, ignore.case = TRUE),
                    "Abrolhos Bank and Vitória-Trindade Chain", sc$NAME)
  sc$label <- paste0(sc$NAME, " (n = ", format(sc$sampling_units, big.mark = ",", trim = TRUE), ")")
  sc <- sc[order(sc$standardized_richness_SC80), ]
  sc$label <- factor(sc$label, levels = unique(sc$label))
  sc$status <- factor(sc$status, levels = c("rarefaction", "extrapolation"))
  p <- ggplot(sc, aes(standardized_richness_SC80, label)) +
    geom_errorbarh(aes(xmin = SC80_LCL, xmax = SC80_UCL), height = 0.25, linewidth = 0.45, colour = INK2) +
    geom_point(aes(shape = status), size = 1.8, colour = INK, fill = "white", stroke = 0.6) +
    scale_shape_manual(values = c(rarefaction = 16, extrapolation = 21), labels = c(rarefaction = "Interpolated (rarefaction)", extrapolation = "Extrapolated"), name = "SC80 estimate", drop = FALSE) +
    guides(shape = guide_legend(title.position = "top")) +
    labs(x = "SC80 species richness (95 % bootstrap CI)", y = NULL) + theme_thesis()
  save_fig(p, "F02_SC80_coordinates_CI", 10, 8)
})

# Observed species number per 100 km cell and SBA (Fig. 3.6)
step("C3 rq2_richness_per_cell", {
  g <- rd(file.path(DIRS$rq2, "06_grid_cell_sampling_and_richness_summary.csv"))
  g <- g[as.logical(g$retain_for_community) %in% TRUE, ]
  g$SBA_grid <- factor(g$SBA_grid, levels = SBA_LEVELS)
  g <- g[!is.na(g$SBA_grid), ]
  set.seed(1)
  p <- ggplot(g, aes(SBA_grid, n_species)) +
    geom_boxplot(aes(fill = SBA_grid), outlier.shape = NA, width = 0.6, alpha = 0.45,
                 colour = INK2, linewidth = 0.35) +
    geom_jitter(width = 0.15, height = 0, size = 0.7, alpha = 0.5, colour = INK) +
    scale_fill_manual(values = SBA_COL, guide = "none") +
    scale_y_log10(labels = scales::label_comma(), breaks = c(1, 3, 10, 30, 100, 300)) +
    labs(x = NULL, y = "Observed species per community cell (log scale)") + theme_thesis()
  save_fig(p, "rq2_richness_per_cell", 10, 7)
})

# ==============================================================================
# Part D  copy the thesis figures to 03_thesis/MA_Latex_final/figures
# ==============================================================================
step("Copy to 03_thesis/MA_Latex_final/figures", {
  dest <- file.path(dirname(normalizePath(ROOT)), "03_thesis", "MA_Latex_final", "figures")
  if (!dir.exists(dest)) stop("folder not found: ", dest)
  thesis_figs <- c("F01_spatial_grid_coverage", "F02_SC80_coordinates_CI", "rq2_richness_per_cell",
                   "Fig_R1_record_histograms", "Fig_R2_SC80_by_SBA", "Fig_R2_NMDS_zoom",
                   "Fig_R3_IRR_forest", "Fig_R3_gap_cells", "Fig_R3_dbRDA_marginal",
                   "Fig_R4_k_selection", "Fig_R4_SBA_cluster_heatmap", "Fig_R4_distance_decay",
                   "Fig_D1_explained_variance")
  src <- file.path(OUT, c(paste0(thesis_figs, ".pdf"), paste0(thesis_figs, ".png")))
  src <- src[file.exists(src)]
  ok <- file.copy(src, dest, overwrite = TRUE)
  message("  copied ", sum(ok), " files to ", dest)
})

# ==============================================================================
write.csv(LOG, file.path(OUT, "INDEX_extra_status.csv"), row.names = FALSE, fileEncoding = "UTF-8")
cat("\n==================== ZUSAMMENFASSUNG ====================\n")
print(LOG, row.names = FALSE, right = FALSE)
cat("\nSkipped steps: reason in column note; enter path/column above in CONFIGURATION.\n")