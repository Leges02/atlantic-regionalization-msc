# ==============================================================================
# RQ5_Geomorphology.R  -  additional analyses of the geomorphological component
# ==============================================================================
# Part 1  Variance partitioning: terrain (slope, relief) vs. water/food environment
#         (depth, temperature, oxygen, POC) after removing effort (dbRDA, binary Bray)
# Part 2  Pure terrain regionalization (k-means on slope + relief only),
#         stability, comparison with the environmental clusters, PERMANOVA against the community
# Part 3  Overlay with Harris et al. (2014) geomorphic features: base province and share of rough features
#
# Start:  Rscript RQ5_Geomorphology.R [PROJECT_FOLDER] [GAP=500|1000] [HARRIS_FOLDER]
#         HARRIS_ORDNER = folder with the Harris shapefiles/GPKG (one landform class per file,
#         file name = class name). If it is missing, part 3 is skipped.
#         Data source: "Global Seafloor Geomorphic Features - Blue Habitats" (Conservation International,
#         GRID-Arendal, Geoscience Australia; Harris et al. 2014), a ZIP with one shapefile per class.
#         (u. a. seamounts, ridges, canyons, slopes, shelfs, abysses, basins, plateaus, trenches ...);
#         Download e.g. via bluehabitats.org. Unzip and pass the folder as 3rd argument.
# Inputs (as produced in RQ2-RQ4):
#   <ROOT>/RQ3/results/RQ3[_gap1000]/all_matched_01_analysis_cells.csv
#   <ROOT>/RQ3/results/RQ3[_gap1000]/RQ3_RQ4_environment_1deg_gapfiltered.csv
#   <ROOT>/RQ4/results/RQ4[_gap1000]/environmental_clusters_k4.csv
#   <ROOT>/RQ4/results/RQ4[_gap1000]/H5_benthic_validation/02_H5_analysis_cells.csv
#   11_community_matrix_long_presence_absence.csv (RQ2 results, searched for)
# Ausgabe: <ROOT>/RQ5_geomorphology/results[_gap1000]/
# Packages: vegan, dplyr, MASS, cluster; part 3 also sf.
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
ROOT <- if (length(args) >= 1L) args[1] else "~/masterthesis_final_version/02_analysis"
GAP  <- if (length(args) >= 2L) as.integer(args[2]) else 500L
HARRIS_DIR <- if (length(args) >= 3L) args[3] else file.path(ROOT, "data", "Harris2014")
if (!dir.exists(ROOT)) stop("Project folder not found: ", ROOT, call. = FALSE)
if (!GAP %in% c(500L, 1000L)) stop("GAP must be 500 or 1000.", call. = FALSE)

suppressPackageStartupMessages({ library(vegan); library(dplyr); library(MASS) })
N_PERM <- 999; SEED <- 2026; K_BOOT <- 100
K_TERRAIN <- NA   # NA = k with highest silhouette from 3:6; otherwise set a fixed number (e.g. 4)

sfx <- if (GAP == 1000L) "_gap1000" else ""
RQ3D <- file.path(ROOT, "RQ3", "results", paste0("RQ3", sfx))
RQ4D <- file.path(ROOT, "RQ4", "results", paste0("RQ4", sfx))
OUT  <- file.path(ROOT, "RQ5_geomorphology", paste0("results", sfx))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

rd <- function(path) {
  if (!file.exists(path)) stop("File missing: ", path, call. = FALSE)
  lines <- iconv(readLines(path, warn = FALSE, encoding = "UTF-8"), "UTF-8", "UTF-8", sub = "")
  lines[1] <- sub("^\\ufeff", "", lines[1])
  sep <- if (grepl(";", lines[1], fixed = TRUE)) ";" else ","
  read.csv(text = lines, sep = sep, check.names = FALSE, stringsAsFactors = FALSE, encoding = "UTF-8")
}
w <- function(x, name) write.csv(x, file.path(OUT, name), row.names = FALSE)
STATUS <- character()
part <- function(name, expr) {
  r <- tryCatch({ force(expr); "OK" }, error = function(e) paste("ERROR:", conditionMessage(e)))
  STATUS[name] <<- r; if (r != "OK") message("\n*** ", name, ": ", r)
}

# --- Eingaben ----------------------------------------------------------------------
cells <- rd(file.path(RQ3D, "all_matched_01_analysis_cells.csv"))
req <- c("grid_id", "SBA_grid", "longitude", "latitude", "log_effort", "lat_band",
         "gebco_mean_bottom_depth_m", "temperature_C", "oxygen_umol_kg", "log10_poc_flux",
         "log1p_slope", "local_relief_mean_m", "z_1", "z_2", "z_3", "z_4", "z_5", "z_6")
miss <- setdiff(req, names(cells)); if (length(miss)) stop("Columns missing: ", paste(miss, collapse = ", "))
cells$lat_band <- factor(cells$lat_band)

cm_path <- list.files(ROOT, "^11_community_matrix_long_presence_absence\\.csv$", recursive = TRUE, full.names = TRUE)
if (!length(cm_path)) stop("11_community_matrix_long_presence_absence.csv not found under ", ROOT, " found")
cm <- rd(cm_path[1])
cm <- cm[cm$grid_id %in% cells$grid_id & cm$presence > 0, c("grid_id", "taxon_id")]
cm <- distinct(cm)
tax_n <- table(cm$taxon_id); cm <- cm[cm$taxon_id %in% names(tax_n)[tax_n >= 2], ]
mat <- as.matrix(unclass(table(factor(cm$grid_id, levels = cells$grid_id), cm$taxon_id)))
mat[mat > 0] <- 1
keep <- rowSums(mat) > 0
cells <- cells[keep, ]; mat <- mat[keep, , drop = FALSE]; cells$lat_band <- droplevels(cells$lat_band)
cat(sprintf("\nGAP %d m: %d cells, %d taxa in the community matrix\n", GAP, nrow(cells), ncol(mat)))
sm <- file.path(RQ3D, "00_RQ3_ANALYSIS_SUMMARY.csv")
if (file.exists(sm)) {
  s <- rd(sm); s <- s[s$analysis == "all_matched", ]
  if (nrow(s) && (s$n_cells != nrow(cells) || s$n_taxa != ncol(mat)))
    warning(sprintf("Deviation from RQ3: expected %d cells / %d taxa, here %d / %d",
                    s$n_cells, s$n_taxa, nrow(cells), ncol(mat)), call. = FALSE)
}
d <- vegdist(mat, method = "bray", binary = TRUE)
ctrl_free <- how(nperm = N_PERM)
ctrl_lat  <- how(nperm = N_PERM, blocks = cells$lat_band)
ptest <- function(ord, ctrl, seed) { set.seed(seed); anova(ord, permutations = ctrl) }

# ================================================================================
# TEIL 1: Varianzaufteilung
# ================================================================================
part("Teil1_varpart", {
  dat <- cells
  f_env <- c("z_1", "z_2", "z_3", "z_4"); f_ter <- c("z_5", "z_6")
  fit <- function(rhs, cond = "log_effort") {
    f <- as.formula(paste("d ~", paste(rhs, collapse = " + "),
                          if (length(cond)) paste("+ Condition(", paste(cond, collapse = " + "), ")") else ""))
    dbrda(f, data = dat, add = "lingoes")
  }
  adj <- function(rhs) {  # adjusted R2 of the full model incl. effort
    f <- as.formula(paste("d ~", paste(c(rhs, "log_effort"), collapse = " + ")))
    RsquareAdj(dbrda(f, data = dat, add = "lingoes"))$adj.r.squared
  }
  R_F <- adj(character()); R_EF <- adj(f_env); R_TF <- adj(f_ter); R_ETF <- adj(c(f_env, f_ter))
  frac <- data.frame(
    fraction = c("Effort only (conditioned)", "Water column + food only (pure)", "Terrain only (pure)",
                 "Shared water column/food x terrain", "Unexplained"),
    adj_R2 = c(R_F, R_ETF - R_TF, R_ETF - R_EF, R_EF + R_TF - R_F - R_ETF, 1 - R_ETF))
  frac$note <- c("log record count", "depth, temperature, oxygen, POC flux (given terrain and effort)",
                 "log slope, local relief (given water column/food and effort)",
                 "overlap between the two blocks (given effort)", "1 - adj. R2 of the full model")
  w(frac, "T1_varpart_fractions.csv"); print(frac, row.names = FALSE)

  tests <- do.call(rbind, lapply(list(
    list("Terrain, pure (given water column/food + effort)", f_ter, c(f_env, "log_effort")),
    list("Water column/food, pure (given terrain + effort)", f_env, c(f_ter, "log_effort")),
    list("Terrain alone (given effort)", f_ter, "log_effort"),
    list("Water column/food alone (given effort)", f_env, "log_effort")), function(x) {
      o <- fit(x[[2]], x[[3]])
      a <- ptest(o, ctrl_free, SEED); b <- ptest(o, ctrl_lat, SEED + 1)
      data.frame(test = x[[1]], df = a$Df[1], pseudo_F = a$F[1],
                 R2_constrained = o$CCA$tot.chi / o$tot.chi, adj_R2 = RsquareAdj(o)$adj.r.squared,
                 p_free = a$`Pr(>F)`[1], p_latitude_restricted = b$`Pr(>F)`[1])
    }))
  w(tests, "T1_varpart_tests.csv"); print(tests, row.names = FALSE)
  cat("\nNote: adj. R2 of the pure fractions can be slightly negative (noise); read as ~0.\n")
})

# ================================================================================
# TEIL 2: Reine Terrain-Regionalisierung
# ================================================================================
ari <- function(a, b) {
  tab <- table(a, b); n <- sum(tab); cc <- function(x) x * (x - 1) / 2
  sc <- sum(cc(tab)); sa <- sum(cc(rowSums(tab))); sb <- sum(cc(colSums(tab)))
  e <- sa * sb / cc(n); (sc - e) / ((sa + sb) / 2 - e)
}
part("Teil2_terrain_regions", {
  env1 <- rd(file.path(RQ3D, "RQ3_RQ4_environment_1deg_gapfiltered.csv"))
  env1 <- env1[is.finite(env1$slope_mean_deg) & is.finite(env1$local_relief_mean_m), ]
  tr <- function(sl, re) cbind(s = log1p(sl), r = log1p(re))
  X <- tr(env1$slope_mean_deg, env1$local_relief_mean_m)
  mu <- colMeans(X); sdv <- apply(X, 2, sd); Z <- scale(X, mu, sdv)
  set.seed(SEED)
  sub <- sample(nrow(Z), min(3000, nrow(Z)))
  dsub <- dist(Z[sub, ])
  diag_k <- do.call(rbind, lapply(3:6, function(k) {
    km <- kmeans(Z, k, nstart = 50, iter.max = 100)
    ch <- (km$betweenss / (k - 1)) / (km$tot.withinss / (nrow(Z) - k))
    sil <- mean(cluster::silhouette(km$cluster[sub], dsub)[, 3])
    boot <- replicate(K_BOOT, {
      i <- sample(nrow(Z), round(0.8 * nrow(Z)))
      kb <- kmeans(Z[i, ], k, nstart = 10, iter.max = 100)
      ctr <- kb$centers
      lab <- apply(Z, 1, function(z) which.min(colSums((t(ctr) - z)^2)))
      ari(km$cluster, lab)
    })
    data.frame(k = k, variance_explained = km$betweenss / km$totss, CH = ch,
               mean_silhouette = sil, mean_ARI_bootstrap = mean(boot), min_cluster_size = min(km$size))
  }))
  w(diag_k, "T2_terrain_kmeans_diagnostics.csv"); print(round(diag_k, 3), row.names = FALSE)
  K <- if (is.na(K_TERRAIN)) diag_k$k[which.max(diag_k$mean_silhouette)] else K_TERRAIN
  cat(sprintf("\nTerrain-k = %d (%s)\n", K, if (is.na(K_TERRAIN)) "highest silhouette" else "fest gesetzt"))
  set.seed(SEED); km <- kmeans(Z, K, nstart = 100, iter.max = 100)
  ord_lab <- order(tapply(env1$local_relief_mean_m, km$cluster, mean))   # T1 = glatt ... TK = rau
  lab_map <- setNames(paste0("T", seq_len(K)), ord_lab)
  env1$terrain_class <- unname(lab_map[as.character(km$cluster)])
  prof <- env1 %>% group_by(terrain_class) %>%
    summarise(cells = n(), slope_deg = mean(slope_mean_deg), relief_m = mean(local_relief_mean_m),
              depth_m = mean(gebco_mean_bottom_depth_m), temperature_C = mean(temperature_C), .groups = "drop")
  w(prof, "T2_terrain_class_profiles.csv"); print(as.data.frame(prof), row.names = FALSE)
  w(env1[, c("cell_id", "longitude", "latitude", "terrain_class")], "T2_terrain_classes_1deg_cells.csv")   # for the ArcGIS map

  # Comparison with the environmental clusters (1-degree cells)
  ecl <- rd(file.path(RQ4D, "environmental_clusters_k4.csv"))
  m <- merge(env1[, c("cell_id", "terrain_class")], ecl[, c("cell_id", "cluster")], by = "cell_id")
  ct <- table(Terrain = m$terrain_class, Environment = m$cluster)
  w(as.data.frame.matrix(ct) |> tibble::rownames_to_column("terrain_class"), "T2_terrain_vs_environment_crosstab.csv")
  ari_te <- ari(m$terrain_class, m$cluster)
  cat(sprintf("\nARI terrain classes vs. environmental clusters: %.3f\n", ari_te)); print(ct)

  # Assign community cells by their own terrain values
  # log1p_slope of the cells is log1p(slope in degrees) -> corresponds to log1p(slope_mean_deg)
  Xc <- scale(cbind(s = cells$log1p_slope, r = log1p(cells$local_relief_mean_m)), mu, sdv)
  lab <- apply(Xc, 1, function(z) which.min(colSums((t(km$centers) - z)^2)))
  cells$terrain_class <- factor(unname(lab_map[as.character(lab)]), levels = paste0("T", seq_len(K)))
  tc <- as.data.frame(table(terrain_class = cells$terrain_class)); names(tc)[2] <- "community_cells"
  w(tc, "T2_terrain_class_community_cells.csv"); print(tc, row.names = FALSE)
  if (any(tc$community_cells < 10)) warning("Terrain class with < 10 community cells: read results with caution.", call. = FALSE)

  # Test against the community; comparison with the environmental clusters of the same cells
  h5 <- rd(file.path(RQ4D, "H5_benthic_validation", "02_H5_analysis_cells.csv"))
  cells$env_cluster <- factor(h5$cluster[match(cells$grid_id, h5$grid_id)])
  one <- function(label, grp, ok) {
    ix <- ok & !is.na(grp); g <- droplevels(factor(grp[ix])); dd <- as.dist(as.matrix(d)[ix, ix])
    dat <- cells[ix, ]; dat$g <- g
    set.seed(SEED);     a <- adonis2(dd ~ g, data = dat, permutations = ctrl_free_n(sum(ix)))
    set.seed(SEED + 1); b <- adonis2(dd ~ g, data = dat, permutations = how(nperm = N_PERM, blocks = droplevels(dat$lat_band)))
    set.seed(SEED + 2); e <- adonis2(dd ~ log_effort + g, data = dat, by = "terms", permutations = ctrl_free_n(sum(ix)))
    bd <- betadisper(dd, g); set.seed(SEED + 3); pd <- permutest(bd, permutations = N_PERM)
    data.frame(classification = label, n_cells = sum(ix), n_classes = nlevels(g),
               R2 = a$R2[1], pseudo_F = a$F[1], p_free = a$`Pr(>F)`[1], p_latitude_restricted = b$`Pr(>F)`[1],
               R2_after_effort = e$R2[2], p_after_effort = e$`Pr(>F)`[2],
               PERMDISP_F = pd$tab$F[1], PERMDISP_p = pd$tab$`Pr(>F)`[1])
  }
  ctrl_free_n <- function(n) how(nperm = N_PERM)
  allok <- rep(TRUE, nrow(cells))
  res <- rbind(one("Terrain classes (slope, relief only)", cells$terrain_class, allok),
               one("Environmental clusters (six variables), same cells", cells$env_cluster, allok))
  w(res, "T2_terrain_vs_environment_PERMANOVA.csv"); print(res, row.names = FALSE)
})

# ================================================================================
# TEIL 3: Harris et al. (2014) Geomorphic Features
# ================================================================================
part("Teil3_harris_overlay", {
  if (!dir.exists(HARRIS_DIR)) stop("Harris folder not found (", HARRIS_DIR, "). Give a third argument; part 3 skipped.")
  suppressPackageStartupMessages(library(sf)); suppressMessages(sf_use_s2(FALSE))
  fl <- list.files(HARRIS_DIR, "\\.(shp|gpkg)$", recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  if (!length(fl)) stop("No .shp/.gpkg in ", HARRIS_DIR)
  # 100 km cells as squares around the cell centres (EPSG:6933), identical to the RQ2/RQ3 grid
  pts <- st_transform(st_as_sf(cells, coords = c("longitude", "latitude"), crs = 4326), 6933)
  xy <- st_coordinates(pts)
  sq <- lapply(seq_len(nrow(xy)), function(i) st_polygon(list(rbind(
    xy[i, ] + c(-5e4, -5e4), xy[i, ] + c(5e4, -5e4), xy[i, ] + c(5e4, 5e4), xy[i, ] + c(-5e4, 5e4), xy[i, ] + c(-5e4, -5e4)))))
  grid <- st_sf(grid_id = cells$grid_id, geometry = st_sfc(sq, crs = 6933))
  frac <- matrix(0, nrow(grid), 0, dimnames = list(grid$grid_id, NULL)); cls_names <- character()
  for (f in fl) {
    cls <- tools::file_path_sans_ext(basename(f))
    x <- tryCatch(st_make_valid(st_transform(st_read(f, quiet = TRUE), 6933)), error = function(e) NULL)
    if (is.null(x) || !nrow(x)) { message("  skipped: ", cls); next }
    x <- st_union(st_geometry(x))                                   # merge overlapping objects of a class
    hit <- lengths(st_intersects(grid, x)) > 0
    v <- numeric(nrow(grid))
    if (any(hit)) v[hit] <- as.numeric(st_area(st_intersection(grid[hit, ], x))) / 1e10
    frac <- cbind(frac, v); cls_names <- c(cls_names, cls); colnames(frac) <- cls_names
    message(sprintf("  %-40s %4d cells touched", cls, sum(hit)))
  }
  fr <- as.data.frame(frac); fr$grid_id <- rownames(frac)
  w(fr, "T3_harris_cell_class_fractions.csv")

  # Harris data consist of (a) four base provinces (shelf, slope, abyss, hadal) that divide the seafloor
  # almost without gaps, (b) overlapping individual features (seamounts, canyons, ...) and
  # (c) possibly an auxiliary classification ("Abyssal_Classification") that is not a landform and is excluded.
  low <- tolower(cls_names)
  BASE <- cls_names[low %in% c("shelf", "slope", "abyss", "hadal")]
  RUGGED <- cls_names[low %in% c("canyons", "escarpments", "ridges", "seamounts", "spreading_ridges", "rift_valleys",
                                 "trenches", "troughs", "terraces", "guyots")]
  cat("\nBasis-Provinzen:", paste(BASE, collapse = ", "), "\nRough features:", paste(RUGGED, collapse = ", "),
      "\nAusgeschlossen:", paste(setdiff(cls_names, c(BASE, RUGGED)), collapse = ", "), "\n")
  cov_tab <- data.frame(class = cls_names, mean_fraction = colMeans(frac), cells_touched = colSums(frac > 0),
                        cells_over_10pct = colSums(frac > 0.1),
                        role = ifelse(cls_names %in% BASE, "base province", ifelse(cls_names %in% RUGGED, "rugged feature", "not used")))
  w(cov_tab, "T3_harris_class_coverage.csv"); print(cov_tab, row.names = FALSE)

  dat <- data.frame(grid_id = cells$grid_id, log_effort = cells$log_effort, n_species = cells$n_species)
  dat$base_province <- if (length(BASE)) BASE[max.col(frac[, BASE, drop = FALSE], ties.method = "first")] else NA
  dat$rugged_fraction <- pmin(rowSums(frac[, RUGGED, drop = FALSE]), 1)
  dat$rugged_any10 <- dat$rugged_fraction > 0.10
  w(dat, "T3_harris_cell_summary.csv")
  tabc <- as.data.frame(table(base_province = dat$base_province, useNA = "ifany")); names(tabc)[2] <- "community_cells"
  w(tabc, "T3_harris_base_province_counts.csv"); print(tabc, row.names = FALSE)
  cat(sprintf("\nCells with > 10 %% rough features: %d of %d\n", sum(dat$rugged_any10), nrow(dat)))

  out <- list()
  # (a) base province (only classes with >= 10 cells)
  big <- names(which(table(dat$base_province) >= 10)); ok <- dat$base_province %in% big
  if (length(big) >= 2) {
    dd <- as.dist(as.matrix(d)[ok, ok]); g <- factor(dat$base_province[ok]); lb <- droplevels(cells$lat_band[ok])
    set.seed(SEED);     a <- adonis2(dd ~ g, permutations = how(nperm = N_PERM))
    set.seed(SEED + 1); b <- adonis2(dd ~ g, permutations = how(nperm = N_PERM, blocks = lb))
    e <- adonis2(dd ~ log_effort + g, data = data.frame(log_effort = cells$log_effort[ok], g = g), by = "terms", permutations = how(nperm = N_PERM))
    out[[1]] <- data.frame(test = paste("Base province:", paste(big, collapse = " vs ")), n_cells = sum(ok), R2 = a$R2[1], pseudo_F = a$F[1],
                           p_free = a$`Pr(>F)`[1], p_latitude_restricted = b$`Pr(>F)`[1], R2_after_effort = e$R2[2], p_after_effort = e$`Pr(>F)`[2])
  } else message("  Base province: fewer than 2 classes with >= 10 cells, test skipped")
  # (b) share of rough features as continuous predictor, after removing effort
  dat$rf <- as.numeric(scale(dat$rugged_fraction))
  o <- dbrda(d ~ rf + Condition(log_effort), data = dat, add = "lingoes")
  a <- ptest(o, ctrl_free, SEED + 4); b <- ptest(o, ctrl_lat, SEED + 5)
  out[[length(out) + 1]] <- data.frame(test = "Rugged-feature fraction (Harris; continuous), given effort", n_cells = nrow(dat),
      R2 = o$CCA$tot.chi / o$tot.chi, pseudo_F = a$F[1], p_free = a$`Pr(>F)`[1], p_latitude_restricted = b$`Pr(>F)`[1],
      R2_after_effort = NA, p_after_effort = NA)
  # (c) in addition to depth/temperature/oxygen/POC and to slope/relief?
  dd2 <- cbind(cells[, c("z_1", "z_2", "z_3", "z_4", "z_5", "z_6", "log_effort")], rf = dat$rf)
  o2 <- dbrda(d ~ rf + Condition(z_1 + z_2 + z_3 + z_4 + z_5 + z_6 + log_effort), data = dd2, add = "lingoes")
  a2 <- ptest(o2, ctrl_free, SEED + 6); b2 <- ptest(o2, ctrl_lat, SEED + 7)
  out[[length(out) + 1]] <- data.frame(test = "Rugged-feature fraction, given all six predictors + effort", n_cells = nrow(dat),
      R2 = o2$CCA$tot.chi / o2$tot.chi, pseudo_F = a2$F[1], p_free = a2$`Pr(>F)`[1], p_latitude_restricted = b2$`Pr(>F)`[1],
      R2_after_effort = NA, p_after_effort = NA)
  res <- do.call(rbind, out); w(res, "T3_harris_tests.csv"); print(res, row.names = FALSE)
  # (d) Richness
  m0 <- glm.nb(n_species ~ log_effort, data = dat); m1 <- glm.nb(n_species ~ log_effort + rf, data = dat)
  lr <- anova(m0, m1); co <- as.data.frame(summary(m1)$coefficients); co$term <- rownames(co); co$IRR <- exp(co$Estimate)
  w(co, "T3_harris_richness_NB_coefficients.csv")
  w(data.frame(LR_stat = lr$`LR stat.`[2], df = lr$`   df`[2], p = lr$`Pr(Chi)`[2]), "T3_harris_richness_NB_LRT.csv")
  cat("\nRichness ~ effort + share of rough features (z value), LR test p =", signif(lr$`Pr(Chi)`[2], 3), "\n")
})

cat("\n=============== RQ5 Geomorphologie ===============\n")
print(data.frame(teil = names(STATUS), status = unname(STATUS)), row.names = FALSE, right = FALSE)
cat("\nAusgabe:", OUT, "\n")
writeLines(c(paste("GAP", GAP), paste(names(STATUS), STATUS, sep = ": ")), file.path(OUT, "STATUS.txt"))
