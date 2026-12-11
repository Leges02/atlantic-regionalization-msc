# ==============================================================================
# RQ2 add-on: expected species per 50 records (ES50) per 100-km grid cell
#
# Uses the same input, grid and species rule as RQ2_H2_Benthic_Differentiation.R:
#   - atlantic_benthos.csv (cleaned, 472,626 records)
#   - species level: taxonRank == "SPECIES" and valid accepted AphiaID
#   - 100 x 100 km grid in EPSG:6933 over the SBA extent (identical grid IDs)
#   - the 472 community cells retained in RQ2 (12_community_matrix_grid_metadata.csv)
# ES50 (Hurlbert 1971) = expected number of species in a random draw of 50 records.
# It is only defined for cells with at least 50 species-level records.
#
# Start: Rscript RQ2_ES50_per_cell.R   (working directory: masterthesis/RQ2)
# Output: results/RQ2_ES50/
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table); library(sf); library(vegan); library(ggplot2)
})
sf_use_s2(FALSE)

ES_N    <- 50                                   # records per rarefied draw
OUT     <- file.path("results", "RQ2_ES50"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
SBA_SHP <- "data/AtlanticSeabedAreas_WGS84.shp"
META    <- file.path("results", "RQ2_H2", "12_community_matrix_grid_metadata.csv")

# ---- 1. Species-level records -------------------------------------------------
x <- fread("data/atlantic_benthos.csv", na.strings = c("", "NA", "\\N"))
aph <- suppressWarnings(as.numeric(x$aphiaID_accepted))
x <- x[!is.na(taxonRank) & toupper(trimws(taxonRank)) == "SPECIES" &
         is.finite(aph) & aph > 0 & aph == floor(aph)]
x[, taxon_id := paste0("Aphia_", as.integer(aphiaID_accepted))]
cat("Species-level records:", nrow(x), "\n")

# ---- 2. Same 100-km grid as in RQ2 -------------------------------------------
sba  <- st_read(SBA_SHP, quiet = TRUE)
sbaE <- st_transform(sba, 6933)
grid <- st_make_grid(sbaE, cellsize = 100000, square = TRUE, what = "polygons") |>
  st_sf(geometry = _)
grid$grid_id <- sprintf("G%05d", seq_len(nrow(grid)))
grid <- grid[lengths(st_intersects(grid, st_union(sbaE))) > 0, ]

pts <- st_transform(st_as_sf(x, coords = c("longitude", "latitude"), crs = 4326, remove = FALSE), 6933)
pts$row <- seq_len(nrow(pts))
j <- st_join(pts[, "row"], grid["grid_id"], join = st_intersects, left = FALSE)
j <- as.data.table(st_drop_geometry(j))[order(row, grid_id)][, .SD[1], by = row]  # one cell per point
x[j$row, grid_id := j$grid_id]

# ---- 3. Restrict to the 472 RQ2 community cells ------------------------------
meta <- fread(META, sep = ";", encoding = "UTF-8")
x <- x[grid_id %in% meta$grid_id]
chk <- merge(x[, .(n_records_es = .N), by = grid_id], meta[, .(grid_id, n_records)], by = "grid_id")
cat("Cells matched:", nrow(chk), "of", nrow(meta),
    "| record counts identical to RQ2:", all(chk$n_records_es == chk$n_records), "\n")

# ---- 4. ES50 per cell -----------------------------------------------------------
cnt <- dcast(x[, .N, by = .(grid_id, taxon_id)], grid_id ~ taxon_id, value.var = "N", fill = 0)
m   <- as.matrix(cnt[, -1]); rownames(m) <- cnt$grid_id
n   <- rowSums(m)
es  <- rep(NA_real_, length(n)); ok <- n >= ES_N
es[ok] <- as.numeric(rarefy(m[ok, , drop = FALSE], sample = ES_N))

depth <- x[, .(depth_median = median(as.numeric(gebco_depth), na.rm = TRUE)), by = grid_id]
res <- data.table(grid_id = rownames(m), n_records = n, n_species = rowSums(m > 0), ES50 = es)
res <- merge(res, meta[, .(grid_id, SBA_grid)], by = "grid_id")
res <- merge(res, depth, by = "grid_id")
fwrite(res, file.path(OUT, "ES50_per_cell.csv"), sep = ";")

# ---- 5. Summaries -------------------------------------------------------------
e <- res[!is.na(ES50)]
sumtab <- data.table(
  cells_total = nrow(res), cells_with_ES50 = nrow(e),
  ES50_median = median(e$ES50), ES50_q25 = quantile(e$ES50, .25), ES50_q75 = quantile(e$ES50, .75),
  ES50_min = min(e$ES50), ES50_max = max(e$ES50),
  rho_ES50_records = cor(e$ES50, log(e$n_records), method = "spearman"),
  rho_obs_records  = cor(res$n_species, log(res$n_records), method = "spearman"),
  rho_ES50_depth   = cor(e$ES50, e$depth_median, method = "spearman"))
fwrite(sumtab, file.path(OUT, "ES50_summary.csv"), sep = ";")
print(sumtab)

by_sba <- e[, .(cells = .N, ES50_median = median(ES50), ES50_min = min(ES50), ES50_max = max(ES50)),
            by = SBA_grid][order(SBA_grid)]
fwrite(by_sba, file.path(OUT, "ES50_by_SBA.csv"), sep = ";"); print(by_sba)

e[, depth_band := cut(depth_median, c(500, 1000, 2000, 3000, 4000, 5000, Inf), right = FALSE, dig.lab = 5)]
by_depth <- e[, .(cells = .N, ES50_median = median(ES50)), by = depth_band][order(depth_band)]
fwrite(by_depth, file.path(OUT, "ES50_by_depth.csv"), sep = ";"); print(by_depth)

# ---- 6. Figures -----------------------------------------------------------------
g <- merge(grid, res, by = "grid_id")
p_map <- ggplot() +
  geom_sf(data = sbaE, fill = "grey95", colour = "grey60", linewidth = 0.2) +
  geom_sf(data = g[is.na(g$ES50), ], fill = "grey75", colour = NA) +
  geom_sf(data = g[!is.na(g$ES50), ], aes(fill = ES50), colour = NA) +
  scale_fill_viridis_c(name = "ES50") +
  labs(caption = "Grey cells: fewer than 50 species-level records") +
  theme_bw()
ggsave(file.path(OUT, "Fig_ES50_map.png"), p_map, width = 8, height = 8, dpi = 300)
ggsave(file.path(OUT, "Fig_ES50_map.pdf"), p_map, width = 8, height = 8)

p_dep <- ggplot(e, aes(depth_median, ES50)) +
  geom_point(alpha = 0.6) + geom_smooth(method = "loess", se = TRUE, colour = "black") +
  labs(x = "Median GEBCO depth of the cell (m)", y = "ES50") + theme_bw()
ggsave(file.path(OUT, "Fig_ES50_depth.png"), p_dep, width = 6, height = 4.5, dpi = 300)
ggsave(file.path(OUT, "Fig_ES50_depth.pdf"), p_dep, width = 6, height = 4.5)

writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
cat("Done. Outputs in", OUT, "\n")
