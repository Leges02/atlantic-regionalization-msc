# Hypsometry of the Atlantic study area (GEBCO_2026)
# --------------------------------------------------
# Share of the study-area polygon in three depth classes:
#   1 = shallower than 500 m (incl. any land cells inside the polygon)
#   2 = 500-5,000 m
#   3 = deeper than 5,000 m
# Cell areas are computed geodesically with terra::cellSize, so no
# reprojection is needed (equivalent to an equal-area calculation).
#
# Usage (from the folder 02_analysis):
#   Rscript Rscripts/hypsometry_study_area.R [DATA_FOLDER]
# Without an argument, RQ3/data is used. The folder must contain
# GEBCO_2026.nc and atlantic_polygon.shp (sources: README.md).

library(terra)
terraOptions(progress = 1)   # show progress bars

args       <- commandArgs(trailingOnly = TRUE)
data_dir   <- if (length(args) >= 1L) args[[1]] else file.path("RQ3", "data")
gebco_nc   <- file.path(data_dir, "GEBCO_2026.nc")
study_area <- file.path(data_dir, "atlantic_polygon.shp")
stopifnot(file.exists(gebco_nc), file.exists(study_area))
agg_factor <- 8   # 15 arc-sec x 8 = 2 arc-min (~3.7 km); plenty for area shares

# 1  read data
g   <- rast(gebco_nc)
if (nlyr(g) > 1) g <- g[["elevation"]]
pol <- vect(study_area)
pol <- project(pol, crs(g))

# 2  crop to the polygon extent, coarsen, then mask to the polygon
message("Cropping ...");     g <- crop(g, pol)
message("Aggregating ...");  g <- aggregate(g, fact = agg_factor, fun = "mean", na.rm = TRUE)
message("Masking ...");      g <- mask(g, pol)

# 3  classify: [-Inf,-5000) -> 3, [-5000,-500) -> 2, [-500,Inf) -> 1
rcl <- rbind(c(-Inf, -5000, 3),
             c(-5000, -500, 2),
             c(-500,  Inf,  1))
cls <- classify(g, rcl, right = FALSE)

# 4  area per class (km2, geodesic)
message("Computing areas ...")
area <- cellSize(cls, unit = "km")
z    <- zonal(area, cls, fun = "sum", na.rm = TRUE)
names(z) <- c("class", "area_km2")
z$label     <- c("shallower than 500 m", "500-5,000 m", "deeper than 5,000 m")[z$class]
z$area_Mkm2 <- round(z$area_km2 / 1e6, 2)
z$share_pct <- round(100 * z$area_km2 / sum(z$area_km2), 1)

print(z[, c("label", "area_Mkm2", "share_pct")], row.names = FALSE)
cat(sprintf("\nDeeper than 500 m (classes 2+3): %.1f %%  (should be close to 92 %%)\n",
            sum(z$share_pct[z$class %in% c(2, 3)])))
cat(sprintf("Classified area: %.2f million km2; polygon area: %.2f million km2\n",
            sum(z$area_km2) / 1e6, sum(expanse(pol, unit = "km")) / 1e6))