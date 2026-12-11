# Rscript gebco_compare.R INPUT.csv GEBCO.nc config.json gebco_results.csv
setwd("~/masterthesis/dataset_preparation")

axis <- function(nc, name) {
  values <- ncdf4::ncvar_get(nc, name)
  count <- length(values)
  if (count < 2L || any(!is.finite(values))) stop("Invalid raster axis: ", name)
  step <- (values[count] - values[1L]) / (count - 1L)
  if (step == 0 || any(abs(values - (values[1L] + step * (seq_len(count) - 1L))) >
                       abs(step) * 0.02)) stop("Irregular raster axis: ", name)
  list(first = values[1L], step = step, count = count)
}

position <- function(value, ax) floor((value - ax$first) / ax$step + 0.5)

compare <- function(nc, cfg, latitude, longitude, depth) {
  spec <- cfg$gebco
  lat <- axis(nc, spec$lat)
  lon <- axis(nc, spec$lon)
  z <- nc$var[[spec$elevation]]
  if (is.null(z)) stop("Raster variable missing: ", spec$elevation)
  dims <- vapply(z$dim, function(d) d$name, character(1))
  expected <- c(spec$lat, spec$lon)
  if (!identical(dims, expected) && !identical(dims, rev(expected))) {
    stop("Unexpected dimensions of the raster variable: ", paste(dims, collapse = ", "))
  }
  if (!tolower(trimws(z$units)) %in% c("m", "meter", "meters", "metre", "metres")) {
    stop("The GEBCO elevation variable must have metres as unit.")
  }
  valid <- is.finite(latitude) & is.finite(longitude) &
    abs(latitude) <= 90 & longitude >= -180 & longitude <= 360
  centre <- lon$first + lon$step * (lon$count - 1L) / 2
  wrapped <- (longitude - centre + 180) %% 360 - 180 + centre
  i <- position(latitude, lat)
  j <- position(wrapped, lon)
  if (abs(abs(lon$step) * lon$count - 360) <= 1e-4) j <- j %% lon$count
  inside <- valid & i >= 0 & i < lat$count & j >= 0 & j < lon$count
  elevation <- rep(NA_real_, length(depth))
  status <- rep("invalid_coordinates", length(depth))
  status[valid] <- "outside_grid"
  status[inside] <- "grid_nodata"
  points <- which(inside)
  tile_size <- 128L
  groups <- if (length(points)) {
    split(points, paste(i[points] %/% tile_size, j[points] %/% tile_size))
  } else {
    list()
  }
  dim_order <- match(dims, expected)
  for (points in groups) {
    origin <- c(i[points[1L]], j[points[1L]]) %/% tile_size * tile_size
    count <- pmin(tile_size, c(lat$count, lon$count) - origin)
    block <- ncdf4::ncvar_get(nc, z, start = (origin + 1)[dim_order],
                             count = count[dim_order], collapse_degen = FALSE)
    indices <- cbind(i[points] - origin[1L] + 1, j[points] - origin[2L] + 1)
    elevation[points] <- block[indices[, dim_order, drop = FALSE]]
  }
  elevation[!is.finite(elevation)] <- NA_real_
  land <- which(elevation >= 0)
  ocean <- which(elevation < 0)
  status[land] <- "land_or_zero"
  status[ocean] <- "depth_missing"
  seabed <- delta <- rep(NA_real_, length(depth))
  seabed[ocean] <- -elevation[ocean]
  observed <- ocean[!is.na(depth[ocean])]
  delta[observed] <- depth[observed] - seabed[observed]
  status[observed] <- ifelse(abs(delta[observed]) <= cfg$tolerance_m,
                             "within_tolerance", "deviation")
  data.frame(seq_along(depth), depth, elevation, seabed, delta, status)
}

main <- function(args) {
  if (length(args) != 4L) {
    stop("Aufruf: Rscript gebco_compare.R INPUT.csv GEBCO.nc config.json gebco_results.csv")
  }
  input <- args[1L]
  config <- args[3L]
  output <- args[4L]
  if (file.exists(output)) stop("Output file already exists: ", output)
  hash <- function(path) digest::digest(path, algo = "sha256", serialize = FALSE, file = TRUE)
  metadata <- list(format = 1L, csv_sha256 = hash(input), config_sha256 = hash(config))
  cfg <- jsonlite::fromJSON(config)
  multiplier <- as.numeric(cfg$depth_multiplier)
  tolerance <- as.numeric(cfg$tolerance_m)
  if (length(multiplier) != 1L || !is.finite(multiplier) || multiplier == 0 ||
      length(tolerance) != 1L || !is.finite(tolerance) || tolerance < 0) {
    stop("Invalid depth_multiplier or tolerance_m.")
  }
  cfg$tolerance_m <- tolerance
  spec <- cfg$csv
  encoding <- spec$encoding
  if (is.null(encoding) || tolower(encoding) == "utf-8-sig") encoding <- "UTF-8"
  data <- readr::read_delim(input, delim = spec$delimiter, escape_double = TRUE,
                           col_types = readr::cols(.default = readr::col_character()),
                           locale = readr::locale(encoding = encoding), na = character(),
                           trim_ws = FALSE, name_repair = "minimal", show_col_types = FALSE)
  readr::stop_for_problems(data)
  required <- c(spec$depth, spec$lat, spec$lon)
  if (anyDuplicated(names(data)) || !all(required %in% names(data))) {
    stop("Check the CSV columns. Expected: ", paste(required, collapse = ", "))
  }
  raw_depth <- trimws(data[[spec$depth]], whitespace = "[\\h\\v]")
  missing <- tolower(raw_depth) %in% tolower(trimws(cfg$null_tokens, whitespace = "[\\h\\v]"))
  depth <- suppressWarnings(as.numeric(raw_depth)) * multiplier
  depth[missing] <- NA_real_
  invalid <- which(!missing & (!is.finite(depth) | depth < 0))
  if (length(invalid)) stop("Invalid depth in CSV record ", invalid[1L])
  latitude <- suppressWarnings(as.numeric(data[[spec$lat]]))
  longitude <- suppressWarnings(as.numeric(data[[spec$lon]]))
  nc <- ncdf4::nc_open(args[2L])
  on.exit(ncdf4::nc_close(nc), add = TRUE)
  result <- compare(nc, cfg, latitude, longitude, depth)
  names(result) <- c("_source_row", "_depth_m", "_gebco_elevation_m",
                     "_gebco_depth_m", "_depth_delta_m", "_bathymetry_status")
  if (metadata$csv_sha256 != hash(input) || metadata$config_sha256 != hash(config)) {
    stop("CSV or configuration was changed during processing.")
  }
  temporary <- tempfile("gebco_", tmpdir = dirname(output))
  on.exit(unlink(temporary), add = TRUE)
  writeLines(jsonlite::toJSON(metadata, auto_unbox = TRUE), temporary, useBytes = TRUE)
  readr::write_csv(result, temporary, append = TRUE, col_names = TRUE, na = "")
  if (!file.rename(temporary, output)) stop("Output file could not be saved.")
  print(table(result[["_bathymetry_status"]]))
}

main(commandArgs(trailingOnly = TRUE))
