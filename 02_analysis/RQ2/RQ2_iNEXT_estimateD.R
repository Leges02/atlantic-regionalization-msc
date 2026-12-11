# Input: the semicolon-delimited incidence export from RQ2_H2.
# Rscript RQ2_iNEXT_estimateD.R "path/to/07_iNEXT_species_incidence_frequency_by_SBA.csv" ["output_dir"]
# From the RQ2 folder, the defaults use results/RQ2_H2 and results/RQ2_iNEXT_SC80.
# Install once in R: install.packages("iNEXT")

# Working directory: set only if the folder exists (keeps the script portable).

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  input_name <- "07_iNEXT_species_incidence_frequency_by_SBA.csv"
  if (any(args %in% c("-h", "--help"))) {
    message("Usage: Rscript RQ2_iNEXT_estimateD.R INCIDENCE_CSV [OUTPUT_DIR]")
    return(invisible(NULL))
  }
  if (length(args) > 2L) stop("Expected at most an input CSV and an output directory.")
  candidates <- c(file.path("results", "RQ2_H2", input_name), input_name)
  available <- candidates[file.exists(candidates)]
  input_file <- if (length(args)) args[1L] else if (length(available)) available[1L] else candidates[1L]
  if (!file.exists(input_file)) stop("Incidence CSV not found: ", input_file, call. = FALSE)
  out_dir <- if (length(args) == 2L) args[2L] else file.path("results", "RQ2_iNEXT_SC80")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(out_dir)) stop("Cannot create output directory: ", out_dir)

  packages <- "iNEXT"
  unavailable <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(unavailable)) stop("Install required R packages: ", paste(unavailable, collapse = ", "))

  dat <- read.csv(input_file, sep = ";", dec = ".", fileEncoding = "UTF-8-BOM",
                  stringsAsFactors = FALSE, check.names = FALSE)
  required <- c("SBA", "taxon_id", "incidence_frequency", "n_sampling_units")
  absent <- setdiff(required, names(dat))
  if (length(absent)) stop("Missing input columns: ", paste(absent, collapse = ", "))
  if (!nrow(dat) || anyNA(dat[, required]) || any(!nzchar(dat$SBA)) ||
      any(!nzchar(dat$taxon_id)) || anyDuplicated(dat[c("SBA", "taxon_id")]))
    stop("The file must contain one complete row per SBA and taxon.")
  is_positive_integer <- function(x) {
    is.numeric(x) && all(is.finite(x) & x > 0 & x == floor(x))
  }
  if (!is_positive_integer(dat$incidence_frequency) || !is_positive_integer(dat$n_sampling_units))
    stop("Incidence frequencies and sampling-unit counts must be positive integers.")
  groups <- split(dat, factor(dat$SBA, levels = unique(dat$SBA)))
  vectors <- lapply(groups, function(d) {
    n <- unique(d$n_sampling_units)
    if (length(n) != 1L || n < 2L || any(d$incidence_frequency > n))
      stop("Invalid number of sampling units or incidences in ", d$SBA[1L], ".")
    c(n, sort(d$incidence_frequency, decreasing = TRUE))
  })

  TARGET <- 0.80
  MAX_MULTIPLIER <- 2L
  # v2: 200 replicates as for the EBSA SC80 estimates (RQ1). Can be overridden: INEXT_NBOOT=50
  NBOOT <- as.integer(Sys.getenv("INEXT_NBOOT", "200"))
  SEED <- 2026L
  settings <- list(method = "SC80-v2", target = TARGET, multiplier = MAX_MULTIPLIER, nboot = NBOOT)
  run_sba <- function(input) {
    n <- input[[1L]][1L]
    endpoint <- as.integer(n * MAX_MULTIPLIER)
    # Check attainable coverage at the observed and maximum allowed sample sizes.
    cap <- iNEXT::estimateD(input, q = 0, datatype = "incidence_freq",
                            base = "size", level = c(n, endpoint), nboot = 0)
    stopifnot(all(c("t", "SC") %in% names(cap)))
    estimate <- data.frame(
      SBA = names(input), units = n, species = length(input[[1L]]) - 1L,
      target_coverage = TARGET, observed_coverage = cap$SC[match(n, cap$t)],
      max_coverage = cap$SC[match(endpoint, cap$t)], max_units = endpoint,
      estimated_units = NA_real_, richness = NA_real_, CI_lower = NA_real_,
      CI_upper = NA_real_, method = NA_character_, status = "target_unreachable"
    )
    if (!is.finite(estimate$max_coverage)) stop("Could not estimate coverage at the extrapolation limit.")
    if (estimate$max_coverage < TARGET) return(estimate)

    fit <- iNEXT::estimateD(input, q = 0, datatype = "incidence_freq",
                            base = "coverage", level = TARGET, nboot = NBOOT, conf = 0.95)
    stopifnot(nrow(fit) == 1L, all(c("t", "qD", "qD.LCL", "qD.UCL", "Method") %in% names(fit)))
    if (!is.finite(fit$t[1L]) || !is.finite(fit$qD[1L]))
      stop("The target coverage did not yield a finite richness estimate.")
    if (fit$t[1L] > endpoint + 1e-7) return(estimate)

    estimate$estimated_units <- fit$t[1L]
    estimate$richness <- fit$qD[1L]
    estimate$CI_lower <- fit$qD.LCL[1L]
    estimate$CI_upper <- fit$qD.UCL[1L]
    estimate$method <- as.character(fit$Method[1L])
    estimate$status <- "estimated"
    estimate
  }

  # Cache key includes settings, package versions and this SBA's input vector.
  checkpoint_dir <- file.path(out_dir, "checkpoints")
  dir.create(checkpoint_dir, showWarnings = FALSE)
  status_path <- file.path(out_dir, "SBA_status.csv")
  status <- data.frame(SBA = names(vectors),
                       units = vapply(vectors, function(x) x[1L], numeric(1)),
                       species = lengths(vectors) - 1L,
                       status = "pending", detail = "", row.names = NULL)
  write.csv(status, status_path, row.names = FALSE)
  results <- vector("list", length(vectors))
  for (i in seq_along(vectors)) {
    label <- names(vectors)[i]
    input <- vectors[i]
    signature <- tempfile(tmpdir = checkpoint_dir)
    saveRDS(list(input = input, settings = settings, seed = SEED,
                 R = R.version.string, iNEXT = as.character(utils::packageVersion("iNEXT"))),
            signature, version = 2)
    checkpoint <- file.path(checkpoint_dir, paste0(unname(tools::md5sum(signature)), ".rds"))
    unlink(signature)
    message(sprintf("[%d/%d] %s · %d units · %d species",
                    i, length(vectors), label, status$units[i], status$species[i]))
    flush.console()
    if (file.exists(checkpoint)) {
      results[[i]] <- readRDS(checkpoint)
      status$status[i] <- "cached"
    } else {
      status$status[i] <- "running"
      write.csv(status, status_path, row.names = FALSE)
      invisible(gc())
      set.seed(SEED)
      fit <- tryCatch(run_sba(input), error = function(e) e)
      if (inherits(fit, "error")) {
        status$status[i] <- "failed"
        status$detail[i] <- conditionMessage(fit)
      } else {
        temporary <- tempfile(tmpdir = checkpoint_dir)
        saveRDS(fit, temporary, version = 2)
        if (!file.rename(temporary, checkpoint))
          stop("Could not save checkpoint: ", checkpoint)
        results[[i]] <- fit
        status$status[i] <- "completed"
      }
      rm(fit)
    }
    write.csv(status, status_path, row.names = FALSE)
    message(label, ": ", status$status[i],
            if (nzchar(status$detail[i])) paste0(" · ", status$detail[i]) else "")
  }
  completed <- Filter(Negate(is.null), results)
  if (!length(completed)) stop("No SBA finished. See ", status_path)
  if (any(status$status == "failed"))
    warning("Partial results. See ", status_path, call. = FALSE)
  summary <- do.call(rbind, completed)
  write.csv(summary, file.path(out_dir, "SC80_by_SBA.csv"), row.names = FALSE)

  message("Outputs: ", normalizePath(out_dir, winslash = "/"))
}

main()
