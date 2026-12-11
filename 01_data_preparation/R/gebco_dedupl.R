library(data.table)
setwd("~/masterthesis/data")

# Use the conservative GEBCO dataset
dt <- copy(benthos_gebco_validated)

# Kontrollieren
stopifnot(nrow(dt) == 600607L)

# Datum vereinheitlichen
dt[, event_date_clean := as.IDate(
  substr(as.character(eventDate), 1, 10),
  format = "%Y-%m-%d"
)]

# Coordinates for the exact comparison
dt[, `:=`(
  lon_check = round(as.numeric(longitude), 6),
  lat_check = round(as.numeric(latitude), 6)
)]

# Compare only records with date and taxon ID
dt_check <- dt[
  !is.na(event_date_clean) &
  !is.na(accepted_aphia_id) &
  !is.na(lon_check) &
  !is.na(lat_check)
]

# Groups with entries from both sources
cross_source_groups <- dt_check[
  ,
  .(
    records = .N,
    sources = uniqueN(source),
    gbif_records = sum(source == "GBIF"),
    obis_records = sum(source == "OBIS")
  ),
  by = .(
    accepted_aphia_id,
    lon_check,
    lat_check,
    event_date_clean
  )
][sources > 1]

# Zusammenfassung
cross_source_groups[
  ,
  .(
    duplicate_candidate_groups = .N,
    gbif_records = sum(gbif_records),
    obis_records = sum(obis_records)
  )
]

dt[
  ,
  .(
    total_records = .N,
    date_available = sum(!is.na(event_date_clean)),
    date_missing = sum(is.na(event_date_clean)),
    aphia_id_missing = sum(is.na(accepted_aphia_id)),
    coordinates_missing = sum(
      is.na(lon_check) | is.na(lat_check)
    )
  ),
  by = source
]

cross_source_spatial <- dt[
  !is.na(accepted_aphia_id) &
    !is.na(lon_check) &
    !is.na(lat_check),
  .(
    records = .N,
    gbif_records = sum(source == "GBIF"),
    obis_records = sum(source == "OBIS")
  ),
  by = .(
    accepted_aphia_id,
    lon_check,
    lat_check
  )
][
  gbif_records > 0 & obis_records > 0
]

cross_source_spatial[
  ,
  .(
    candidate_groups = .N,
    gbif_records = sum(gbif_records),
    obis_records = sum(obis_records)
  )
]

# Original values of the OBIS dates
dt[
  source == "OBIS",
  .N,
  by = eventDate
][order(-N)][1:20]

# Examples of non-empty dates
dt[
  source == "OBIS" &
    !is.na(eventDate) &
    !eventDate %in% c("", "\\N", "NA"),
  unique(eventDate)
][1:20]

# Round reported depth to 1 m
dt[, depth_check := round(reported_depth_m, 0)]

# Matches across sources
cross_source_depth <- dt[
  !is.na(accepted_aphia_id) &
    !is.na(lon_check) &
    !is.na(lat_check) &
    !is.na(depth_check),
  .(
    gbif_records = sum(source == "GBIF"),
    obis_records = sum(source == "OBIS")
  ),
  by = .(
    accepted_aphia_id,
    lon_check,
    lat_check,
    depth_check
  )
][
  gbif_records > 0 &
    obis_records > 0
]

# Zusammenfassung
cross_source_depth[
  ,
  .(
    candidate_groups = .N,
    gbif_records = sum(gbif_records),
    obis_records = sum(obis_records),
    maximum_possible_pairs = sum(
      as.double(gbif_records) * obis_records
    )
  )
]

cross_source_depth[
  ,
  .(
    candidate_groups = .N,

    one_to_one_groups = sum(
      gbif_records == 1 & obis_records == 1
    ),

    multiple_record_groups = sum(
      gbif_records > 1 | obis_records > 1
    ),

    max_gbif_per_group = max(gbif_records),
    max_obis_per_group = max(obis_records)
  )
]

# The ten largest candidate groups across sources
largest_duplicate_groups <- cross_source_depth[
  order(-(gbif_records + obis_records))
][1:10]

print(largest_duplicate_groups)

# Select the largest candidate group
largest_group <- largest_duplicate_groups[1]

# All records of this group
example_records <- dt[
  accepted_aphia_id == largest_group$accepted_aphia_id &
    lon_check == largest_group$lon_check &
    lat_check == largest_group$lat_check &
    depth_check == largest_group$depth_check
]

# Comparison by source and dataset
example_records[
  ,
  .(
    records = .N,
    unique_ids = uniqueN(id),
    scientific_name = paste(
      unique(accepted_scientific_name),
      collapse = "; "
    ),
    original_names = paste(
      head(unique(original_scientific_name), 5),
      collapse = "; "
    ),
    gbif_ids_available = sum(
      !is.na(gbifID) &
        !gbifID %in% c("", "\\N")
    )
  ),
  by = .(source, dataset_ID)
][order(source, -records)]

cross_source_depth[
  ,
  .(
    total_groups = .N,

    equal_counts_groups = sum(
      gbif_records == obis_records
    ),

    equal_counts_gbif_records = sum(
      gbif_records[gbif_records == obis_records]
    ),

    unequal_counts_groups = sum(
      gbif_records != obis_records
    )
  )
]

library(data.table)

gbif_dataset <- "3d4aab0f-41aa-4df2-a656-1c15e6247af5"
obis_dataset <- "ffef9afd-c910-4b35-94f0-c0c7a725362e"

# Records from both datasets
pair_data <- dt[
  (source == "GBIF" & dataset_ID == gbif_dataset) |
  (source == "OBIS" & dataset_ID == obis_dataset)
]

# Frequencies per taxon, coordinate and depth
pair_groups <- pair_data[
  ,
  .(
    gbif_n = sum(source == "GBIF"),
    obis_n = sum(source == "OBIS")
  ),
  by = .(
    accepted_aphia_id,
    lon_check,
    lat_check,
    depth_check
  )
]

# Overall comparison
pair_summary <- pair_groups[
  ,
  .(
    groups_total = .N,
    groups_identical_counts = sum(
      gbif_n == obis_n & gbif_n > 0
    ),
    groups_gbif_only = sum(
      gbif_n > 0 & obis_n == 0
    ),
    groups_obis_only = sum(
      obis_n > 0 & gbif_n == 0
    ),
    groups_different_counts = sum(
      gbif_n > 0 & obis_n > 0 & gbif_n != obis_n
    ),
    gbif_records = sum(gbif_n),
    obis_records = sum(obis_n),
    matching_records = sum(pmin(gbif_n, obis_n))
  )
]

print(pair_summary)

library(data.table)

# Group sizes within each source dataset
dataset_groups <- dt[
  ,
  .N,
  by = .(
    source,
    dataset_ID,
    accepted_aphia_id,
    lon_check,
    lat_check,
    depth_check
  )
]

gbif_groups <- dataset_groups[
  source == "GBIF",
  .(
    gbif_dataset = dataset_ID,
    accepted_aphia_id,
    lon_check,
    lat_check,
    depth_check,
    gbif_n = N
  )
]

obis_groups <- dataset_groups[
  source == "OBIS",
  .(
    obis_dataset = dataset_ID,
    accepted_aphia_id,
    lon_check,
    lat_check,
    depth_check,
    obis_n = N
  )
]

# Shared groups per dataset pair
dataset_pair_matches <- merge(
  gbif_groups,
  obis_groups,
  by = c(
    "accepted_aphia_id",
    "lon_check",
    "lat_check",
    "depth_check"
  ),
  allow.cartesian = TRUE
)

# Summary per GBIF/OBIS dataset pair
dataset_pair_summary <- dataset_pair_matches[
  ,
  .(
    matching_groups = .N,

    identical_count_groups =
      sum(gbif_n == obis_n),

    matched_records =
      sum(pmin(gbif_n, obis_n)),

    gbif_records_in_shared_groups =
      sum(gbif_n),

    obis_records_in_shared_groups =
      sum(obis_n)
  ),
  by = .(gbif_dataset, obis_dataset)
][order(-matched_records)]

print(dataset_pair_summary[1:20])

library(data.table)

# Total number of records per source dataset
dataset_totals <- dt[
  ,
  .(total_records = .N),
  by = .(source, dataset_ID)
]

gbif_totals <- dataset_totals[
  source == "GBIF",
  .(
    gbif_dataset = dataset_ID,
    gbif_total = total_records
  )
]

obis_totals <- dataset_totals[
  source == "OBIS",
  .(
    obis_dataset = dataset_ID,
    obis_total = total_records
  )
]

# Add totals
dataset_pair_qc <- merge(
  dataset_pair_summary,
  gbif_totals,
  by = "gbif_dataset"
)

dataset_pair_qc <- merge(
  dataset_pair_qc,
  obis_totals,
  by = "obis_dataset"
)

# Overlap shares
dataset_pair_qc[
  ,
  `:=`(
    gbif_overlap_pct =
      round(100 * matched_records / gbif_total, 2),

    obis_overlap_pct =
      round(100 * matched_records / obis_total, 2),

    identical_group_pct =
      round(
        100 * identical_count_groups / matching_groups,
        2
      )
  )
]

# Show the largest matches
dataset_pair_qc[
  order(-matched_records),
  .(
    gbif_dataset,
    obis_dataset,
    gbif_total,
    obis_total,
    matched_records,
    gbif_overlap_pct,
    obis_overlap_pct,
    identical_group_pct
  )
][1:20]

library(data.table)

# Starke Kandidatenpaare identifizieren
strong_pair_candidates <- dataset_pair_qc[
  gbif_overlap_pct >= 95 &
    identical_group_pct >= 95 &
    matched_records >= 100
][order(-matched_records)]

# Zusammenfassung
strong_pair_candidates[
  ,
  .(
    candidate_pairs = .N,
    sum_matched_profiles = sum(matched_records),
    gbif_datasets = uniqueN(gbif_dataset),
    obis_datasets = uniqueN(obis_dataset)
  )
]

# Save candidates for documentation
fwrite(
  strong_pair_candidates,
  "strong_gbif_obis_duplicate_candidates.csv"
)

# GBIF datasets with several strong OBIS partners
gbif_multiple_partners <- strong_pair_candidates[
  ,
  .(
    obis_partners = uniqueN(obis_dataset),
    matched_profiles = sum(matched_records)
  ),
  by = gbif_dataset
][obis_partners > 1]

# OBIS datasets with several strong GBIF partners
obis_multiple_partners <- strong_pair_candidates[
  ,
  .(
    gbif_partners = uniqueN(gbif_dataset),
    matched_profiles = sum(matched_records)
  ),
  by = obis_dataset
][gbif_partners > 1]

print(gbif_multiple_partners)
print(obis_multiple_partners)

library(data.table)

# Leave original data unchanged
benthos_before_dedup <- copy(dt)

# Only the 69 strong candidate pairs
pairs <- unique(
  strong_pair_candidates[
    ,
    .(gbif_dataset, obis_dataset)
  ]
)

# Group key
key_cols <- c(
  "accepted_aphia_id",
  "lon_check",
  "lat_check",
  "depth_check"
)

# GBIF records per candidate pair and group
gbif_counts <- dt[
  source == "GBIF" &
    dataset_ID %in% pairs$gbif_dataset,
  .N,
  by = c("dataset_ID", key_cols)
]

setnames(
  gbif_counts,
  c("dataset_ID", "N"),
  c("gbif_dataset", "gbif_n")
)

# OBIS records per candidate pair and group
obis_records <- dt[
  source == "OBIS" &
    dataset_ID %in% pairs$obis_dataset
]

# Add the corresponding GBIF dataset
obis_records <- merge(
  obis_records,
  pairs,
  by.x = "dataset_ID",
  by.y = "obis_dataset",
  all.x = FALSE,
  sort = FALSE
)

# Assign GBIF group sizes
obis_records <- merge(
  obis_records,
  gbif_counts,
  by = c("gbif_dataset", key_cols),
  all.x = TRUE,
  sort = FALSE
)

obis_records[
  is.na(gbif_n),
  gbif_n := 0L
]

# Deterministic order by internal ID
setorderv(
  obis_records,
  c("dataset_ID", key_cols, "id")
)

# Running number per OBIS group
obis_records[
  ,
  group_row := seq_len(.N),
  by = c("dataset_ID", key_cols)
]

# Maximal so viele OBIS-Records markieren,
# as corresponding GBIF records exist
obis_records[
  ,
  duplicate_candidate := group_row <= gbif_n
]

# IDs of records to be excluded provisionally
candidate_duplicate_ids <- obis_records[
  duplicate_candidate == TRUE,
  id
]

# Provisionally deduplicated analysis version
benthos_dedup_provisional <- dt[
  !id %in% candidate_duplicate_ids
]

# Kontrolle
dedup_summary <- data.table(
  original_records = nrow(dt),
  candidate_exclusions = length(candidate_duplicate_ids),
  remaining_records = nrow(benthos_dedup_provisional),
  remaining_unique_ids = uniqueN(benthos_dedup_provisional$id)
)

print(dedup_summary)

library(data.table)

# Comparison of the data versions
version_comparison <- rbindlist(list(
  dt[
    ,
    .(
      version = "Before deduplication",
      records = .N,
      taxa = uniqueN(accepted_aphia_id),
      families = uniqueN(accepted_family),
      gbif_records = sum(source == "GBIF"),
      obis_records = sum(source == "OBIS")
    )
  ],
  benthos_dedup_provisional[
    ,
    .(
      version = "After provisional deduplication",
      records = .N,
      taxa = uniqueN(accepted_aphia_id),
      families = uniqueN(accepted_family),
      gbif_records = sum(source == "GBIF"),
      obis_records = sum(source == "OBIS")
    )
  ]
))

print(version_comparison)

# Which taxa are affected by the deduplication?
excluded_records <- dt[
  id %in% candidate_duplicate_ids
]

excluded_taxa <- excluded_records[
  ,
  .(
    excluded_records = .N
  ),
  by = .(
    accepted_aphia_id,
    accepted_scientific_name
  )
][order(-excluded_records)]

print(excluded_taxa[1:20])

# Were taxa removed completely?
taxa_before <- unique(dt$accepted_aphia_id)

taxa_after <- unique(
  benthos_dedup_provisional$accepted_aphia_id
)

taxa_lost <- setdiff(taxa_before, taxa_after)

cat("Completely lost taxa:", length(taxa_lost), "\n")

library(data.table)

# Build spatial grid cells
spatial_before <- copy(dt)
spatial_after <- copy(benthos_dedup_provisional)

for (x in list(spatial_before, spatial_after)) {
  x[, `:=`(
    lon_cell = floor(as.numeric(longitude)),
    lat_cell = floor(as.numeric(latitude))
  )]
}

# Taxon occurrences per grid cell
taxa_grid_before <- unique(
  spatial_before[
    ,
    .(lon_cell, lat_cell, accepted_aphia_id)
  ]
)

taxa_grid_after <- unique(
  spatial_after[
    ,
    .(lon_cell, lat_cell, accepted_aphia_id)
  ]
)

# Local taxon occurrences missing after deduplication
lost_grid_occurrences <- fsetdiff(
  taxa_grid_before,
  taxa_grid_after
)

# Zusammenfassung
data.table(
  taxon_grid_occurrences_before = nrow(taxa_grid_before),
  taxon_grid_occurrences_after = nrow(taxa_grid_after),
  lost_taxon_grid_occurrences = nrow(lost_grid_occurrences),
  affected_grid_cells = uniqueN(
    lost_grid_occurrences,
    by = c("lon_cell", "lat_cell")
  )
)

library(data.table)

# Taxon–coordinate combinations before deduplication
locations_before <- unique(
  dt[
    ,
    .(
      accepted_aphia_id,
      lon_check,
      lat_check
    )
  ]
)

# Taxon–coordinate combinations after deduplication
locations_after <- unique(
  benthos_dedup_provisional[
    ,
    .(
      accepted_aphia_id,
      lon_check,
      lat_check
    )
  ]
)

# Verlorene Kombinationen
lost_locations <- fsetdiff(
  locations_before,
  locations_after
)

# Zusammenfassung
data.table(
  taxon_locations_before = nrow(locations_before),
  taxon_locations_after = nrow(locations_after),
  lost_taxon_locations = nrow(lost_locations)
)

library(data.table)

# Provisionally deduplicated dataset
fwrite(
  benthos_dedup_provisional,
  "benthos_analysis_v4_dedup_provisional.csv"
)

# Excluded candidates including all available columns
fwrite(
  dt[id %in% candidate_duplicate_ids],
  "benthos_duplicate_candidates_excluded.csv"
)

# Documentation of the 69 candidate pairs
fwrite(
  strong_pair_candidates,
  "gbif_obis_duplicate_dataset_pairs.csv"
)

# RDS for further analyses
saveRDS(
  benthos_dedup_provisional,
  "benthos_analysis_v4_dedup_provisional.rds"
)

library(data.table)
library(jsonlite)
library(httr)

# Kandidatenpaare
pairs_metadata <- copy(strong_pair_candidates)

# GBIF-Metadaten
get_gbif_metadata <- function(dataset_id) {

  url <- paste0(
    "https://api.gbif.org/v1/dataset/",
    dataset_id
  )

  tryCatch({

    response <- GET(url, timeout(20))
    stop_for_status(response)

    x <- fromJSON(
      content(response, "text", encoding = "UTF-8"),
      flatten = TRUE
    )

    data.table(
      dataset_ID = dataset_id,
      gbif_title = if (!is.null(x$title)) x$title else NA_character_,
      gbif_publisher = if (!is.null(x$publishingOrganizationTitle))
        x$publishingOrganizationTitle else NA_character_
    )

  }, error = function(e) {

    data.table(
      dataset_ID = dataset_id,
      gbif_title = NA_character_,
      gbif_publisher = NA_character_
    )

  })
}

# OBIS-Metadaten
get_obis_metadata <- function(dataset_id) {

  url <- paste0(
    "https://api.obis.org/v3/dataset/",
    dataset_id
  )

  tryCatch({

    response <- GET(url, timeout(20))
    stop_for_status(response)

    x <- fromJSON(
      content(response, "text", encoding = "UTF-8"),
      flatten = TRUE
    )

    data.table(
      dataset_ID = dataset_id,
      obis_title = if (!is.null(x$title)) x$title else NA_character_
    )

  }, error = function(e) {

    data.table(
      dataset_ID = dataset_id,
      obis_title = NA_character_
    )

  })
}

# First test only the five largest pairs
test_pairs <- pairs_metadata[
  order(-matched_records)
][1:5]

gbif_meta <- rbindlist(
  lapply(test_pairs$gbif_dataset, get_gbif_metadata),
  fill = TRUE
)

obis_meta <- rbindlist(
  lapply(test_pairs$obis_dataset, get_obis_metadata),
  fill = TRUE
)

# Merge metadata
test_pairs <- merge(
  test_pairs,
  gbif_meta,
  by.x = "gbif_dataset",
  by.y = "dataset_ID",
  all.x = TRUE
)

test_pairs <- merge(
  test_pairs,
  obis_meta,
  by.x = "obis_dataset",
  by.y = "dataset_ID",
  all.x = TRUE
)

# Results
print(
  test_pairs[
    order(-matched_records),
    .(
      gbif_title,
      obis_title,
      gbif_publisher,
      matched_records,
      gbif_overlap_pct,
      obis_overlap_pct
    )
  ]
)

library(httr)
library(jsonlite)

obis_id <- "15917085-000f-4411-a4cf-ad932458e9f8"

url <- paste0(
  "https://api.obis.org/v3/dataset/",
  obis_id
)

response <- GET(url, timeout(30))

# HTTP-Status
status_code(response)

# Start of the actual API response
cat(
  substr(
    content(response, "text", encoding = "UTF-8"),
    1,
    3000
  )
)

get_obis_metadata <- function(dataset_id) {

  url <- paste0(
    "https://api.obis.org/v3/dataset/",
    dataset_id
  )

  tryCatch({

    response <- httr::GET(url, httr::timeout(30))
    httr::stop_for_status(response)

    x <- jsonlite::fromJSON(
      httr::content(
        response,
        "text",
        encoding = "UTF-8"
      ),
      simplifyVector = FALSE
    )

    if (length(x$results) == 0) {
      stop("No dataset found")
    }

    d <- x$results[[1]]

    data.table(
      dataset_ID = dataset_id,
      obis_title = if (!is.null(d$title))
        d$title else NA_character_,
      obis_citation = if (!is.null(d$citation))
        d$citation else NA_character_,
      obis_url = if (!is.null(d$url))
        d$url else NA_character_,
      obis_abstract = if (!is.null(d$abstract))
        d$abstract else NA_character_
    )

  }, error = function(e) {

    message(
      "OBIS metadata failed for ",
      dataset_id,
      ": ",
      conditionMessage(e)
    )

    data.table(
      dataset_ID = dataset_id,
      obis_title = NA_character_,
      obis_citation = NA_character_,
      obis_url = NA_character_,
      obis_abstract = NA_character_
    )
  })
}

library(data.table)

# All 69 candidate pairs
pairs_metadata <- copy(strong_pair_candidates)

# Metadaten abrufen
gbif_meta_all <- rbindlist(
  lapply(
    unique(pairs_metadata$gbif_dataset),
    get_gbif_metadata
  ),
  fill = TRUE
)

obis_meta_all <- rbindlist(
  lapply(
    unique(pairs_metadata$obis_dataset),
    get_obis_metadata
  ),
  fill = TRUE
)

# Merge
pairs_metadata <- merge(
  pairs_metadata,
  gbif_meta_all,
  by.x = "gbif_dataset",
  by.y = "dataset_ID",
  all.x = TRUE
)

pairs_metadata <- merge(
  pairs_metadata,
  obis_meta_all,
  by.x = "obis_dataset",
  by.y = "dataset_ID",
  all.x = TRUE
)

# Normalize titles for the comparison
normalize_title <- function(x) {
  x <- tolower(trimws(x))
  x <- gsub("[[:punct:]]+", " ", x)
  x <- gsub("[[:space:]]+", " ", x)
  trimws(x)
}

pairs_metadata[
  ,
  title_match := fifelse(
    !is.na(gbif_title) & !is.na(obis_title),
    normalize_title(gbif_title) ==
      normalize_title(obis_title),
    NA
  )
]

# Zusammenfassung
metadata_summary <- pairs_metadata[
  ,
  .(
    total_pairs = .N,
    gbif_titles_available = sum(!is.na(gbif_title)),
    obis_titles_available = sum(!is.na(obis_title)),
    matching_titles = sum(title_match == TRUE, na.rm = TRUE),
    different_titles = sum(title_match == FALSE, na.rm = TRUE),
    missing_comparison = sum(is.na(title_match)),
    matched_records_with_matching_titles =
      sum(matched_records[title_match %in% TRUE])
  )
]

print(metadata_summary)

# Complete documentation
fwrite(
  pairs_metadata,
  "gbif_obis_dataset_metadata_comparison.csv"
)

# Dataset pairs with different titles
print(
  pairs_metadata[
    title_match == FALSE,
    .(
      gbif_title,
      obis_title,
      matched_records,
      gbif_overlap_pct,
      obis_overlap_pct
    )
  ]
)

# Only the four pairs with different titles
different_title_pairs <- pairs_metadata[
  title_match == FALSE
]

# Print full titles and descriptions
for (i in seq_len(nrow(different_title_pairs))) {

  cat("\n====================================\n")
  cat("PAIR:", i, "\n")

  cat("\nGBIF DATASET:\n")
  cat(different_title_pairs$gbif_dataset[i], "\n")
  cat(different_title_pairs$gbif_title[i], "\n")

  cat("\nOBIS DATASET:\n")
  cat(different_title_pairs$obis_dataset[i], "\n")
  cat(different_title_pairs$obis_title[i], "\n")

  cat("\nOBIS CITATION:\n")
  cat(different_title_pairs$obis_citation[i], "\n")

  cat("\nOBIS ABSTRACT:\n")
  cat(
    substr(
      different_title_pairs$obis_abstract[i],
      1,
      600
    ),
    "\n"
  )

  cat("\nMATCHED RECORDS:",
      different_title_pairs$matched_records[i], "\n")
}
library(data.table)

# Hauptanalyseversion
benthos_analysis_final <- copy(
  benthos_dedup_provisional
)

# Consistency checks
stopifnot(
  nrow(benthos_analysis_final) == 429755L,
  uniqueN(benthos_analysis_final$id) == 429755L,
  uniqueN(benthos_analysis_final$accepted_aphia_id) == 12021L
)

# Save dataset
fwrite(
  benthos_analysis_final,
  "benthos_analysis_final_deduplicated.csv"
)

saveRDS(
  benthos_analysis_final,
  "benthos_analysis_final_deduplicated.rds"
)

# Documentation of the dataset pairs
fwrite(
  pairs_metadata,
  "gbif_obis_deduplication_documentation.csv"
)

# Ausgeschlossene Records
fwrite(
  dt[id %in% candidate_duplicate_ids],
  "gbif_obis_excluded_duplicate_candidates.csv"
)
