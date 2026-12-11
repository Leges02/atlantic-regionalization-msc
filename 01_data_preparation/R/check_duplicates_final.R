# Corrected removal of GBIF-OBIS duplicates
# Starts from the ORIGINAL file (with duplicates) and overwrites the cleaned
# atlantic_benthos.csv in RQ1-RQ4. Working directory: ~/masterthesis
library(data.table)

x     <- fread("RQ1/data/atlantic_benthos_with_duplicates.csv")
pairs <- fread("data/gbif_obis_duplicate_dataset_pairs.csv")
stopifnot(nrow(x) == 676447)

x[, row_id := .I]                                   # FIX 1: row number in the full table
na <- function(v) is.na(v) | v == "\\N" | v == ""
# FIX 2: taxon in the key = accepted AphiaID, or the scientific name if the ID is missing
x[, taxon_key := fifelse(na(aphiaID_accepted), scientificName, as.character(aphiaID_accepted))]
x[, key := paste(round(longitude, 4), round(latitude, 4), taxon_key, round(as.numeric(depth)))]

g <- unique(x[source == "GBIF" & dataset_ID %in% pairs$gbif_dataset, .(key, gbif_dataset = dataset_ID)])
o <- x[source == "OBIS" & dataset_ID %in% pairs$obis_dataset, .(key, obis_dataset = dataset_ID, row_id)]
o <- merge(o, pairs[, .(obis_dataset, gbif_dataset)], by = "obis_dataset")
dup <- unique(merge(o, g, by = c("key", "gbif_dataset"))$row_id)

clean <- x[!row_id %in% dup]

# ---- Checks -------------------------------------------------------------------
cat("Removed:", length(dup), "| remaining:", nrow(clean), "\n")
print(x[row_id %in% dup, .N, by = source])          # must be OBIS only
print(clean[, .N, by = source])                     # GBIF must still be 332,998
sp <- function(d) d[toupper(taxonRank) %in% c("SPECIES") & !na(aphiaID_accepted)]
cat("AphiaIDs before:", uniqueN(sp(x)$aphiaID_accepted),
    "| after:", uniqueN(sp(clean)$aphiaID_accepted), "\n")   # should be (almost) equal
stopifnot(clean[source == "GBIF", .N] == x[source == "GBIF", .N])

# ---- Write (only if all checks passed) ---------------------------------------
clean[, c("row_id", "taxon_key", "key") := NULL]
for (f in c("RQ1/data/atlantic_benthos.csv", "RQ2/data/atlantic_benthos.csv",
            "RQ3/data/atlantic_benthos.csv", "RQ4/data/atlantic_benthos.csv")) fwrite(clean, f)
cat("Written to RQ1-RQ4. Records:", nrow(clean), "\n")

library(data.table)
x <- fread("RQ1/data/atlantic_benthos.csv")       # now the correctly cleaned version
x[x == "\\N"] <- NA
cat("Records:", nrow(x), "\n"); print(x[, .N, by = source][, pct := round(100*N/nrow(x), 1)][])

sp <- x[toupper(taxonRank) == "SPECIES" & !is.na(aphiaID_accepted)]
cat("Species-level records:", nrow(sp), sprintf("(%.1f %%)", 100*nrow(sp)/nrow(x)),
    "| distinct AphiaIDs:", uniqueN(sp$aphiaID_accepted), "\n")

d <- x[gebco_depth >= 500]
cat("\n>= 500 m:", nrow(d), "\n")
print(d[, .N, by = phylum][order(-N)][1:6][, pct := round(100*N/nrow(d), 1)][])

d[, yr := suppressWarnings(as.integer(year))]
cat(sprintf("\nWith year: %.1f %%\n", 100*mean(!is.na(d$yr))))
y <- d[!is.na(yr)]
cat(sprintf("1990-2019: %.1f %% | before 1960: %.1f %%\n",
            100*mean(y$yr >= 1990 & y$yr <= 2019), 100*mean(y$yr < 1960)))

d[, band := cut(gebco_depth, c(500, 1000, 2000, 3000, 4000, 4500, 5000, 6000, Inf), right = FALSE)]
print(d[, .N, by = band][order(band)][, pct := round(100*N/nrow(d), 1)][])