
library(robis)
setwd("~/masterthesis/data")
library(dplyr)

STUDY_AREA <- "POLYGON((-80 70,-80 -60,30 -60,30 70,-80 70))"

cat("starting OBIS-download...\n")
cat(sprintf("area:     %s\n", STUDY_AREA))

obis_raw_download <- occurrence(
  geometry   = "POLYGON((-80 70,-80 -60,30 -60,30 70,-80 70))",  # pred_within
  #startdepth = 500,                                              # pred_gte("depth", 500)
  taxonid    = 2,                                                # pred -> AphiaID
  absence    = "false"                                           # pred("occurrenceStatus","PRESENT")
)

obis_raw <- obis_raw_download %>%
  filter(
    !is.na(decimalLongitude), !is.na(decimalLatitude),   # entspricht hasCoordinate = TRUE
    is.na(basisOfRecord) | basisOfRecord != "FOSSIL_SPECIMEN"  # basisOfRecord-Ausschluss
  )

cat(sprintf("after download:              %d rows\n", nrow(obis_raw)))

# Save the raw dataset after download
fwrite(as.data.table(obis_raw), "obis_atlantic_raw.csv")
cat("saved as: obis_atlantic_raw.csv\n")

# to view the data or to work with the data in a new Rsession without downloading again:
# obis_raw <- fread("obis_atlantic_raw.csv")

# =======================================================================================================
# STEP 2: column trimming from 292 to 46 
# =======================================================================================================

# load the columns to be retained, this .csv has to be made in advance!
keep_cols <- trimws(readLines("obis_impo_col_only.csv"))
keep_cols <- keep_cols[nchar(keep_cols) > 0]

# import csv (headers only, to check column names)
header <- fread("obis_atlantic_raw.csv", nrows = 0)
available_cols <- names(header)

# keep only those columns that are listed in the csv (keep_cols) and the raw dataset
cols_to_keep <- intersect(keep_cols, available_cols)

# display missing columns from the list (for verification, and should not send a message in the console)
missing <- setdiff(keep_cols, available_cols)
if (length(missing) > 0) {
  message("columns in impo_col_only.csv, but not in raw.CSV: ", paste(missing, collapse = ", "))
}

# import the entire file, but only the desired columns
data_OBIS <- fread("obis_atlantic_raw.csv", select = cols_to_keep)

# save result as .csv
fwrite(dataOBIS, "obis_atlantic_raw_all_col_clean.csv")

# shows all the retained columns
message("retained columns    (", length(cols_to_keep), "): ", paste(cols_to_keep, collapse = ", "))
