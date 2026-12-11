
library(rgbif)
library(dplyr)




# ── set working directory ──────────────────────────────────────────────────────────────────────────────
setwd("~/masterthesis/data")

# ── GBIF- login details ────────────────────────────────────────────────────────────────────────────────
user  <- Sys.getenv("GBIF_USER")    # GBIF user name, set beforehand with: Sys.setenv(GBIF_USER = "...")
pwd   <- Sys.getenv("GBIF_PWD")     # never store the GBIF password in the code
email <- Sys.getenv("GBIF_EMAIL")   # GBIF e-mail address


# =======================================================================================================
# STEP 1: GBIF-Download
# =======================================================================================================
# occ_download(
# pred_within("POLYGON((-80 70,-80 -60,30 -60,30 70,-80 70))"), -> atlantic ocean bounding box
# pred_gte("depth", 500), -> only >= 500m depth
# pred("hasGeospatialIssue", FALSE), -> no geospatial issues, like faulty coordinates
# pred("hasCoordinate", TRUE), -> must have coordinates
# pred("occurrenceStatus", "PRESENT"), -> only present occurence
# pred_not(pred_in("basisOfRecord", c("FOSSIL_SPECIMEN"))), -> every basis of record but fossil specimen
# pred("taxonKey", 1), -> only Animalia
# format = "SIMPLE_CSV", -> output file is a .csv file
# user = user, pwd = pwd, email = email) -> GBIF login details

cat("Request GBIF download...\n")

occ_download(
  pred_within("POLYGON((-80 70,-80 -60,30 -60,30 70,-80 70))"),
  #pred_gte("depth", 500),
  pred("hasGeospatialIssue", FALSE),
  pred("hasCoordinate", TRUE),
  pred("occurrenceStatus", "PRESENT"),
  pred_not(pred_in("basisOfRecord", c("FOSSIL_SPECIMEN"))),
  pred("taxonKey", 1),
  format = "SIMPLE_CSV",
  user = user, pwd = pwd, email = email)

# after receiving the GBIF confirmation email enter the download key here:
download_key <- "0034552-260928105237408"   # ←  "downloadkey"

cat("waiting for the download to complete...\n")
occ_download_wait(download_key)

data_GBIF <- occ_download_get(download_key) %>%
  occ_download_import() %>%
  setDT()

cat(sprintf("after download:              %d rows\n", nrow(data_GBIF)))

fwrite(data_GBIF, "gbif_atlantic_nodepthfilter.csv")
cat("saved as: gbif_atlantic_nodepthfilter.csv\n")