-- Row counts of the intermediate tables for the flowchart (Fig. 2.3), as of 08.12.2026
SELECT 'gbif_atlantic_benthos' AS tab, 'GBIF' AS src, COUNT(*) AS n FROM gbif_atlantic_benthos
UNION ALL SELECT 'obis_atlantic_benthos', 'OBIS', COUNT(*) FROM obis_atlantic_benthos
UNION ALL SELECT 'gbif_500plus_clean_gebco_v5', 'GBIF', COUNT(*) FROM gbif_atlantic_500plus_clean_gebco_v5
UNION ALL SELECT 'obis_500plus_clean_gebco_v5', 'OBIS', COUNT(*) FROM obis_atlantic_500plus_clean_gebco_v5
UNION ALL SELECT 'atlantic_benthos', source, COUNT(*) FROM atlantic_benthos GROUP BY source;
-- Result: raw data 44,368,591 / 40,398,257; 500plus 340,282 / 396,232;
-- atlantic_benthos (WoRMS accepted, before duplicates) 332,998 / 343,449; final 472,626
