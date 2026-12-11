-- Basic counts of the combined GBIF/OBIS dataset (18.11.2026)

SELECT COUNT(*) FROM atlantic_benthos_combined
WHERE source = 'GBIF';

SELECT COUNT(*) FROM atlantic_benthos_combined
WHERE source = 'OBIS';

SELECT COUNT(*) FROM atlantic_benthos_combined
WHERE source = 'GBIF' AND depth IS NULL;

SELECT COUNT(*) FROM atlantic_benthos_combined
WHERE source = 'OBIS' AND depth IS NULL;

SELECT COUNT(*) FROM atlantic_benthos_combined
WHERE source = 'GBIF' AND depth IS NOT NULL;

SELECT COUNT(*) FROM atlantic_benthos_combined
WHERE source = 'OBIS' AND depth IS NOT NULL;

SELECT COUNT(*) FROM atlantic_benthos_combined
WHERE source = 'GBIF' AND aphiaID IS NULL;

SELECT COUNT(*) FROM atlantic_benthos_combined
WHERE source = 'OBIS' AND aphiaID IS NULL;

SELECT COUNT(*) FROM atlantic_benthos_combined
WHERE source = 'GBIF' AND aphiaID IS NOT NULL;

SELECT COUNT(*) FROM atlantic_benthos_combined
WHERE source = 'OBIS' AND aphiaID IS NOT NULL;

SELECT COUNT(*) FROM atlantic_benthos_combined
WHERE depth IS NULL;

SELECT COUNT(*) FROM atlantic_benthos_combined
WHERE depth IS NOT NULL;

SELECT COUNT(DISTINCT a.family)
FROM atlantic_benthos_combined AS a
JOIN benthic_families_sealifebase AS b
ON a.family = b.family
WHERE a.family <> '' AND SOURCE = 'GBIF';

SELECT DISTINCT(family) FROM atlantic_benthos_combined
WHERE source = 'GBIF';

SELECT DISTINCT(family) FROM atlantic_benthos_combined
WHERE source = 'OBIS';

INSERT INTO atlantic_benthos_final_outsider
SELECT * FROM atlantic_benthos_combined
WHERE depth IS NULL;

DELETE FROM atlantic_benthos_combined
WHERE depth IS NULL;
