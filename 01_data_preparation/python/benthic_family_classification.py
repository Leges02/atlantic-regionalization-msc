"""Read-only check of SeaLifeBase benthic family classification against GBIF/OBIS.

Requires: pip install mariadb
Does not modify any MariaDB table.
"""
import getpass
import time

import mariadb

HOST = 'localhost'
PORT = 3306
USER = 'root'
DATABASE = 'masterthesis'
OCCURRENCES = 'atlantic_benthos_combined'
REFERENCE = 'sealifebase_ecology_crlf_v2'


def main():
    conn = mariadb.connect(host=HOST, port=PORT, user=USER,
                           password=getpass.getpass('MariaDB-Passwort: '),
                           database=DATABASE, autocommit=True)
    cur = conn.cursor()
    try:
        print('Checking benthic values in the reference table ...', flush=True)
        cur.execute(f'''
            SELECT CAST(`benthic` AS CHAR) AS status, COUNT(*)
            FROM `{REFERENCE}`
            GROUP BY CAST(`benthic` AS CHAR)
            ORDER BY status
        ''')
        for status, count in cur.fetchall():
            print(f'  benthic={status!r}: {count:,} Referenzzeilen')

        print('\nFinding families with multiple or contradictory classifications ...', flush=True)
        cur.execute(f'''
            SELECT COUNT(*) FROM (
                SELECT LOWER(TRIM(`Family`)) AS family_key
                FROM `{REFERENCE}`
                WHERE `Family` IS NOT NULL AND TRIM(`Family`) <> ''
                GROUP BY LOWER(TRIM(`Family`))
                HAVING MAX(CASE WHEN CAST(`benthic` AS CHAR) = '1' THEN 1 ELSE 0 END) = 1
                   AND MAX(CASE WHEN `benthic` IS NULL OR CAST(`benthic` AS CHAR) <> '1' THEN 1 ELSE 0 END) = 1
            ) AS conflicts
        ''')
        print(f'  Contradictorily classified families: {cur.fetchone()[0]:,}')

        print('\nClassifying occurrences (can take a while for 61 million rows) ...', flush=True)
        started = time.monotonic()
        # Use EXISTS to avoid multiplying occurrences when reference has duplicate families.
        # Benthic takes precedence only for the preliminary diagnostic; conflicts are separately reported.
        cur.execute(f'''
            SELECT
                CASE
                    WHEN o.`family` IS NULL OR TRIM(o.`family`) = '' THEN 'no family given'
                    WHEN EXISTS (
                        SELECT 1 FROM `{REFERENCE}` AS r
                        WHERE LOWER(TRIM(r.`Family`)) = LOWER(TRIM(o.`family`))
                          AND CAST(r.`benthic` AS CHAR) = '1'
                    ) THEN 'benthic (at least one entry = 1)'
                    WHEN EXISTS (
                        SELECT 1 FROM `{REFERENCE}` AS r
                        WHERE LOWER(TRIM(r.`Family`)) = LOWER(TRIM(o.`family`))
                    ) THEN 'not benthic according to reference'
                    ELSE 'family not in reference'
                END AS gruppe,
                COUNT(*) AS anzahl
            FROM `{OCCURRENCES}` AS o
            GROUP BY gruppe
        ''')
        for group, count in cur.fetchall():
            print(f'  {group}: {count:,}')
        print(f'Done after {(time.monotonic() - started) / 60:.1f} Minuten.')
        print('\nNo records were changed.')
    finally:
        cur.close()
        conn.close()


if __name__ == '__main__':
    main()
