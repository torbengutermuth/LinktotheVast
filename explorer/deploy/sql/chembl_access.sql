-- Read access to one ChEMBL database for both explorer roles (run in each chembl_<v>,
-- after roles.sql). ChEMBL holds no PDBbind data, so both roles see the same.
--
--   psql -d chembl_37 -f chembl_access.sql

\set ON_ERROR_STOP on

SELECT format('GRANT CONNECT ON DATABASE %I TO explorer_public, explorer_licensed',
              current_database()) \gexec

-- The topic schemas of chembl_postgres.SCHEMAS plus public (tables of a newer release).
SELECT format('GRANT USAGE ON SCHEMA %1$I TO explorer_public, explorer_licensed; '
              'GRANT SELECT ON ALL TABLES IN SCHEMA %1$I TO explorer_public, explorer_licensed',
              nspname)
FROM pg_namespace
WHERE nspname IN ('molecule', 'target', 'assay', 'activity', 'drug', 'document', 'meta', 'public')
\gexec
