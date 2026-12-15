-- Read access for anonymous visitors to a PDBbind-free copy of linker (run in that database,
-- e.g. linker_public, after roles.sql; again after every restore).
--
--   psql -d linker_public -f public_db_access.sql
--
-- The copy comes from export_shareable.sh, which leaves every PDBbind row out, so nothing has to
-- be filtered here: the pub_core / pub_derived / pub_ids views are plain SELECT * over the
-- tables, kept only because the explorer rewrites core. / derived. / ids. to them for
-- anonymous sessions (common.public_sql). The explorer sends anonymous visitors here when
-- EXPLORER_PUBLIC_DATABASES maps the shown database to this one (linker=linker_public);
-- logged-in users keep reading linker through linker_access.sql.
--
-- The file refuses a database that holds PDBbind: a schema pdbbind_staging, or a PDBbind row in
-- the activity tables or the public IDs.

\set ON_ERROR_STOP on

BEGIN;

DO $$
BEGIN
    IF to_regnamespace('pdbbind_staging') IS NOT NULL
       OR EXISTS (SELECT 1 FROM core.activity_entries WHERE source = 'pdbbind')
       OR EXISTS (SELECT 1 FROM core.activity_molecules WHERE source = 'pdbbind')
       OR EXISTS (SELECT 1 FROM core.activity_targets WHERE source = 'pdbbind')
       OR EXISTS (SELECT 1 FROM derived.entry_link_details WHERE activity_source = 'pdbbind')
       OR (to_regclass('ids.public_activities') IS NOT NULL
           AND EXISTS (SELECT 1 FROM ids.public_activities WHERE source = 'pdbbind')) THEN
        RAISE EXCEPTION '% holds PDBbind data: not a public copy (use linker_access.sql)',
            current_database();
    END IF;
END $$;

DROP SCHEMA IF EXISTS pub_core CASCADE;
DROP SCHEMA IF EXISTS pub_derived CASCADE;
DROP SCHEMA IF EXISTS pub_ids CASCADE;
CREATE SCHEMA pub_core;
CREATE SCHEMA pub_derived;
CREATE SCHEMA pub_ids;
COMMENT ON SCHEMA pub_core IS 'core of a PDBbind-free copy (explorer_public reads this)';
COMMENT ON SCHEMA pub_derived IS 'derived of a PDBbind-free copy (explorer_public reads this)';
COMMENT ON SCHEMA pub_ids IS 'ids of a PDBbind-free copy (explorer_public reads this)';

SELECT format('CREATE VIEW %I.%I AS SELECT * FROM %I.%I',
              'pub_' || n.nspname, c.relname, n.nspname, c.relname)
FROM pg_class c JOIN pg_namespace n ON n.oid = c.relnamespace
WHERE n.nspname IN ('core', 'derived', 'ids') AND c.relkind IN ('r', 'p', 'v', 'm')
  AND NOT c.relispartition
ORDER BY n.nspname, c.relname
\gexec

SELECT format('GRANT CONNECT ON DATABASE %I TO explorer_public', current_database()) \gexec
SELECT format('REVOKE CONNECT ON DATABASE %I FROM explorer_licensed', current_database()) \gexec

REVOKE ALL ON SCHEMA core, derived FROM explorer_public;
GRANT USAGE ON SCHEMA pub_core, pub_derived, pub_ids TO explorer_public;
GRANT SELECT ON ALL TABLES IN SCHEMA pub_core, pub_derived, pub_ids TO explorer_public;

SELECT format('GRANT USAGE ON SCHEMA %1$I TO explorer_public; '
              'GRANT SELECT ON ALL TABLES IN SCHEMA %1$I TO explorer_public', nspname)
FROM pg_namespace
WHERE nspname IN ('pdb_staging', 'bindingdb_staging', 'uniprot_staging')
\gexec

COMMIT;
