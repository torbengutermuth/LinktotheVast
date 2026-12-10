-- Login roles of the public explorer (run once per server, as a superuser).
--
--   psql -v public_password=... -v licensed_password=... -f roles.sql
--
-- explorer_public    anonymous visitors: only the pub_core/pub_derived views (no PDBbind rows),
--                    pdb_staging, bindingdb_staging, uniprot_staging and ChEMBL
-- explorer_licensed  logged-in users: everything, PDBbind included
--
-- Both are read-only, have no superuser or create rights and a statement timeout. The
-- privileges per database come from linker_access.sql and chembl_access.sql. Running the
-- file again only resets the passwords and settings.

\set ON_ERROR_STOP on

SELECT format('CREATE ROLE %I LOGIN', r)
FROM unnest(ARRAY['explorer_public', 'explorer_licensed']) AS r
WHERE NOT EXISTS (SELECT 1 FROM pg_roles WHERE rolname = r)
\gexec

ALTER ROLE explorer_public NOSUPERUSER NOCREATEDB NOCREATEROLE NOREPLICATION NOBYPASSRLS
    NOINHERIT CONNECTION LIMIT 40;
ALTER ROLE explorer_licensed NOSUPERUSER NOCREATEDB NOCREATEROLE NOREPLICATION NOBYPASSRLS
    NOINHERIT CONNECTION LIMIT 40;

SELECT format('ALTER ROLE explorer_public PASSWORD %L', :'public_password') \gexec
SELECT format('ALTER ROLE explorer_licensed PASSWORD %L', :'licensed_password') \gexec

ALTER ROLE explorer_public SET default_transaction_read_only = on;
ALTER ROLE explorer_public SET statement_timeout = '120s';
ALTER ROLE explorer_public SET idle_in_transaction_session_timeout = '60s';
ALTER ROLE explorer_licensed SET default_transaction_read_only = on;
ALTER ROLE explorer_licensed SET statement_timeout = '300s';
ALTER ROLE explorer_licensed SET idle_in_transaction_session_timeout = '60s';
