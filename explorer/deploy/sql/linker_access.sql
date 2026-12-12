-- PDBbind-free views and read access for the explorer roles (run in each linker database,
-- e.g. linker and linker_sample, after roles.sql; again after every build or load).
--
--   psql -d linker -f linker_access.sql
--
-- PDBbind may not be redistributed, so anonymous visitors (explorer_public) never read core or
-- derived directly: they read the views in pub_core and pub_derived, which are the same tables
-- with every PDBbind row removed (activity entries, molecules, targets, sequences used only by
-- PDBbind targets, and all links to them). The explorer rewrites core. / derived. to pub_core. /
-- pub_derived. for anonymous sessions; a table without a view here is simply not readable for
-- them (an error, never a leak). Logged-in users (explorer_licensed) read everything.
--
-- The views select t.*, so their columns are fixed when this file runs. Run it again after an
-- Alembic migration. A migration that drops or retypes a column of a viewed table fails while
-- the views exist: drop them first (DROP SCHEMA pub_core, pub_derived, pub_ids CASCADE), migrate, run
-- this file. Loads that swap a staging schema (load pdb|bindingdb|pdbbind|uniprot) also drop
-- its grants, so run it after those too.

\set ON_ERROR_STOP on

BEGIN;

DROP SCHEMA IF EXISTS pub_core CASCADE;
DROP SCHEMA IF EXISTS pub_derived CASCADE;
DROP SCHEMA IF EXISTS pub_ids CASCADE;
CREATE SCHEMA pub_core;
CREATE SCHEMA pub_derived;
CREATE SCHEMA pub_ids;
COMMENT ON SCHEMA pub_core IS 'core without PDBbind rows (explorer_public reads this)';
COMMENT ON SCHEMA pub_derived IS 'derived without PDBbind rows (explorer_public reads this)';
COMMENT ON SCHEMA pub_ids IS 'ids without PDBbind rows (explorer_public reads this)';

-- ------------------------------------------------------------------ structure side: all PDB (CC0)
CREATE VIEW pub_core.structure_chains AS SELECT * FROM core.structure_chains;
CREATE VIEW pub_core.structure_entries AS SELECT * FROM core.structure_entries;
CREATE VIEW pub_core.structure_ligand_instances AS SELECT * FROM core.structure_ligand_instances;
CREATE VIEW pub_core.structure_molecules AS SELECT * FROM core.structure_molecules;
CREATE VIEW pub_core.structure_molecule_parts AS SELECT * FROM core.structure_molecule_parts;
CREATE VIEW pub_core.structure_molecule_part_stereoisomers AS
    SELECT * FROM core.structure_molecule_part_stereoisomers;
CREATE VIEW pub_core.structure_molecule_sources AS SELECT * FROM core.structure_molecule_sources;
CREATE VIEW pub_core.structure_sequences AS SELECT * FROM core.structure_sequences;
CREATE VIEW pub_core.structure_targets AS SELECT * FROM core.structure_targets;
CREATE VIEW pub_core.structure_target_sequences AS SELECT * FROM core.structure_target_sequences;

-- ------------------------------------------------------------------ activity side: no PDBbind
CREATE VIEW pub_core.activity_entries AS
    SELECT * FROM core.activity_entries WHERE source IS DISTINCT FROM 'pdbbind';

CREATE VIEW pub_core.activity_entry_details AS
    SELECT d.* FROM core.activity_entry_details d
    WHERE EXISTS (SELECT 1 FROM core.activity_entries e
                  WHERE e.activity_entry_id = d.activity_entry_id
                    AND e.source IS DISTINCT FROM 'pdbbind');

-- Molecules are unique per (source, InChIKey) and never merged across sources (D17).
CREATE VIEW pub_core.activity_molecules AS
    SELECT * FROM core.activity_molecules WHERE source IS DISTINCT FROM 'pdbbind';

CREATE VIEW pub_core.activity_molecule_sources AS
    SELECT s.* FROM core.activity_molecule_sources s
    WHERE s.source IS DISTINCT FROM 'pdbbind'
      AND EXISTS (SELECT 1 FROM core.activity_molecules m
                  WHERE m.activity_molecule_id = s.activity_molecule_id
                    AND m.source IS DISTINCT FROM 'pdbbind');

-- ChEMBL compounds (families of the build's ChEMBL molecules) and their names: no PDBbind rows.
CREATE VIEW pub_core.activity_chembl_molecules AS
    SELECT * FROM core.activity_chembl_molecules;
CREATE VIEW pub_core.activity_molecule_names AS
    SELECT * FROM core.activity_molecule_names;
-- Every PDB entry with a protein chain and its target (migration 0022, D23); PDB data only.
SELECT $$CREATE VIEW pub_core.structure_pdb_entries AS
       SELECT * FROM core.structure_pdb_entries$$
WHERE to_regclass('core.structure_pdb_entries') IS NOT NULL
\gexec

CREATE VIEW pub_core.activity_molecule_parts AS
    SELECT p.* FROM core.activity_molecule_parts p
    WHERE EXISTS (SELECT 1 FROM core.activity_molecules m
                  WHERE m.activity_molecule_id = p.activity_molecule_id
                    AND m.source IS DISTINCT FROM 'pdbbind');

CREATE VIEW pub_core.activity_molecule_part_stereoisomers AS
    SELECT s.* FROM core.activity_molecule_part_stereoisomers s
    WHERE EXISTS (SELECT 1 FROM core.activity_molecule_parts p
                  JOIN core.activity_molecules m USING (activity_molecule_id)
                  WHERE p.activity_molecule_part_id = s.activity_molecule_part_id
                    AND m.source IS DISTINCT FROM 'pdbbind');

CREATE VIEW pub_core.activity_targets AS
    SELECT * FROM core.activity_targets WHERE source IS DISTINCT FROM 'pdbbind';

CREATE VIEW pub_core.activity_target_sequences AS
    SELECT ts.* FROM core.activity_target_sequences ts
    WHERE EXISTS (SELECT 1 FROM core.activity_targets t
                  WHERE t.activity_target_id = ts.activity_target_id
                    AND t.source IS DISTINCT FROM 'pdbbind');

-- A sequence stays if any non-PDBbind target uses it.
CREATE VIEW pub_core.activity_sequences AS
    SELECT s.* FROM core.activity_sequences s
    WHERE EXISTS (SELECT 1 FROM core.activity_target_sequences ts
                  JOIN core.activity_targets t USING (activity_target_id)
                  WHERE ts.activity_sequence_id = s.activity_sequence_id
                    AND t.source IS DISTINCT FROM 'pdbbind');

-- PDBbind rows have no assays or documents; filtered anyway, in case that changes.
CREATE VIEW pub_core.activity_assays AS
    SELECT a.* FROM core.activity_assays a
    WHERE a.activity_target_id IS NULL
       OR EXISTS (SELECT 1 FROM core.activity_targets t
                  WHERE t.activity_target_id = a.activity_target_id
                    AND t.source IS DISTINCT FROM 'pdbbind');

CREATE VIEW pub_core.activity_documents AS
    SELECT * FROM core.activity_documents WHERE source IS DISTINCT FROM 'pdbbind';

-- Parameters and versions only: PDBbind keys go, and so do counts, which include PDBbind rows.
CREATE VIEW pub_core.build_info AS
    SELECT * FROM core.build_info
    WHERE key NOT ILIKE '%pdbbind%' AND NOT (side = 'activity' AND key LIKE 'n\_%')
      AND key NOT LIKE 'public\_ids\_%'
      AND key NOT IN ('duplicate_inchikeys', 'merged_molecules', 'excluded_molecules',
                      'counterion_parts', 'unwanted_parts', 'standardization_failures',
                      'representation_failures');

-- ------------------------------------------------------------------ derived
CREATE VIEW pub_derived.molecule_link_types AS SELECT * FROM derived.molecule_link_types;

CREATE VIEW pub_derived.molecule_links AS
    SELECT l.* FROM derived.molecule_links l
    WHERE EXISTS (SELECT 1 FROM core.activity_molecules m
                  WHERE m.activity_molecule_id = l.activity_molecule_id
                    AND m.source IS DISTINCT FROM 'pdbbind');

CREATE VIEW pub_derived.sequence_matches AS
    SELECT x.* FROM derived.sequence_matches x
    WHERE EXISTS (SELECT 1 FROM pub_core.activity_sequences s
                  WHERE s.activity_sequence_id = x.activity_sequence_id);

CREATE VIEW pub_derived.sequence_alignments AS
    SELECT x.* FROM derived.sequence_alignments x
    WHERE EXISTS (SELECT 1 FROM pub_core.activity_sequences s
                  WHERE s.activity_sequence_id = x.activity_sequence_id);

CREATE VIEW pub_derived.target_links AS
    SELECT l.* FROM derived.target_links l
    WHERE EXISTS (SELECT 1 FROM core.activity_targets t
                  WHERE t.activity_target_id = l.activity_target_id
                    AND t.source IS DISTINCT FROM 'pdbbind');

CREATE VIEW pub_derived.entry_links AS
    SELECT l.* FROM derived.entry_links l
    WHERE EXISTS (SELECT 1 FROM core.activity_entries e
                  WHERE e.activity_entry_id = l.activity_entry_id
                    AND e.source IS DISTINCT FROM 'pdbbind');

-- Best links are ranked per activity source (D4 step 4), so removing PDBbind rows leaves the
-- is_best_link of the others unchanged.
CREATE VIEW pub_derived.entry_link_details AS
    SELECT * FROM derived.entry_link_details WHERE activity_source IS DISTINCT FROM 'pdbbind';

CREATE VIEW pub_derived.run_info AS
    SELECT * FROM derived.run_info WHERE key NOT ILIKE '%pdbbind%' AND key NOT LIKE 'n\_%';

-- ------------------------------------------------------------------ ids (public IDs, D20)
-- Only where the schema exists (migration 0018); \gexec runs the statements one by one.
SELECT stmt FROM (VALUES
  ($$CREATE VIEW pub_ids.public_molecule_sources AS
       SELECT * FROM ids.public_molecule_sources WHERE source IS DISTINCT FROM 'pdbbind'$$),
  ($$CREATE VIEW pub_ids.public_molecule_changes AS
       SELECT * FROM ids.public_molecule_changes WHERE source IS DISTINCT FROM 'pdbbind'$$),
  ($$CREATE VIEW pub_ids.public_activities AS
       SELECT * FROM ids.public_activities WHERE source IS DISTINCT FROM 'pdbbind'$$),
  -- An ID is public if a public row uses it (or a public change names it).
  ($$CREATE VIEW pub_ids.public_molecules AS
       SELECT p.* FROM ids.public_molecules p
       WHERE EXISTS (SELECT 1 FROM pub_core.structure_molecules x
                     WHERE x.public_molecule_id = p.public_molecule_id)
          OR EXISTS (SELECT 1 FROM pub_core.structure_molecule_parts x
                     WHERE x.public_molecule_id = p.public_molecule_id)
          OR EXISTS (SELECT 1 FROM pub_core.activity_molecules x
                     WHERE x.public_molecule_id = p.public_molecule_id)
          OR EXISTS (SELECT 1 FROM pub_core.activity_molecule_parts x
                     WHERE x.public_molecule_id = p.public_molecule_id)
          OR EXISTS (SELECT 1 FROM pub_ids.public_molecule_changes c
                     WHERE p.public_molecule_id IN (c.old_public_molecule_id,
                                                    c.new_public_molecule_id))$$),
  ($$CREATE VIEW pub_ids.public_targets AS
       SELECT p.* FROM ids.public_targets p
       WHERE EXISTS (SELECT 1 FROM pub_core.structure_targets x
                     WHERE x.public_target_id = p.public_target_id)
          OR EXISTS (SELECT 1 FROM pub_core.activity_targets x
                     WHERE x.public_target_id = p.public_target_id)$$)
) v(stmt)
WHERE to_regnamespace('ids') IS NOT NULL
\gexec
-- UniProt accessions per public target (migration 0019, D21): no source is PDBbind, but
-- only targets a public row uses are listed.
SELECT $$CREATE VIEW pub_ids.public_target_accessions AS
       SELECT a.* FROM ids.public_target_accessions a
       WHERE EXISTS (SELECT 1 FROM pub_ids.public_targets p
                     WHERE p.public_target_id = a.public_target_id)$$
WHERE to_regclass('ids.public_target_accessions') IS NOT NULL
\gexec

-- ------------------------------------------------------------------ privileges
SELECT format('GRANT CONNECT ON DATABASE %I TO explorer_public, explorer_licensed',
              current_database()) \gexec

REVOKE ALL ON SCHEMA core, derived FROM explorer_public;
GRANT USAGE ON SCHEMA pub_core, pub_derived, pub_ids TO explorer_public;
GRANT SELECT ON ALL TABLES IN SCHEMA pub_core, pub_derived, pub_ids TO explorer_public;

GRANT USAGE ON SCHEMA core, derived TO explorer_licensed;
GRANT SELECT ON ALL TABLES IN SCHEMA core, derived TO explorer_licensed;
SELECT 'GRANT USAGE ON SCHEMA ids TO explorer_licensed; '
       'GRANT SELECT ON ALL TABLES IN SCHEMA ids TO explorer_licensed'
WHERE to_regnamespace('ids') IS NOT NULL
\gexec

-- Staging schemas that exist here: PDB (CC0), BindingDB and UniProt (CC BY 4.0) for
-- everyone, PDBbind only after login.
SELECT format('GRANT USAGE ON SCHEMA %1$I TO %2$s; GRANT SELECT ON ALL TABLES IN SCHEMA %1$I TO %2$s',
              nspname,
              CASE WHEN nspname = 'pdbbind_staging' THEN 'explorer_licensed'
                   ELSE 'explorer_public, explorer_licensed' END)
FROM pg_namespace
WHERE nspname IN ('pdb_staging', 'bindingdb_staging', 'pdbbind_staging', 'uniprot_staging')
\gexec

-- A core/derived table without a pub_ view is unreadable for anonymous visitors. Say so.
DO $$
DECLARE missing text;
BEGIN
    SELECT string_agg(n.nspname || '.' || c.relname, ', ' ORDER BY n.nspname, c.relname) INTO missing
    FROM pg_class c JOIN pg_namespace n ON n.oid = c.relnamespace
    WHERE n.nspname IN ('core', 'derived', 'ids') AND c.relkind IN ('r', 'p', 'v', 'm')
      AND to_regclass(format('%I.%I', 'pub_' || n.nspname, c.relname)) IS NULL;
    IF missing IS NOT NULL THEN
        RAISE WARNING 'no PDBbind-free view (anonymous visitors cannot read these): %', missing;
    END IF;
END $$;

COMMIT;
