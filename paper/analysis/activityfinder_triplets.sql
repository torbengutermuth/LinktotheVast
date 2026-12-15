-- ActivityFinder's published links, from its ActivityDB dump (Ehmki, Gutermuth et al.,
-- J. Chem. Inf. Model. 2026, 66, 1013-1034; FDR record 10.25592/uhhfdm.18143,
-- activitydb_chembl35_pdbmirror_25042025-dump.sql, MD5 c1eccc436792c7a98a602cd318928971).
--
-- The paper's counts (51,330 quadruplets of PDB ID, PDB ligand, ChEMBL ligand and ChEMBL
-- target; 20,197 PDB entries, 13,734 PDB ligands, 2,585 targets, 17,829 ChEMBL ligands)
-- are those of mv_presence_union_counts: the union of the Component and Variant routes at
-- >= 80 % identity, where the PDB chain that carries the ligand is the aligned chain.
--
-- The dump's functions f_component_sequence_presence / f_variant_sequence_presence do not
-- reproduce them: their ROW_NUMBER() is partitioned by (PDB sequence, ChEMBL sequence) and
-- ordered by alignment columns only, so of all PDB entries, chains and ligands that share a
-- sequence pair one arbitrary row survives (51,494 rows, 13,988 PDB entries, 22,445
-- quadruplets on 2026-12-10). Taking the best HSP per sequence pair first and keeping every
-- ligand-assay row on it (af_union below) gives the published counts exactly. Triplets
-- (PDB ID, ChEMBL ligand, ChEMBL target) are 50,465 in that set; the paper's 46,287 could
-- not be reproduced with any definition tried (docs/reports/comparison-five-resources-2026-12-10.md).
--
-- Builds the union, checks the counts, and writes one row per quadruplet as TSV inside the
-- container (docker cp it out afterwards):
--
--   docker exec -i af-postgres psql -U af -d activitydb < paper/analysis/activityfinder_triplets.sql
--   docker cp af-postgres:/tmp/af_quadruplets.tsv data/activityfinder/2025-04-25/
--
-- Run it in a database restored from the dump, never in linker (the dump is foreign SQL).

\set ON_ERROR_STOP on
SET work_mem = '256MB';
SET max_parallel_workers_per_gather = 0;  -- parallel hash joins need more /dev/shm than a default container has

-- The dump ships every materialized view empty; only these two are needed.
REFRESH MATERIALIZED VIEW mv_pdb_ligand_chembl_activity_assay_base;
REFRESH MATERIALIZED VIEW mv_pdb_ligand_assay_link;

DROP TABLE IF EXISTS af_union;
CREATE TABLE af_union AS
WITH bm1 AS (  -- the best HSP per sequence pair, ranked as the dump's functions rank it
  SELECT DISTINCT ON (query_sid, hit_sid) bmid, query_sid, hit_sid, percent_identity,
         query_coverage, hit_coverage
  FROM blast_match WHERE percent_identity >= 80
  ORDER BY query_sid, hit_sid, percent_identity DESC, query_coverage DESC NULLS LAST,
           hit_coverage DESC NULLS LAST, bmid),
component AS (
  SELECT ps.pid, p.pdb_id AS pdb_code, ps.cid AS chain_id, ps.sid AS query_sid, bm.hit_sid,
         st.chembl_tid, la.tid, la.variant_id, la.pdblid, la.clid, la.smmclid,
         bm.percent_identity, bm.query_coverage, bm.hit_coverage, 'COMPONENT'::text AS route_type
  FROM pdb_sequence ps JOIN pdb p ON p.pid = ps.pid
  JOIN bm1 bm ON bm.query_sid = ps.sid
  JOIN chembl_component_sequence ccs ON ccs.sid = bm.hit_sid
  JOIN sequence_target st ON st.sid = ccs.sid
  JOIN mv_pdb_ligand_assay_link la ON la.pid = ps.pid AND la.cid = ps.cid
   AND la.chembl_tid = st.chembl_tid AND la.variant_id IS NULL),
variant AS (
  SELECT ps.pid, p.pdb_id, ps.cid, ps.sid, bm.hit_sid, la.chembl_tid, la.tid, la.variant_id,
         la.pdblid, la.clid, la.smmclid, bm.percent_identity, bm.query_coverage, bm.hit_coverage,
         'VARIANT'::text
  FROM pdb_sequence ps JOIN pdb p ON p.pid = ps.pid
  JOIN bm1 bm ON bm.query_sid = ps.sid
  JOIN chembl_variant_sequence cvs ON cvs.sid = bm.hit_sid
  JOIN mv_pdb_ligand_assay_link la ON la.pid = ps.pid AND la.cid = ps.cid
   AND la.variant_id = cvs.variant_id
  JOIN target t ON t.tid = la.tid)
SELECT * FROM component UNION ALL SELECT * FROM variant;

-- The published counts (paper, Results: "Across both mapping routes ...").
SELECT count(DISTINCT pdb_code) AS pdbs, count(DISTINCT chembl_tid) AS targets,
       count(DISTINCT clid) AS chembl_ligands, count(DISTINCT pdblid) AS pdb_ligands,
       count(DISTINCT (pdb_code, chembl_tid, clid, pdblid)) AS quadruplets,
       count(DISTINCT (pdb_code, chembl_tid, clid)) AS triplets
FROM af_union;

-- One row per quadruplet (PDB entry, PDB ligand structure, ChEMBL molecule, ChEMBL target),
-- with the best identity and the routes it came through.
DROP TABLE IF EXISTS af_quadruplets;
CREATE TABLE af_quadruplets AS
SELECT upper(u.pdb_code) AS pdb_id, pl.ligand_id AS het_code, pl.standard_inchi_key AS pdb_inchikey,
       cl.chembl_id AS molecule_chembl_id, cl.standard_inchi_key AS chembl_inchikey,
       t.chembl_id AS target_chembl_id, l.confidence_level, l.comment AS level_name,
       max(u.percent_identity) AS best_identity,
       bool_or(u.route_type = 'COMPONENT') AS via_component,
       bool_or(u.route_type = 'VARIANT') AS via_variant
FROM af_union u
JOIN pdb_ligand pl ON pl.pdblid = u.pdblid
JOIN chembl_ligand cl ON cl.clid = u.clid
JOIN (SELECT DISTINCT chembl_tid, chembl_id FROM target) t ON t.chembl_tid = u.chembl_tid
JOIN small_molecule_matching_confidence_level l ON l.smmclid = u.smmclid
GROUP BY 1, 2, 3, 4, 5, 6, 7, 8;

SELECT count(*) AS rows, count(DISTINCT (pdb_id, target_chembl_id, molecule_chembl_id)) AS triplets,
       count(DISTINCT pdb_id) AS pdbs, count(DISTINCT het_code) AS het_codes
FROM af_quadruplets;

\copy (SELECT * FROM af_quadruplets ORDER BY 1, 2, 4, 6, 3) TO '/tmp/af_quadruplets.tsv' WITH (FORMAT csv, DELIMITER E'\t', HEADER)
