"""The "best links only" condition under the link type and Tanimoto filters (no database)."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from common import TANIMOTO_STEPS, best_links_sql, public_sql  # noqa: E402


def test_unfiltered_uses_the_stored_best_links():
    assert best_links_sql("d", all_types=True, min_tanimoto=None) == "d.is_best_link"


def test_databases_without_level_rank_keep_the_stored_best_links():
    assert best_links_sql("d", all_types=False, min_tanimoto=0.7, ranked=False) == (
        "d.is_best_link"
    )


def test_a_filter_takes_rank_one_at_the_best_remaining_level():
    sql = best_links_sql("d", all_types=False, min_tanimoto=None)
    assert sql.startswith(
        "d.level_rank = 1 AND (d.structure_ligand_instance_id, d.activity_source, "
        "d.molecule_link_type_id) IN (SELECT x.structure_ligand_instance_id, "
        "x.activity_source, min(x.molecule_link_type_id)"
    )
    assert sql.endswith("GROUP BY 1, 2)")
    assert "name = ANY(:types)" in sql
    assert "tanimoto" not in sql


def test_scope_limits_the_grouped_pass():
    sql = best_links_sql("d", all_types=False, min_tanimoto=None, scope="x.pdb_id = :p")
    assert "AND x.pdb_id = :p GROUP BY 1, 2)" in sql


def test_a_tanimoto_floor_applies_inside_the_subquery_too():
    sql = best_links_sql("e", all_types=True, min_tanimoto=0.6)
    assert "x.tanimoto >= :min_tanimoto" in sql and sql.startswith("e.level_rank = 1")
    # Public mode reads the PDBbind-free views, the subquery included.
    assert "pub_derived.entry_link_details x" in public_sql(sql)


def test_slider_steps_are_the_band_edges_of_the_ranking():
    # The ranking's bands are 0.1 wide (linking/selection.py, BAND_WIDTH); a floor between
    # two edges could cut the stored rank 1 of a level and keep a lower rank.
    steps = [s for s in TANIMOTO_STEPS if s != "off"]
    assert steps == [round(0.5 + 0.1 * i, 1) for i in range(6)]
