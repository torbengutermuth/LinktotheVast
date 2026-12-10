"""Activity targets: one per ChEMBL target, plus one per variant with the variant applied."""

import hashlib

import pytest

from linktothevast.ingestion.entries import SampleExtras, sample_condition
from linktothevast.ingestion.sources.chembl_entries import (
    Component,
    TargetInfo,
    Variant,
    define_targets,
    sequence_md5,
    variant_sequences,
)


def _info(tid: int) -> TargetInfo:
    return TargetInfo(tid, f"CHEMBL{tid}", f"target {tid}", "SINGLE PROTEIN", "Homo sapiens", 9606)


TARGETS = {tid: _info(tid) for tid in (1, 2, 3, 4)}
KINASE = Component(1, 10, "P00519", "MKINASE")
ALPHA = Component(2, 20, "P11111", "MALPHA")
BETA = Component(2, 21, "P22222", "MBETA")


def test_sequence_md5_matches_postgres_md5():
    assert sequence_md5("MKINASE") == hashlib.md5(b"MKINASE").hexdigest()


def test_variant_replaces_component_with_same_accession():
    variant = Variant(2, 5, "A2V", "P22222", "MBETA-V")
    sequences = variant_sequences([ALPHA, BETA], variant)
    assert [(s.sequence, s.component_id, s.is_variant) for s in sequences] == [
        ("MALPHA", 20, False),
        ("MBETA-V", 21, True),
    ]


def test_unmatched_variant_replaces_a_single_component():
    variant = Variant(1, 6, "T315I", "Q99999", "MKINASE-T315I")
    [only] = variant_sequences([KINASE], variant)
    assert (only.sequence, only.component_id, only.is_variant) == ("MKINASE-T315I", 10, True)


def test_unmatched_variant_is_added_to_a_complex():
    variant = Variant(2, 7, "X1Y", "Q99999", "MOTHER")
    sequences = variant_sequences([ALPHA, BETA], variant)
    assert [s.sequence for s in sequences] == ["MALPHA", "MBETA", "MOTHER"]
    assert sequences[-1].component_id is None and sequences[-1].is_variant


def test_variant_of_target_without_protein_components_has_only_the_variant():
    [only] = variant_sequences([], Variant(3, 8, "M1A", "Q1", "MVAR"))
    assert only.sequence == "MVAR" and only.is_variant


def test_define_targets():
    definitions = define_targets(
        TARGETS,
        [BETA, KINASE, ALPHA],
        [Variant(1, 6, "T315I", "P00519", "MKINASE-T315I"), Variant(3, 8, "M1A", "Q1", "MVAR")],
    )
    keys = [(d.activity_target_id, d.info.tid, d.variant_id) for d in definitions]
    # Target 4 has no protein sequence, so it has no definition; ids follow (tid, variant).
    assert keys == [(1, 1, None), (2, 1, 6), (3, 2, None), (4, 3, 8)]
    assert [s.sequence for s in definitions[2].sequences] == ["MALPHA", "MBETA"]
    assert definitions[1].mutation == "T315I"
    assert [s.sequence for s in definitions[1].sequences] == ["MKINASE-T315I"]
    assert [d.name for d in definitions] == [
        "target 1",
        "target 1_variant1",
        "target 2",
        "target 3_variant1",
    ]
    assert definitions[1].variant_ids == (6,) and definitions[0].variant_number is None


def test_variant_targets_are_numbered_per_target_in_variant_order():
    variants = [
        Variant(1, 9, "Y253F", "P00519", "MKINASE-Y253F"),
        Variant(1, 6, "T315I", "P00519", "MKINASE-T315I"),
        Variant(2, 7, "A2V", "P22222", "MBETA-V"),
    ]
    definitions = define_targets(TARGETS, [KINASE, ALPHA, BETA], variants)
    named = [(d.variant_id, d.variant_number, d.name) for d in definitions if d.variant_id]
    assert named == [
        (6, 1, "target 1_variant1"),
        (9, 2, "target 1_variant2"),
        (7, 1, "target 2_variant1"),
    ]


def test_variants_with_the_same_sequence_share_one_variant_target():
    # ChEMBL 37 has this: S94A recorded under two accessions with one sequence.
    variants = [
        Variant(1, 1463, "S94A", "M9TGV3", "MKINASE-S94A"),
        Variant(1, 551, "S94A", "P00519", "MKINASE-S94A"),
        Variant(1, 600, "T315I", "P00519", "MKINASE-T315I"),
    ]
    definitions = define_targets(TARGETS, [KINASE], variants)
    merged, other = (d for d in definitions if d.variant_id)
    assert (merged.variant_id, merged.variant_ids, merged.mutation) == (551, (551, 1463), "S94A")
    assert merged.name == "target 1_variant1" and other.name == "target 1_variant2"
    assert [s.sequence for s in merged.sequences] == ["MKINASE-S94A"]


def test_identical_component_sequences_are_listed_once():
    twin = Component(2, 22, "P33333", "MALPHA")
    [definition] = define_targets(TARGETS, [ALPHA, twin], [])
    assert [s.component_id for s in definition.sequences] == [20]


def test_packaged_sample_extras_hold_the_3qrj_case():
    extras = SampleExtras.load()
    assert "3QRJ" in extras.pdb_ids and "CHEMBL1862" in extras.chembl_targets


def test_sample_extras_are_normalized_and_validated(tmp_path):
    path = tmp_path / "extras.toml"
    path.write_text('pdb_ids = ["3qrj", "1IEP", "3QRJ"]\nchembl_targets = []\n')
    extras = SampleExtras.load(path)
    assert extras.pdb_ids == ("1IEP", "3QRJ") and extras.chembl_targets == ()
    assert SampleExtras.sql_list(extras.chembl_targets) == "NULL"
    assert SampleExtras.sql_list(extras.pdb_ids) == "'1IEP', '3QRJ'"
    with pytest.raises(ValueError):
        SampleExtras(pdb_ids=("1IEP'; DROP TABLE x; --",))


def test_packaged_sample_extras_hold_the_case_19_molecules():
    extras = SampleExtras.load()
    # D/L-ribose (RB5/ROR) and BindingDB 704137/704138 (docs/cases.md case 19)
    assert {"PYMYPHUHKUWMLA", "UEXOAIDLXUMQGS"} <= set(extras.inchikey_blocks)


def test_inchikey_blocks_widen_the_bucket_rule_on_both_sides(tmp_path):
    path = tmp_path / "extras.toml"
    path.write_text('inchikey_blocks = ["pymyphuhkuwmla"]\n')
    extras = SampleExtras.load(path)
    assert extras.inchikey_blocks == ("PYMYPHUHKUWMLA",)
    condition = extras.condition("k.inchikey", 10)
    assert condition.startswith("((('x' ||") and "% 10 = 0" in condition
    assert condition.endswith("OR left(k.inchikey, 14) IN ('PYMYPHUHKUWMLA'))")
    assert '"inchikey_blocks": ["PYMYPHUHKUWMLA"]' in extras.label()
    with pytest.raises(ValueError):
        SampleExtras(inchikey_blocks=("PYMYPHUHKUWMLA-LMVFSUKVSA-N",))


def test_extras_without_blocks_keep_the_bucket_rule_and_the_old_label():
    extras = SampleExtras(pdb_ids=("3QRJ",), chembl_targets=("CHEMBL1862",))
    assert extras.condition("inchikey", 10) == sample_condition("inchikey", 10)
    assert extras.label() == '{"chembl_targets": ["CHEMBL1862"], "pdb_ids": ["3QRJ"]}'
