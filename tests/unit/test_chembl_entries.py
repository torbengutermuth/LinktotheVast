"""Activity targets: one per ChEMBL target, plus one per variant with the variant applied."""

import hashlib

from bioactivity_linker.ingestion.sources.chembl_entries import (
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


def test_identical_component_sequences_are_listed_once():
    twin = Component(2, 22, "P33333", "MALPHA")
    [definition] = define_targets(TARGETS, [ALPHA, twin], [])
    assert [s.component_id for s in definition.sequences] == [20]
