"""Offline tests for the pure parts of sequence comparison: FASTA, btop, commands."""

from __future__ import annotations

import subprocess

import pytest

from bioactivity_linker.sequences import blast, btop
from bioactivity_linker.sequences.fasta import clean_sequence, fasta_record, write_fasta
from bioactivity_linker.sequences.rules import TargetRule

SEQUENCE = "MKVLAAGIVGLNLGGKYSAQTR"


def test_clean_sequence_replaces_unknown_characters():
    assert clean_sequence(" mkv-l*x \n") == "MKVXLXX"


def test_fasta_record_wraps_at_the_line_width():
    record = fasta_record("abc", SEQUENCE, width=10)
    assert record == ">abc\nMKVLAAGIVG\nLNLGGKYSAQ\nTR\n"


def test_write_fasta_writes_every_record_and_no_part_file(tmp_path):
    path = tmp_path / "sub" / "seqs.fasta"
    assert write_fasta(path, [("a", SEQUENCE), ("b", "ACDEF")]) == 2
    assert path.read_text().startswith(">a\n")
    assert list(tmp_path.glob("**/*.part")) == []


def test_outfmt_columns_match_the_blast_fields():
    assert len(blast.OUTFMT_COLUMNS) == len(blast.OUTFMT_FIELDS)
    assert blast.OUTFMT.startswith("6 qseqid sseqid")


def test_blastp_command_carries_the_parameters(tmp_path):
    command = blast.blastp_command(
        tmp_path / "q.fasta",
        tmp_path / "db" / "activity",
        tmp_path / "hits.tsv",
        params=blast.BlastParams(threads=3, max_hsps=4),
    )
    assert command[0] == "blastp"
    assert "-num_threads" in command and command[command.index("-num_threads") + 1] == "3"
    assert command[command.index("-max_hsps") + 1] == "4"
    assert command[command.index("-outfmt") + 1] == blast.OUTFMT


def test_blast_version_parses_the_output():
    def run(command, **kwargs):
        assert command == ["blastp", "-version"]
        return subprocess.CompletedProcess(command, 0, stdout="blastp: 2.16.0+\n", stderr="")

    assert blast.blast_version(run=run) == "2.16.0+"


def test_blast_version_reports_a_missing_program():
    def run(command, **kwargs):
        raise FileNotFoundError(command[0])

    with pytest.raises(blast.BlastNotInstalledError, match="BLAST"):
        blast.blast_version(run=run)


def test_fingerprint_changes_with_the_parameters_but_not_with_the_threads():
    base = dict(version="2.16.0+", structure_set="a", activity_set="b")
    one = blast.fingerprint(params=blast.BlastParams(threads=1), **base)
    assert one == blast.fingerprint(params=blast.BlastParams(threads=8), **base)
    assert one != blast.fingerprint(params=blast.BlastParams(evalue=1e-3), **base)
    assert one != blast.fingerprint(params=blast.BlastParams(), **{**base, "activity_set": "c"})


def test_btop_tokens_split_counts_and_pairs():
    assert list(btop.tokens("12AG3-T4")) == [12, ("A", "G"), 3, ("-", "T"), 4]


def test_btop_columns_count_positions_through_gaps():
    # Query positions 10..13, subject 100..103, with one insertion in the subject.
    columns = list(btop.columns("2AG-T1", query_start=10, subject_start=100))
    assert [(c.query_position, c.subject_position) for c in columns] == [
        (10, 100),
        (11, 101),
        (12, 102),
        (None, 103),
        (13, 104),
    ]
    assert [c.is_identity for c in columns] == [True, True, False, False, True]


def test_btop_position_map_marks_gaps_in_the_subject():
    mapping = btop.position_map("1A-1", query_start=5, subject_start=50)
    assert mapping == {5: 50, 6: None, 7: 51}


def test_btop_substitutions_skip_gap_columns():
    assert [
        (c.query_residue, c.subject_residue)
        for c in btop.substitutions("2AG-T1TA", query_start=1, subject_start=1)
    ] == [("A", "G"), ("T", "A")]


def test_btop_rejects_a_truncated_string():
    with pytest.raises(ValueError, match="Truncated"):
        list(btop.tokens("12A"))


def test_target_rule_condition_uses_the_rule_parameters():
    rule = TargetRule()
    assert set(rule.params()) == {"min_identity", "min_coverage", "max_evalue"}
    for name in rule.params():
        assert f":{name}" in TargetRule.CONDITION
