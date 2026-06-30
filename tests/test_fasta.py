from pathlib import Path

import pytest

from amplicon_primer_design.fasta import FastaError, load_target_sequence


def test_multi_record_fasta_concatenates_in_input_order(tmp_path: Path):
    fasta = tmp_path / "target.fasta"
    fasta.write_text(">part1\nACGT\n>part2\nTTAA\n", encoding="utf-8")
    target = load_target_sequence(fasta)
    assert target.record_id == "part1+part2"
    assert target.sequence == "ACGTTTAA"
    assert target.source_records == ("part1", "part2")


def test_multi_record_fasta_can_still_select_record_id(tmp_path: Path):
    fasta = tmp_path / "target.fasta"
    fasta.write_text(">part1\nACGT\n>part2\nTTAA\n", encoding="utf-8")
    target = load_target_sequence(fasta, record_id="part2")
    assert target.record_id == "part2"
    assert target.sequence == "TTAA"


def test_multi_record_rejects_when_concatenation_disabled(tmp_path: Path):
    fasta = tmp_path / "target.fasta"
    fasta.write_text(">part1\nACGT\n>part2\nTTAA\n", encoding="utf-8")
    with pytest.raises(FastaError, match="contains 2 records"):
        load_target_sequence(fasta, concatenate_records=False)

