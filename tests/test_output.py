from pathlib import Path

from amplicon_primer_design.output import (
    _oligo_molecular_weight_da,
    _snapgene_primer_name,
    write_bed,
)
from amplicon_primer_design.primer_design import PrimerPairDesign
from amplicon_primer_design.windows import AmpliconWindow


def test_snapgene_molecular_weight_matches_expected_formula():
    seq = "GCCGTGGTACCTGCAAG"
    assert round(_oligo_molecular_weight_da(seq), 1) == 5211.4


def test_snapgene_primer_name_uses_primer_set_direction_format():
    assert _snapgene_primer_name("Amplicon_001", "F") == "Primer Set 1 - FWD"
    assert _snapgene_primer_name("Amplicon_025", "R") == "Primer Set 25 - REV"


def _design(amplicon_id: str, start: int, end: int) -> PrimerPairDesign:
    window = AmpliconWindow(
        amplicon_id=amplicon_id,
        index=0,
        start=start,
        end=end,
        target_start=start,
        target_end=end,
        target_size=end - start,
    )
    return PrimerPairDesign(
        amplicon_id=amplicon_id,
        window=window,
        forward=None,
        reverse=None,
        amplicon_start=start,
        amplicon_end=end,
        amplicon_length=end - start,
        pair_heterodimer_tm=0.0,
        tm_difference=0.0,
        score=0.0,
        constraint_relaxation_used="",
        status="pass",
        notes="",
        source="test",
    )


def test_bed_uses_the_input_fasta_record_id_as_chrom(tmp_path: Path):
    designs = [_design("Amplicon_001", 0, 989), _design("Amplicon_002", 880, 1874)]

    path = write_bed(designs, tmp_path, chrom="NC_045512.2")

    lines = path.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["NC_045512.2", "0", "989", "Amplicon_001", "0", "."]
    assert all(line.startswith("NC_045512.2\t") for line in lines)


def test_bed_chrom_whitespace_is_collapsed(tmp_path: Path):
    path = write_bed([_design("Amplicon_001", 0, 100)], tmp_path, chrom="my target")

    assert path.read_text(encoding="utf-8").startswith("my_target\t")
