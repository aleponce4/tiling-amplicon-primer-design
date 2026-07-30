from amplicon_primer_design.output import (
    _oligo_molecular_weight_da,
    _snapgene_primer_name,
)


def test_snapgene_molecular_weight_matches_expected_formula():
    seq = "GCCGTGGTACCTGCAAG"
    assert round(_oligo_molecular_weight_da(seq), 1) == 5211.4


def test_snapgene_primer_name_uses_primer_set_direction_format():
    assert _snapgene_primer_name("Amplicon_001", "F") == "Primer Set 1 - FWD"
    assert _snapgene_primer_name("Amplicon_025", "R") == "Primer Set 25 - REV"
