from amplicon_primer_design.primer_qc import (
    has_ambiguous_bases,
    max_homopolymer_run,
    primer_sequence_rejection_reason,
    reverse_complement,
)


def test_ambiguous_primer_rejected_by_default():
    assert has_ambiguous_bases("ACGTN")
    assert (
        primer_sequence_rejection_reason("ACGTN", allow_ambiguous=False, max_homopolymer=4)
        == "ambiguous_base"
    )


def test_ambiguity_allowed_with_explicit_flag():
    assert primer_sequence_rejection_reason("ACGTN", allow_ambiguous=True, max_homopolymer=4) is None


def test_homopolymer_limit_detection():
    assert max_homopolymer_run("AACCCCCGT") == 5
    assert (
        primer_sequence_rejection_reason("AACCCCCGT", allow_ambiguous=False, max_homopolymer=4)
        == "homopolymer_exceeds_limit"
    )


def test_reverse_primer_sequence_is_reverse_complement_to_order():
    target_slice = "ACGTTAGC"
    assert reverse_complement(target_slice) == "GCTAACGT"

