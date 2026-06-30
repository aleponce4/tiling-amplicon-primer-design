from amplicon_primer_design.config import DesignConfig
from amplicon_primer_design.specificity import scan_primer_specificity


class _Primer:
    name = "Primer_1"
    direction = "F"

    def __init__(self, sequence: str):
        self.sequence = sequence


def test_primer_with_one_exact_binding_site_passes():
    config = DesignConfig(fasta="target.fasta", specificity_3prime_seed_length=4)
    result = scan_primer_specificity(
        _Primer("ATGCCATTAA"),
        amplicon_id="Amplicon_001",
        target_sequence="GGGATGCCATTAACCC",
        config=config,
    )

    assert result.is_pass
    assert result.full_total_count == 1
    assert result.seed_total_count == 1


def test_multiple_full_length_sites_fail():
    config = DesignConfig(fasta="target.fasta", specificity_3prime_seed_length=4)
    result = scan_primer_specificity(
        _Primer("CCCC"),
        amplicon_id="Amplicon_001",
        target_sequence="AAAACCCCAAAACCCC",
        config=config,
    )

    assert not result.is_pass
    assert result.full_total_count == 2
    assert "multiple_full_length_target_matches" in result.reasons


def test_multiple_full_length_sites_are_hard_fail_even_if_config_disables_flag():
    config = DesignConfig(
        fasta="target.fasta",
        specificity_3prime_seed_length=4,
        fail_on_full_length_multi_bind=False,
    )
    result = scan_primer_specificity(
        _Primer("CCCC"),
        amplicon_id="Amplicon_001",
        target_sequence="AAAACCCCAAAACCCC",
        config=config,
    )

    assert not result.is_pass
    assert "multiple_full_length_target_matches" in result.reasons


def test_multiple_three_prime_seed_sites_fail():
    config = DesignConfig(fasta="target.fasta", specificity_3prime_seed_length=4)
    result = scan_primer_specificity(
        _Primer("ATGCCATTAA"),
        amplicon_id="Amplicon_001",
        target_sequence="ATGCCATTAAGGGTTAA",
        config=config,
    )

    assert not result.is_pass
    assert result.full_total_count == 1
    assert result.seed_total_count == 2
    assert "multiple_3prime_seed_target_matches" in result.reasons


def test_reverse_complement_target_match_is_counted():
    config = DesignConfig(fasta="target.fasta", specificity_3prime_seed_length=4)
    result = scan_primer_specificity(
        _Primer("AAAACCCC"),
        amplicon_id="Amplicon_001",
        target_sequence="GGGGTTTT",
        config=config,
    )

    assert result.full_forward_count == 0
    assert result.full_reverse_count == 1
    assert result.full_total_count == 1
