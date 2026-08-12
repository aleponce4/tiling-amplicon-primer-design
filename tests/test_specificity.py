import pytest

from amplicon_primer_design.config import ConfigError, DesignConfig, build_config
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


def test_full_length_multi_binding_has_no_config_escape_hatch():
    """Multiple full-length binding sites are a hard failure; no setting turns that off."""
    with pytest.raises(ConfigError, match="fail_on_full_length_multi_bind"):
        build_config(
            file_data={
                "fasta": "target.fasta",
                "specificity": {"fail_on_full_length_multi_bind": False},
            }
        )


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
