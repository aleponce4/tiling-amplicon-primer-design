import pytest

from amplicon_primer_design.config import ConfigError, build_config


def test_lab_tiled_1kb_is_default_preset():
    config = build_config(overrides={"fasta": "target.fasta"})

    assert config.preset == "lab_tiled_1kb"
    assert config.target_amplicon_size == "auto"
    assert config.amplicon_size_range == (850, 1150)
    assert config.end_amplicon_size_range == (400, 1150)
    assert config.min_coverage == 2
    assert config.primer_length_range == (16, 23)
    assert config.preferred_primer_length == 19
    assert (config.relaxed_min_primer_length, config.relaxed_max_primer_length) == (15, 24)


def test_auto_target_amplicon_size_rounds_near_1kb():
    config = build_config(overrides={"fasta": "target.fasta", "num_amplicons": 25})
    config.resolve_for_target_length(12000)

    assert config.target_amplicon_size == 1000
    assert "target_amplicon_size auto resolved" in config.settings_notes[0]


def test_nested_lab_preset_yaml_shape_is_supported():
    config = build_config(
        file_data={
            "preset": "lab_tiled_1kb",
            "fasta": "target.fasta",
            "amplicon_design": {
                "target_amplicon_size": "auto",
                "allowed_amplicon_size_range": [850, 1150],
                "end_amplicon_size_range": [400, 1150],
                "min_per_base_coverage": 2,
            },
            "primer_length": {"min": 16, "opt": 19, "max": 23, "relaxed_min": 15, "relaxed_max": 24},
            "primer_gc": {"min": 35, "opt_min": 45, "opt_max": 60, "max": 67},
            "primer_tm": {"min": 55, "opt_min": 58, "opt_max": 62, "max": 65},
            "primer_pair_tm_difference": {"preferred_max": 2.0, "relaxed_max": 4.0},
            "gc_clamp": {
                "prefer": True,
                "last_n_bases": 5,
                "min_gc_in_last_n": 1,
                "max_gc_in_last_n": 4,
                "do_not_require": True,
            },
            "homopolymer": {"max_length": 4},
            "ambiguous_bases": {"allow": False},
            "duplicate_primers": {"allow": True},
        }
    )

    assert config.target_amplicon_size == "auto"
    assert config.primer_tm_range == (55, 65)
    assert (config.optimal_gc_low, config.optimal_gc_high) == (45, 60)
    assert config.require_gc_clamp is False


def test_unknown_key_in_nested_section_is_rejected():
    with pytest.raises(ConfigError) as excinfo:
        build_config(
            file_data={
                "fasta": "target.fasta",
                "specificity": {"three_prime_seed_length": 12, "fail_3prime_seed_multi_binding": True},
            }
        )

    message = str(excinfo.value)
    assert "specificity" in message
    assert "fail_3prime_seed_multi_binding" in message


def test_unknown_top_level_key_is_rejected():
    with pytest.raises(ConfigError, match="not_a_real_setting"):
        build_config(file_data={"fasta": "target.fasta", "not_a_real_setting": 7})


def test_unknown_chemistry_key_is_rejected():
    with pytest.raises(ConfigError, match="chemistry"):
        build_config(file_data={"fasta": "target.fasta", "chemistry": {"mv_conc": 50.0, "salt": 1.0}})


def test_example_config_file_is_accepted():
    from pathlib import Path

    from amplicon_primer_design.config import load_config_file

    config = build_config(file_data=load_config_file(Path("examples/example_config.yaml")))

    assert config.preset == "lab_tiled_1kb"
    assert config.specificity_3prime_seed_length == 12
    assert config.fail_on_3prime_seed_multi_bind is True


def test_legacy_tiled_1kb_preset_remains_available():
    config = build_config(overrides={"fasta": "target.fasta", "preset": "legacy_tiled_1kb"})

    assert config.preset == "legacy_tiled_1kb"
    assert config.target_amplicon_size == 1000
    assert config.amplicon_size_range == (800, 1200)
    assert config.primer_length_range == (18, 24)
