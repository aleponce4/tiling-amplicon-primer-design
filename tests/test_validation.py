from amplicon_primer_design.config import DesignConfig
from amplicon_primer_design.primer_design import PrimerCandidate, PrimerPairDesign
from amplicon_primer_design.validation import validate_final_designs
from amplicon_primer_design.windows import AmpliconWindow


TARGET = "ATGCCATTAACG" + ("AT" * 38) + "TCATTGGTACGC"
FWD = "ATGCCATTAACG"
REV = "GCGTACCAATGA"


def _config(**kwargs):
    values = {
        "fasta": "target.fasta",
        "min_coverage": 1,
        "target_amplicon_size": 100,
        "min_amplicon_size": 50,
        "max_amplicon_size": 120,
        "end_min_amplicon_size": 30,
        "end_max_amplicon_size": 120,
        "min_primer_length": 12,
        "max_primer_length": 12,
        "preferred_primer_length": 12,
        "relaxed_min_primer_length": 12,
        "relaxed_max_primer_length": 12,
        "min_primer_tm": 50,
        "max_primer_tm": 70,
        "relaxed_max_tm_difference": 4,
        "specificity_3prime_seed_length": 6,
    }
    values.update(kwargs)
    return DesignConfig(**values)


def _primer(name: str, sequence: str, direction: str, start: int, end: int, tm: float = 60.0) -> PrimerCandidate:
    return PrimerCandidate(
        name=name,
        sequence=sequence,
        direction=direction,
        start=start,
        end=end,
        length=len(sequence),
        tm=tm,
        gc=50.0,
        hairpin_tm=0.0,
        homodimer_tm=0.0,
        homopolymer_run=4,
        self_any_tm=0.0,
        self_end_tm=0.0,
        end_stability=0.0,
    )


def _design(
    start: int = 0,
    end: int = 100,
    f_tm: float = 60.0,
    r_tm: float = 60.0,
    relaxation: str = "strict;primer_length=12",
) -> PrimerPairDesign:
    window = AmpliconWindow(
        amplicon_id="Amplicon_001",
        index=0,
        start=0,
        end=100,
        target_start=0,
        target_end=100,
        target_size=100,
        is_first=True,
        is_last=True,
    )
    forward = _primer("Amplicon_001_F", FWD, "F", start, start + len(FWD), tm=f_tm)
    reverse = _primer("Amplicon_001_R", REV, "R", end - len(REV), end, tm=r_tm)
    return PrimerPairDesign(
        amplicon_id="Amplicon_001",
        window=window,
        forward=forward,
        reverse=reverse,
        amplicon_start=forward.start,
        amplicon_end=reverse.end,
        amplicon_length=reverse.end - forward.start,
        pair_heterodimer_tm=0.0,
        tm_difference=abs(f_tm - r_tm),
        score=0.0,
        constraint_relaxation_used=relaxation,
        status="pass",
        notes="test",
        pair_compl_any_tm=0.0,
        pair_compl_end_tm=0.0,
    )


def test_final_validation_fails_when_first_base_not_covered():
    result = validate_final_designs([_design(start=10)], target_sequence=TARGET, config=_config())

    assert "first_base_coverage_not_met:0_lt_1" in result.global_failures
    assert result.coverage_summary.min_coverage == 0


def test_final_validation_fails_when_last_base_not_covered():
    result = validate_final_designs([_design(end=90)], target_sequence=TARGET, config=_config())

    assert "last_base_coverage_not_met:0_lt_1" in result.global_failures
    assert result.coverage_summary.min_coverage == 0


def test_final_validation_allows_bounded_three_prime_terminal_skip():
    result = validate_final_designs(
        [_design(end=90, relaxation="three_prime_terminal_shifted;primer_length=12")],
        target_sequence=TARGET,
        config=_config(max_3prime_terminal_skip=10),
    )

    assert result.is_pass
    assert result.coverage_summary.min_coverage == 0
    assert result.coverage_summary.effective_min_coverage == 1
    assert result.coverage_summary.allowed_3prime_terminal_skip_bases == 10


def test_final_validation_fails_three_prime_terminal_skip_above_limit():
    result = validate_final_designs(
        [_design(end=90, relaxation="three_prime_terminal_shifted;primer_length=12")],
        target_sequence=TARGET,
        config=_config(max_3prime_terminal_skip=5),
    )

    assert not result.is_pass
    assert "three_prime_terminal_skip_not_allowed_or_too_large" in result.designs[0].notes


def test_final_validation_passes_terminal_coverage():
    result = validate_final_designs([_design()], target_sequence=TARGET, config=_config())

    assert result.is_pass
    assert result.coverage_summary.min_coverage == 1


def test_final_validation_fails_post_reuse_tm_difference_violation():
    result = validate_final_designs([_design(f_tm=55.0, r_tm=65.0)], target_sequence=TARGET, config=_config())

    assert not result.designs[0].is_success
    assert "tm_difference_above_relaxed_max" in result.designs[0].notes
