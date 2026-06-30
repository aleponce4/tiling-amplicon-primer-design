import re

from amplicon_primer_design.config import DesignConfig
from amplicon_primer_design.pooling import assign_primer_pools
from amplicon_primer_design.primer_design import PrimerCandidate, PrimerPairDesign
from amplicon_primer_design.windows import AmpliconWindow


def _config(**kwargs):
    values = {
        "fasta": "target.fasta",
        "target_amplicon_size": 100,
        "min_primer_pools": 4,
        "max_primer_pools": 6,
        "max_pair_compl_any_th": 999.0,
        "max_pair_compl_end_th": 999.0,
    }
    values.update(kwargs)
    return DesignConfig(**values)


def _primer(name: str, direction: str, start: int) -> PrimerCandidate:
    sequences = [
        "ACGTACGTACGTACGTACGT",
        "CGTACGTACGTACGTACGTA",
        "GTACGTACGTACGTACGTAC",
        "TACGTACGTACGTACGTACG",
        "AACCGGTTAACCGGTTAACC",
        "CCAATTGGCCAATTGGCCAA",
        "GGCCAATTGGCCAATTGGCC",
        "TTGGCCAATTGGCCAATTGG",
        "ATCGATCGATCGATCGATCG",
        "CGATCGATCGATCGATCGAT",
    ]
    match = re.search(r"Amplicon_(\d+)", name)
    amplicon_index = int(match.group(1)) if match else start
    offset = (amplicon_index + (0 if direction == "F" else 5)) % len(sequences)
    sequence = sequences[offset]
    return PrimerCandidate(
        name=name,
        sequence=sequence,
        direction=direction,
        start=start,
        end=start + 20,
        length=20,
        tm=60.0,
        gc=50.0,
        hairpin_tm=0.0,
        homodimer_tm=0.0,
        homopolymer_run=1,
    )


def _design(index: int, start: int, end: int) -> PrimerPairDesign:
    amplicon_id = f"Amplicon_{index:03d}"
    window = AmpliconWindow(
        amplicon_id=amplicon_id,
        index=index - 1,
        start=start,
        end=end,
        target_start=start,
        target_end=end,
        target_size=end - start,
    )
    forward = _primer(f"{amplicon_id}_F", "F", start)
    reverse = _primer(f"{amplicon_id}_R", "R", end - 20)
    return PrimerPairDesign(
        amplicon_id=amplicon_id,
        window=window,
        forward=forward,
        reverse=reverse,
        amplicon_start=start,
        amplicon_end=end,
        amplicon_length=end - start,
        pair_heterodimer_tm=0.0,
        tm_difference=0.0,
        score=0.0,
        constraint_relaxation_used="strict;primer_length=20",
        status="pass",
        notes="test",
    )


def test_non_conflicting_designs_fit_into_four_pools():
    designs = [_design(i + 1, i * 200, i * 200 + 100) for i in range(6)]
    result = assign_primer_pools(designs, _config())

    assert result.is_pass
    assert result.pool_count == 4
    assert len(result.assignments) == 12


def test_conflict_clique_escalates_to_five_pools():
    designs = [_design(i + 1, 0, 100) for i in range(5)]
    result = assign_primer_pools(designs, _config())

    assert result.is_pass
    assert result.pool_count == 5


def test_unresolved_conflicts_are_reported_when_six_pools_are_not_enough():
    designs = [_design(i + 1, 0, 100) for i in range(7)]
    result = assign_primer_pools(designs, _config())

    assert not result.is_pass
    assert result.pool_count == 6
    assert result.unresolved_conflicts
