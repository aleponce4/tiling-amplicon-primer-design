import pytest

from amplicon_primer_design.coverage import (
    compute_coverage,
    compute_neighboring_overlaps,
)


def test_coverage_summary_counts_uncovered_and_redundant_bases():
    _values, summary = compute_coverage(
        10,
        [(0, 5), (3, 8)],
        target_amplicon_size=5,
    )
    assert summary.min_coverage == 0
    assert summary.max_coverage == 2
    assert summary.number_uncovered_bases == 2
    assert summary.number_bases_coverage_1 == 6
    assert summary.number_bases_coverage_2_or_more == 2


def test_coverage_mean_and_cv():
    _values, summary = compute_coverage(
        4,
        [(0, 4), (0, 4)],
        target_amplicon_size=4,
    )
    assert summary.mean_coverage == 2.0
    assert summary.coverage_cv == 0.0


def test_neighboring_overlaps():
    assert compute_neighboring_overlaps([(0, 100), (80, 180), (200, 300)]) == [20, 0]


def test_coverage_cv_nonzero_for_uneven_design():
    _values, summary = compute_coverage(6, [(0, 4), (2, 6)], target_amplicon_size=4)
    assert summary.coverage_cv == pytest.approx(0.3535533905)

