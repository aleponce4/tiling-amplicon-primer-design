from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .windows import neighboring_overlaps


@dataclass(frozen=True, slots=True)
class CoverageSummary:
    target_length: int
    number_of_amplicons: int
    target_amplicon_size: int
    min_coverage: int
    max_coverage: int
    mean_coverage: float
    coverage_cv: float
    number_uncovered_bases: int
    number_bases_coverage_1: int
    number_bases_coverage_2_or_more: int
    allowed_3prime_terminal_skip_bases: int = 0
    effective_min_coverage: int = 0
    effective_number_uncovered_bases: int = 0


def coverage_array(target_length: int, intervals: list[tuple[int, int]]) -> np.ndarray:
    coverage = np.zeros(target_length, dtype=np.int32)
    for start, end in intervals:
        clipped_start = max(0, min(target_length, start))
        clipped_end = max(0, min(target_length, end))
        if clipped_end > clipped_start:
            coverage[clipped_start:clipped_end] += 1
    return coverage


def compute_coverage(
    target_length: int,
    intervals: list[tuple[int, int]],
    *,
    target_amplicon_size: int,
) -> tuple[np.ndarray, CoverageSummary]:
    values = coverage_array(target_length, intervals)
    mean = float(values.mean()) if target_length else 0.0
    std = float(values.std()) if target_length else 0.0
    cv = std / mean if mean else 0.0
    summary = CoverageSummary(
        target_length=target_length,
        number_of_amplicons=len(intervals),
        target_amplicon_size=target_amplicon_size,
        min_coverage=int(values.min()) if target_length else 0,
        max_coverage=int(values.max()) if target_length else 0,
        mean_coverage=mean,
        coverage_cv=cv,
        number_uncovered_bases=int((values == 0).sum()),
        number_bases_coverage_1=int((values == 1).sum()),
        number_bases_coverage_2_or_more=int((values >= 2).sum()),
        effective_min_coverage=int(values.min()) if target_length else 0,
        effective_number_uncovered_bases=int((values == 0).sum()),
    )
    return values, summary


def compute_neighboring_overlaps(intervals: list[tuple[int, int]]) -> list[int]:
    return neighboring_overlaps(sorted(intervals))
