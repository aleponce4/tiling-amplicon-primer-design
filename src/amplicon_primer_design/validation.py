from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np

from .config import DesignConfig
from .coverage import CoverageSummary, compute_coverage
from .primer_design import PrimerPairDesign
from .specificity import PrimerSpecificityResult, scan_design_specificity


@dataclass(frozen=True, slots=True)
class FinalValidationResult:
    designs: list[PrimerPairDesign]
    specificity_results: list[PrimerSpecificityResult]
    coverage_values: np.ndarray
    coverage_summary: CoverageSummary
    global_failures: list[str]

    @property
    def is_pass(self) -> bool:
        return not self.global_failures and all(design.is_success for design in self.designs)


def _append_note(notes: str, addition: str) -> str:
    return f"{notes};{addition}" if notes else addition


def _design_with_status(design: PrimerPairDesign, status: str, notes: str) -> PrimerPairDesign:
    return replace(design, status=status, notes=notes)


def _terminal_product_range(design: PrimerPairDesign, config: DesignConfig, target_length: int) -> tuple[int, int]:
    terminal = design.window.is_first or design.window.is_last or design.amplicon_start == 0 or design.amplicon_end == target_length
    if terminal and (
        "end_amplicon_shortened" in design.constraint_relaxation_used or design.source.startswith("guide_")
    ):
        return config.end_min_amplicon_size, min(target_length, config.end_max_amplicon_size)
    if target_length < config.min_amplicon_size:
        return target_length, target_length
    return config.min_amplicon_size, min(target_length, config.max_amplicon_size)


def _three_prime_skip_bases(design: PrimerPairDesign, target_length: int) -> int:
    if design.window.is_last and design.amplicon_end < target_length:
        return target_length - design.amplicon_end
    return 0


def _allowed_3prime_terminal_skip(design: PrimerPairDesign, config: DesignConfig, target_length: int) -> int:
    skip_bases = _three_prime_skip_bases(design, target_length)
    if (
        skip_bases > 0
        and config.allow_3prime_terminal_skip
        and (
            "three_prime_terminal_shifted" in design.constraint_relaxation_used
            or design.source.startswith("guide_")
        )
        and skip_bases <= config.max_3prime_terminal_skip
    ):
        return skip_bases
    return 0


def _gc_clamp_required_failure(sequence: str, config: DesignConfig) -> bool:
    if not config.require_gc_clamp:
        return False
    tail = sequence[-config.gc_clamp_last_n_bases :]
    gc_count = sum(1 for base in tail.upper() if base in {"G", "C"})
    return gc_count < config.gc_clamp_min_gc or gc_count > config.gc_clamp_max_gc


def _pair_final_reasons(
    design: PrimerPairDesign,
    *,
    config: DesignConfig,
    target_length: int,
    duplicate_sequences: set[str],
    specificity_by_name: dict[str, PrimerSpecificityResult],
) -> list[str]:
    if design.forward is None or design.reverse is None:
        return ["missing_primer"]

    reasons: list[str] = []
    skip_bases = _three_prime_skip_bases(design, target_length)
    if skip_bases and not _allowed_3prime_terminal_skip(design, config, target_length):
        reasons.append("three_prime_terminal_skip_not_allowed_or_too_large")
    product_low, product_high = _terminal_product_range(design, config, target_length)
    if not (product_low <= design.amplicon_length <= product_high):
        reasons.append(f"amplicon_size_outside_final_range_{product_low}_{product_high}")
    for label, primer in (("forward", design.forward), ("reverse", design.reverse)):
        if not (config.relaxed_min_primer_length <= primer.length <= config.relaxed_max_primer_length):
            reasons.append(f"{label}_length_outside_relaxed_range")
        if not (config.min_primer_tm - 2.0 <= primer.tm <= config.max_primer_tm + 2.0):
            reasons.append(f"{label}_tm_outside_final_range")
        if not (config.min_primer_gc <= primer.gc <= config.max_primer_gc):
            reasons.append(f"{label}_gc_outside_range")
        if primer.rejection_reason:
            reasons.append(f"{label}_{primer.rejection_reason}")
        if primer.hairpin_tm > config.max_hairpin_th:
            reasons.append(f"{label}_hairpin_tm_too_high")
        if primer.self_any_tm > config.max_self_any_th:
            reasons.append(f"{label}_self_any_tm_too_high")
        if primer.self_end_tm > config.max_self_end_th:
            reasons.append(f"{label}_self_end_tm_too_high")
        if primer.end_stability > config.max_end_stability:
            reasons.append(f"{label}_end_stability_too_high")
        if _gc_clamp_required_failure(primer.sequence, config):
            reasons.append(f"{label}_gc_clamp_required_not_met")
        if not config.allow_duplicate_primers and primer.sequence in duplicate_sequences:
            reasons.append(f"{label}_duplicate_primer_sequence_not_allowed")
        specificity = specificity_by_name.get(primer.name)
        if specificity is not None and not specificity.is_pass:
            reasons.append(f"{label}_target_specificity_failed")

    if design.tm_difference > config.relaxed_max_tm_difference:
        reasons.append("tm_difference_above_relaxed_max")
    if design.pair_compl_any_tm > config.max_pair_compl_any_th:
        reasons.append("pair_compl_any_tm_too_high")
    if design.pair_compl_end_tm > config.max_pair_compl_end_th:
        reasons.append("pair_compl_end_tm_too_high")
    return reasons


def validate_final_designs(
    designs: list[PrimerPairDesign],
    *,
    target_sequence: str,
    config: DesignConfig,
) -> FinalValidationResult:
    target_length = len(target_sequence)
    specificity_results = scan_design_specificity(designs, target_sequence=target_sequence, config=config)
    specificity_by_name = {row.primer_name: row for row in specificity_results}

    sequence_counts: dict[str, int] = {}
    for design in designs:
        if not design.is_success:
            continue
        for primer in (design.forward, design.reverse):
            if primer is not None:
                sequence_counts[primer.sequence] = sequence_counts.get(primer.sequence, 0) + 1
    duplicate_sequences = {sequence for sequence, count in sequence_counts.items() if count > 1}

    updated: list[PrimerPairDesign] = []
    for design in designs:
        if not design.is_success:
            updated.append(design)
            continue
        reasons = _pair_final_reasons(
            design,
            config=config,
            target_length=target_length,
            duplicate_sequences=duplicate_sequences,
            specificity_by_name=specificity_by_name,
        )
        if reasons:
            updated.append(_design_with_status(design, "fail", _append_note(design.notes, "final_validation_failed:" + ",".join(reasons))))
        else:
            updated.append(_design_with_status(design, "pass", _append_note(design.notes, "final_validation_passed")))

    intervals = [design.interval for design in updated if design.is_success]
    coverage_values, summary = compute_coverage(
        target_length,
        intervals,
        target_amplicon_size=int(config.target_amplicon_size),
    )
    global_failures: list[str] = []
    allowed_3prime_skips = [
        _allowed_3prime_terminal_skip(design, config, target_length)
        for design in updated
        if design.is_success
    ]
    allowed_tail_bases = max(allowed_3prime_skips, default=0)
    terminal_shifted_amplicons = sum(1 for skip in allowed_3prime_skips if skip > 0)
    effective_values = coverage_values[: target_length - allowed_tail_bases] if allowed_tail_bases else coverage_values
    effective_min = int(effective_values.min()) if len(effective_values) else 0
    effective_uncovered = int((effective_values == 0).sum()) if len(effective_values) else 0
    summary = replace(
        summary,
        allowed_3prime_terminal_skip_bases=allowed_tail_bases,
        effective_min_coverage=effective_min,
        effective_number_uncovered_bases=effective_uncovered,
    )

    if effective_min < config.min_coverage:
        global_failures.append(f"minimum_coverage_not_met:{effective_min}_lt_{config.min_coverage}")
    first_base_amplicons = sum(1 for design in updated if design.is_success and design.amplicon_start == 0)
    last_base_amplicons = sum(1 for design in updated if design.is_success and design.amplicon_end == target_length)
    allowed_last_amplicons = last_base_amplicons + terminal_shifted_amplicons
    if first_base_amplicons < config.min_coverage:
        global_failures.append(f"first_base_coverage_not_met:{first_base_amplicons}_lt_{config.min_coverage}")
    if allowed_last_amplicons < config.min_coverage:
        global_failures.append(f"last_base_coverage_not_met:{allowed_last_amplicons}_lt_{config.min_coverage}")
    if any(not row.is_pass for row in specificity_results):
        global_failures.append("target_specificity_failures_present")

    return FinalValidationResult(
        designs=updated,
        specificity_results=specificity_results,
        coverage_values=coverage_values,
        coverage_summary=summary,
        global_failures=global_failures,
    )
