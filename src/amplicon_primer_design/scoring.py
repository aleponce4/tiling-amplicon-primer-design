from __future__ import annotations

from typing import Any

from .config import DesignConfig
from .primer_qc import has_ambiguous_bases, max_homopolymer_run


def distance_to_range(value: float, low: float, high: float) -> float:
    if value < low:
        return low - value
    if value > high:
        return value - high
    return 0.0


def _gc_clamp_penalty(sequence: str, config: DesignConfig) -> float:
    if not config.prefer_gc_clamp:
        return 0.0
    tail = sequence[-config.gc_clamp_last_n_bases :]
    gc_count = sum(1 for base in tail.upper() if base in {"G", "C"})
    penalty = 0.0
    if gc_count < config.gc_clamp_min_gc:
        penalty += (config.gc_clamp_min_gc - gc_count) * 2.0
    if gc_count > config.gc_clamp_max_gc:
        penalty += (gc_count - config.gc_clamp_max_gc) * 2.0
    return penalty if not config.require_gc_clamp else penalty * 10.0


def primer_individual_score(primer: Any, config: DesignConfig) -> float:
    optimal_tm_midpoint = (config.optimal_tm_low + config.optimal_tm_high) / 2
    score = 0.0
    score += abs(primer.tm - optimal_tm_midpoint) * 2.0
    score += distance_to_range(primer.gc, config.optimal_gc_low, config.optimal_gc_high) * 0.25
    score += _gc_clamp_penalty(primer.sequence, config)
    score += max(0.0, primer.hairpin_tm - config.max_hairpin_th) * 5.0
    score += max(0.0, primer.self_any_tm - config.max_self_any_th) * 5.0
    score += max(0.0, primer.self_end_tm - config.max_self_end_th) * 10.0
    score += max(0.0, primer.end_stability - config.max_end_stability) * 5.0
    score += max(0, max_homopolymer_run(primer.sequence) - config.max_homopolymer_length) * 20.0
    if has_ambiguous_bases(primer.sequence):
        score += 500.0
    return score


def score_primer_pair(
    pair: Any,
    config: DesignConfig,
    *,
    used_sequences: set[str] | None = None,
    coverage_penalty: float = 0.0,
) -> float:
    """Composite score where lower is better."""
    used_sequences = used_sequences or set()
    target_size = pair.window.target_size or config.target_amplicon_size
    optimal_tm_midpoint = (config.optimal_tm_low + config.optimal_tm_high) / 2

    score = 0.0
    score += abs(pair.amplicon_length - target_size) * 0.25
    if pair.window.is_last and pair.amplicon_end < pair.window.end:
        score += (pair.window.end - pair.amplicon_end) * 5.0
    score += abs(pair.forward.tm - optimal_tm_midpoint) * 2.0
    score += abs(pair.reverse.tm - optimal_tm_midpoint) * 2.0
    score += pair.tm_difference * 4.0
    score += distance_to_range(pair.forward.gc, config.optimal_gc_low, config.optimal_gc_high) * 0.25
    score += distance_to_range(pair.reverse.gc, config.optimal_gc_low, config.optimal_gc_high) * 0.25
    score += _gc_clamp_penalty(pair.forward.sequence, config)
    score += _gc_clamp_penalty(pair.reverse.sequence, config)
    score += max(0.0, pair.forward.hairpin_tm - config.max_hairpin_th) * 5.0
    score += max(0.0, pair.reverse.hairpin_tm - config.max_hairpin_th) * 5.0
    score += max(0.0, pair.forward.self_any_tm - config.max_self_any_th) * 5.0
    score += max(0.0, pair.reverse.self_any_tm - config.max_self_any_th) * 5.0
    score += max(0.0, pair.forward.self_end_tm - config.max_self_end_th) * 10.0
    score += max(0.0, pair.reverse.self_end_tm - config.max_self_end_th) * 10.0
    score += max(0.0, pair.forward.end_stability - config.max_end_stability) * 5.0
    score += max(0.0, pair.reverse.end_stability - config.max_end_stability) * 5.0
    score += max(0.0, pair.pair_compl_any_tm - config.max_pair_compl_any_th) * 5.0
    score += max(0.0, pair.pair_compl_end_tm - config.max_pair_compl_end_th) * 10.0
    score += max(0, pair.forward.homopolymer_run - config.max_homopolymer_length) * 20.0
    score += max(0, pair.reverse.homopolymer_run - config.max_homopolymer_length) * 20.0
    if has_ambiguous_bases(pair.forward.sequence):
        score += 500.0
    if has_ambiguous_bases(pair.reverse.sequence):
        score += 500.0
    if (
        pair.forward.sequence in used_sequences
        and pair.forward.start != 0
        and not config.allow_duplicate_primers
    ):
        score += 100.0
    if (
        pair.reverse.sequence in used_sequences
        and not pair.window.is_last
        and not config.allow_duplicate_primers
    ):
        score += 100.0
    score += coverage_penalty
    return score
