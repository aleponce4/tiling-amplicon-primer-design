from __future__ import annotations

import logging
import math
from dataclasses import dataclass, replace
from typing import Any

from .config import DesignConfig
from .guide import GuidePrimer, ResolvedGuideAmplicon, guide_match_summary
from .primer_qc import (
    Primer3NotAvailableError,
    calc_end_stability_tm,
    calc_hairpin_tm,
    calc_heterodimer_tm,
    calc_homodimer_tm,
    calc_three_prime_end_stability,
    calc_tm,
    gc_percent,
    load_primer3_bindings,
    max_homopolymer_run,
    primer_sequence_rejection_reason,
    reverse_complement,
)
from .scoring import distance_to_range, primer_individual_score, score_primer_pair
from .specificity import specificity_failure_reasons
from .windows import AmpliconWindow


@dataclass(frozen=True, slots=True)
class PrimerCandidate:
    name: str
    sequence: str
    direction: str
    start: int
    end: int
    length: int
    tm: float
    gc: float
    hairpin_tm: float
    homodimer_tm: float
    homopolymer_run: int
    self_any_tm: float = 0.0
    self_end_tm: float = 0.0
    end_stability: float = 0.0
    rejection_reason: str | None = None


@dataclass(frozen=True, slots=True)
class PrimerPairDesign:
    amplicon_id: str
    window: AmpliconWindow
    forward: PrimerCandidate | None
    reverse: PrimerCandidate | None
    amplicon_start: int
    amplicon_end: int
    amplicon_length: int
    pair_heterodimer_tm: float
    tm_difference: float
    score: float
    constraint_relaxation_used: str
    status: str
    notes: str
    source: str = "primer3"
    pair_compl_any_tm: float = 0.0
    pair_compl_end_tm: float = 0.0

    @property
    def is_success(self) -> bool:
        return self.status == "pass" and self.forward is not None and self.reverse is not None

    @property
    def interval(self) -> tuple[int, int]:
        return self.amplicon_start, self.amplicon_end


@dataclass(frozen=True, slots=True)
class _RelaxationStage:
    name: str
    search_pad: int
    tm_delta: float = 0.0
    gc_delta: float = 0.0
    tm_diff_delta: float = 0.0
    amp_delta: int = 0
    use_relaxed_lengths: bool = False
    allow_short_end_amplicon: bool = False
    allow_3prime_terminal_skip: bool = False


def primer_length_order(preferred: int, min_length: int, max_length: int) -> list[int]:
    order: list[int] = []
    max_delta = max(abs(preferred - min_length), abs(max_length - preferred))
    for delta in range(max_delta + 1):
        if delta == 0:
            if min_length <= preferred <= max_length:
                order.append(preferred)
            continue
        lower = preferred - delta
        upper = preferred + delta
        if min_length <= lower <= max_length:
            order.append(lower)
        if min_length <= upper <= max_length:
            order.append(upper)
    return order


def _relaxation_stages(config: DesignConfig) -> list[_RelaxationStage]:
    flank = config.primer_search_flank
    tm_diff_delta = max(0.0, config.relaxed_max_tm_difference - config.max_tm_difference)
    return [
        _RelaxationStage("strict", search_pad=0),
        _RelaxationStage("region_expanded", search_pad=flank),
        _RelaxationStage("primer_length_relaxed", search_pad=flank, use_relaxed_lengths=True),
        _RelaxationStage("tm_widened", search_pad=flank, tm_delta=2.0, use_relaxed_lengths=True),
        _RelaxationStage(
            "tm_difference_widened",
            search_pad=flank,
            tm_delta=2.0,
            tm_diff_delta=tm_diff_delta,
            use_relaxed_lengths=True,
        ),
        _RelaxationStage(
            "end_amplicon_shortened",
            search_pad=flank,
            tm_delta=2.0,
            tm_diff_delta=tm_diff_delta,
            use_relaxed_lengths=True,
            allow_short_end_amplicon=True,
        ),
        _RelaxationStage(
            "three_prime_terminal_shifted",
            search_pad=flank,
            tm_delta=2.0,
            tm_diff_delta=tm_diff_delta,
            use_relaxed_lengths=True,
            allow_short_end_amplicon=True,
            allow_3prime_terminal_skip=True,
        ),
    ]


def _stage_label(stage: _RelaxationStage, primer_length: int) -> str:
    return f"{stage.name};primer_length={primer_length}"


def _three_prime_skip_bases(pair: PrimerPairDesign, target_length: int) -> int:
    if pair.window.is_last and pair.amplicon_end < target_length:
        return target_length - pair.amplicon_end
    return 0


def _allowed_3prime_skip(skip_bases: int, config: DesignConfig, stage: _RelaxationStage) -> bool:
    return (
        skip_bases > 0
        and config.allow_3prime_terminal_skip
        and stage.allow_3prime_terminal_skip
        and skip_bases <= config.max_3prime_terminal_skip
    )


def _length_order_for_stage(config: DesignConfig, stage: _RelaxationStage) -> list[int]:
    min_length = config.relaxed_min_primer_length if stage.use_relaxed_lengths else config.min_primer_length
    max_length = config.relaxed_max_primer_length if stage.use_relaxed_lengths else config.max_primer_length
    return primer_length_order(config.preferred_primer_length, min_length, max_length)


def _expanded_region(window: AmpliconWindow, target_length: int, stage: _RelaxationStage) -> tuple[int, int]:
    start = max(0, window.start - stage.search_pad)
    end = min(target_length, window.end + stage.search_pad)
    if window.is_first:
        start = 0
    if window.is_last:
        end = target_length
    return start, end


def _product_range(
    config: DesignConfig,
    target_length: int,
    stage: _RelaxationStage,
    window: AmpliconWindow | None = None,
) -> tuple[int, int]:
    is_terminal = bool(window and (window.is_first or window.is_last))
    min_amplicon = config.end_min_amplicon_size if stage.allow_short_end_amplicon and is_terminal else config.min_amplicon_size
    max_amplicon = config.end_max_amplicon_size if stage.allow_short_end_amplicon and is_terminal else config.max_amplicon_size
    high = min(target_length, max_amplicon + stage.amp_delta)
    if target_length < min_amplicon:
        low = target_length
    else:
        low = max(1, min_amplicon - stage.amp_delta)
    low = min(low, high)
    return low, high


def _tm_bounds(config: DesignConfig, stage: _RelaxationStage) -> tuple[float, float]:
    return config.min_primer_tm - stage.tm_delta, config.max_primer_tm + stage.tm_delta


def _gc_bounds(config: DesignConfig, stage: _RelaxationStage) -> tuple[float, float]:
    return max(0.0, config.min_primer_gc - stage.gc_delta), min(100.0, config.max_primer_gc + stage.gc_delta)


def _safe_thermo(sequence: str, fn: Any, **kwargs: float) -> float:
    try:
        return float(fn(sequence, **kwargs))
    except Primer3NotAvailableError:
        raise
    except Exception:
        return math.inf


def _make_primer(
    *,
    name: str,
    sequence: str,
    direction: str,
    start: int,
    end: int,
    config: DesignConfig,
    provided_tm: float | None = None,
    provided_gc: float | None = None,
    provided_hairpin_tm: float | None = None,
    provided_self_any_tm: float | None = None,
    provided_self_end_tm: float | None = None,
    provided_end_stability: float | None = None,
) -> PrimerCandidate:
    sequence = sequence.upper()
    thermo_kwargs = config.thermo_kwargs()
    rejection = primer_sequence_rejection_reason(
        sequence,
        allow_ambiguous=config.allow_ambiguous_primers,
        max_homopolymer=config.max_homopolymer_length,
    )
    tm = float(provided_tm) if provided_tm is not None else _safe_thermo(sequence, calc_tm, **thermo_kwargs)
    gc = float(provided_gc) if provided_gc is not None else gc_percent(sequence)
    hairpin_tm = (
        float(provided_hairpin_tm)
        if provided_hairpin_tm is not None
        else _safe_thermo(sequence, calc_hairpin_tm, **thermo_kwargs)
    )
    homodimer_tm = _safe_thermo(sequence, calc_homodimer_tm, **thermo_kwargs)
    self_any_tm = float(provided_self_any_tm) if provided_self_any_tm is not None else homodimer_tm
    self_end_tm = (
        float(provided_self_end_tm)
        if provided_self_end_tm is not None
        else _safe_thermo_pair(sequence, sequence, config=config, end_only=True)
    )
    end_stability = (
        float(provided_end_stability)
        if provided_end_stability is not None
        else _safe_thermo(sequence, calc_three_prime_end_stability, **thermo_kwargs)
    )
    return PrimerCandidate(
        name=name,
        sequence=sequence,
        direction=direction,
        start=start,
        end=end,
        length=len(sequence),
        tm=tm,
        gc=gc,
        hairpin_tm=hairpin_tm,
        homodimer_tm=homodimer_tm,
        self_any_tm=self_any_tm,
        self_end_tm=self_end_tm,
        end_stability=end_stability,
        homopolymer_run=max_homopolymer_run(sequence),
        rejection_reason=rejection,
    )


def _pair_from_primers(
    *,
    window: AmpliconWindow,
    forward: PrimerCandidate,
    reverse: PrimerCandidate,
    config: DesignConfig,
    stage: _RelaxationStage,
    primer_length: int,
    status: str,
    notes: str,
    source: str,
    used_sequences: set[str],
) -> PrimerPairDesign:
    heterodimer_tm = _safe_thermo_pair(forward.sequence, reverse.sequence, config=config)
    pair_end_tm = max(
        _safe_thermo_pair(forward.sequence, reverse.sequence, config=config, end_only=True),
        _safe_thermo_pair(reverse.sequence, forward.sequence, config=config, end_only=True),
    )
    pair = PrimerPairDesign(
        amplicon_id=window.amplicon_id,
        window=window,
        forward=forward,
        reverse=reverse,
        amplicon_start=forward.start,
        amplicon_end=reverse.end,
        amplicon_length=reverse.end - forward.start,
        pair_heterodimer_tm=heterodimer_tm,
        pair_compl_any_tm=heterodimer_tm,
        pair_compl_end_tm=pair_end_tm,
        tm_difference=abs(forward.tm - reverse.tm),
        score=0.0,
        constraint_relaxation_used=_stage_label(stage, primer_length),
        status=status,
        notes=notes,
        source=source,
    )
    pair = _with_3prime_skip_note(pair, window.end)
    score = score_primer_pair(pair, config, used_sequences=used_sequences)
    return replace(pair, score=score)


def _safe_thermo_pair(
    sequence_a: str,
    sequence_b: str,
    *,
    config: DesignConfig | None = None,
    end_only: bool = False,
) -> float:
    try:
        kwargs = config.thermo_kwargs() if config is not None else {}
        if end_only:
            return float(calc_end_stability_tm(sequence_a, sequence_b, **kwargs))
        return float(calc_heterodimer_tm(sequence_a, sequence_b, **kwargs))
    except Primer3NotAvailableError:
        raise
    except Exception:
        return math.inf


def _validation_reasons(
    pair: PrimerPairDesign,
    *,
    config: DesignConfig,
    target_length: int,
    stage: _RelaxationStage,
    target_sequence: str | None = None,
) -> list[str]:
    reasons: list[str] = []
    if pair.forward is None or pair.reverse is None:
        return ["missing_primer"]
    if pair.window.is_first and pair.amplicon_start != 0:
        reasons.append("does_not_cover_5prime_end")
    skip_bases = _three_prime_skip_bases(pair, target_length)
    if pair.window.is_last and pair.amplicon_end != target_length and not _allowed_3prime_skip(skip_bases, config, stage):
        reasons.append("does_not_cover_3prime_end")
    product_low, product_high = _product_range(config, target_length, stage, pair.window)
    if not (product_low <= pair.amplicon_length <= product_high):
        reasons.append(f"amplicon_size_outside_range_{product_low}_{product_high}")
    tm_low, tm_high = _tm_bounds(config, stage)
    if not (tm_low <= pair.forward.tm <= tm_high):
        reasons.append("forward_tm_out_of_range")
    if not (tm_low <= pair.reverse.tm <= tm_high):
        reasons.append("reverse_tm_out_of_range")
    gc_low, gc_high = _gc_bounds(config, stage)
    if not (gc_low <= pair.forward.gc <= gc_high):
        reasons.append("forward_gc_out_of_range")
    if not (gc_low <= pair.reverse.gc <= gc_high):
        reasons.append("reverse_gc_out_of_range")
    if pair.tm_difference > config.max_tm_difference + stage.tm_diff_delta:
        reasons.append("tm_difference_too_high")
    if pair.forward.rejection_reason:
        reasons.append(f"forward_{pair.forward.rejection_reason}")
    if pair.reverse.rejection_reason:
        reasons.append(f"reverse_{pair.reverse.rejection_reason}")
    if pair.forward.hairpin_tm > config.max_hairpin_th:
        reasons.append("forward_hairpin_tm_too_high")
    if pair.reverse.hairpin_tm > config.max_hairpin_th:
        reasons.append("reverse_hairpin_tm_too_high")
    if pair.forward.self_any_tm > config.max_self_any_th:
        reasons.append("forward_self_any_tm_too_high")
    if pair.reverse.self_any_tm > config.max_self_any_th:
        reasons.append("reverse_self_any_tm_too_high")
    if pair.forward.self_end_tm > config.max_self_end_th:
        reasons.append("forward_self_end_tm_too_high")
    if pair.reverse.self_end_tm > config.max_self_end_th:
        reasons.append("reverse_self_end_tm_too_high")
    if pair.forward.end_stability > config.max_end_stability:
        reasons.append("forward_end_stability_too_high")
    if pair.reverse.end_stability > config.max_end_stability:
        reasons.append("reverse_end_stability_too_high")
    if pair.pair_compl_any_tm > config.max_pair_compl_any_th:
        reasons.append("pair_compl_any_tm_too_high")
    if pair.pair_compl_end_tm > config.max_pair_compl_end_th:
        reasons.append("pair_compl_end_tm_too_high")
    if config.require_gc_clamp:
        for label, primer in (("forward", pair.forward), ("reverse", pair.reverse)):
            tail = primer.sequence[-config.gc_clamp_last_n_bases :]
            gc_count = sum(1 for base in tail.upper() if base in {"G", "C"})
            if gc_count < config.gc_clamp_min_gc or gc_count > config.gc_clamp_max_gc:
                reasons.append(f"{label}_gc_clamp_required_not_met")
    if target_sequence is not None:
        reasons.extend(
            specificity_failure_reasons(
                pair.forward,
                amplicon_id=pair.amplicon_id,
                target_sequence=target_sequence,
                config=config,
                prefix="forward",
            )
        )
        reasons.extend(
            specificity_failure_reasons(
                pair.reverse,
                amplicon_id=pair.amplicon_id,
                target_sequence=target_sequence,
                config=config,
                prefix="reverse",
            )
        )
    return reasons


def _with_status(pair: PrimerPairDesign, status: str, notes: str) -> PrimerPairDesign:
    return replace(pair, status=status, notes=notes)


def _with_3prime_skip_note(pair: PrimerPairDesign, target_length: int) -> PrimerPairDesign:
    skip_bases = _three_prime_skip_bases(pair, target_length)
    if not skip_bases:
        return pair
    addition = f"three_prime_terminal_skip_bases={skip_bases}"
    notes = f"{pair.notes};{addition}" if pair.notes else addition
    return replace(pair, notes=notes)


def _renamed_primer(primer: PrimerCandidate, name: str) -> PrimerCandidate:
    return replace(primer, name=name)


def _replace_primer_in_pair(
    design: PrimerPairDesign,
    *,
    forward: PrimerCandidate | None = None,
    reverse: PrimerCandidate | None = None,
    config: DesignConfig,
    note: str,
) -> PrimerPairDesign:
    new_forward = forward or design.forward
    new_reverse = reverse or design.reverse
    if new_forward is None or new_reverse is None:
        return design
    heterodimer_tm = _safe_thermo_pair(new_forward.sequence, new_reverse.sequence, config=config)
    pair_end_tm = max(
        _safe_thermo_pair(new_forward.sequence, new_reverse.sequence, config=config, end_only=True),
        _safe_thermo_pair(new_reverse.sequence, new_forward.sequence, config=config, end_only=True),
    )
    updated = PrimerPairDesign(
        amplicon_id=design.amplicon_id,
        window=design.window,
        forward=new_forward,
        reverse=new_reverse,
        amplicon_start=new_forward.start,
        amplicon_end=new_reverse.end,
        amplicon_length=new_reverse.end - new_forward.start,
        pair_heterodimer_tm=heterodimer_tm,
        pair_compl_any_tm=heterodimer_tm,
        pair_compl_end_tm=pair_end_tm,
        tm_difference=abs(new_forward.tm - new_reverse.tm),
        score=0.0,
        constraint_relaxation_used=design.constraint_relaxation_used,
        status=design.status,
        notes=f"{design.notes};{note}" if design.notes else note,
        source=design.source,
    )
    return replace(updated, score=score_primer_pair(updated, config))


def _shared_primer_cost(
    candidate: PrimerCandidate,
    group: list[PrimerPairDesign],
    *,
    side: str,
    config: DesignConfig,
) -> float:
    cost = 0.0
    for design in group:
        if side == "forward":
            other = design.reverse
        else:
            other = design.forward
        if other is None:
            cost += 10_000.0
            continue
        tm_diff = abs(candidate.tm - other.tm)
        heterodimer_tm = _safe_thermo_pair(candidate.sequence, other.sequence, config=config)
        end_tm = max(
            _safe_thermo_pair(candidate.sequence, other.sequence, config=config, end_only=True),
            _safe_thermo_pair(other.sequence, candidate.sequence, config=config, end_only=True),
        )
        cost += tm_diff
        cost += max(0.0, tm_diff - config.max_tm_difference) * 10.0
        cost += max(0.0, heterodimer_tm - config.max_pair_compl_any_th) * 5.0
        cost += max(0.0, end_tm - config.max_pair_compl_end_th) * 10.0
        cost += max(0.0, candidate.hairpin_tm - config.max_hairpin_th) * 5.0
        cost += max(0.0, candidate.self_any_tm - config.max_self_any_th) * 5.0
        cost += max(0.0, candidate.self_end_tm - config.max_self_end_th) * 10.0
        if candidate.rejection_reason:
            cost += 10_000.0
    return cost


def _choose_shared_terminal_primer(
    candidates: list[PrimerCandidate],
    group: list[PrimerPairDesign],
    *,
    side: str,
    config: DesignConfig,
) -> PrimerCandidate | None:
    unique: dict[tuple[str, int, int], PrimerCandidate] = {}
    for primer in candidates:
        unique[(primer.sequence, primer.start, primer.end)] = primer
    if not unique:
        return None
    return min(
        unique.values(),
        key=lambda primer: _shared_primer_cost(primer, group, side=side, config=config),
    )


def apply_terminal_primer_reuse(
    designs: list[PrimerPairDesign],
    *,
    config: DesignConfig,
    target_length: int,
    logger: logging.Logger | None = None,
) -> list[PrimerPairDesign]:
    """Reuse terminal primers across redundant end-covering amplicons."""
    logger = logger or logging.getLogger(__name__)
    updated = list(designs)

    five_prime_group = [
        design for design in updated if design.is_success and design.amplicon_start == 0 and design.forward is not None
    ]
    if len(five_prime_group) > 1:
        shared = _choose_shared_terminal_primer(
            [design.forward for design in five_prime_group if design.forward is not None],
            five_prime_group,
            side="forward",
            config=config,
        )
        if shared is not None:
            logger.info(
                "Reusing 5-prime terminal forward primer across %s amplicons: %s",
                len(five_prime_group),
                shared.sequence,
            )
            for i, design in enumerate(updated):
                if design in five_prime_group and design.forward is not None:
                    updated[i] = _replace_primer_in_pair(
                        design,
                        forward=_renamed_primer(shared, design.forward.name),
                        config=config,
                        note=f"shared_5prime_forward_primer={shared.sequence}",
                    )

    three_prime_group = [
        design
        for design in updated
        if design.is_success and design.amplicon_end == target_length and design.reverse is not None
    ]
    if len(three_prime_group) > 1:
        shared = _choose_shared_terminal_primer(
            [design.reverse for design in three_prime_group if design.reverse is not None],
            three_prime_group,
            side="reverse",
            config=config,
        )
        if shared is not None:
            logger.info(
                "Reusing 3-prime terminal reverse primer across %s amplicons: %s",
                len(three_prime_group),
                shared.sequence,
            )
            for i, design in enumerate(updated):
                if design in three_prime_group and design.reverse is not None:
                    updated[i] = _replace_primer_in_pair(
                        design,
                        reverse=_renamed_primer(shared, design.reverse.name),
                        config=config,
                        note=f"shared_3prime_reverse_primer={shared.sequence}",
                    )

    return updated


def _primer3_design_candidates(
    target_sequence: str,
    window: AmpliconWindow,
    config: DesignConfig,
    stage: _RelaxationStage,
    primer_length: int,
    logger: logging.Logger,
    used_sequences: set[str],
) -> tuple[list[PrimerPairDesign], str]:
    if window.is_last and stage.allow_3prime_terminal_skip:
        return [], ""
    # A missing primer3-py is fatal: without it every window would silently fall back to the
    # slow manual search and produce nothing, so let Primer3NotAvailableError propagate.
    bindings = load_primer3_bindings()

    target_length = len(target_sequence)
    region_start, region_end = _expanded_region(window, target_length, stage)
    product_low, product_high = _product_range(config, target_length, stage, window)
    tm_low, tm_high = _tm_bounds(config, stage)
    gc_low, gc_high = _gc_bounds(config, stage)
    seq_args: dict[str, Any] = {
        "SEQUENCE_ID": window.amplicon_id,
        "SEQUENCE_TEMPLATE": target_sequence,
        "SEQUENCE_INCLUDED_REGION": [region_start, region_end - region_start],
    }
    if window.is_first:
        seq_args["SEQUENCE_FORCE_LEFT_START"] = 0
    if window.is_last:
        seq_args["SEQUENCE_FORCE_RIGHT_START"] = target_length - 1

    global_args = build_primer3_global_args(
        config=config,
        primer_length=primer_length,
        tm_low=tm_low,
        tm_high=tm_high,
        gc_low=gc_low,
        gc_high=gc_high,
        product_low=product_low,
        product_high=product_high,
        target_product_size=int(window.target_size or config.target_amplicon_size),
        tm_diff_delta=stage.tm_diff_delta,
    )
    try:
        result = bindings.design_primers(seq_args, global_args)
    except Exception as exc:
        logger.debug("%s primer3 failed at %s: %s", window.amplicon_id, _stage_label(stage, primer_length), exc)
        return [], f"primer3_exception:{exc}"

    returned = int(result.get("PRIMER_PAIR_NUM_RETURNED", 0) or 0)
    candidates: list[PrimerPairDesign] = []
    for i in range(returned):
        left_key = f"PRIMER_LEFT_{i}"
        right_key = f"PRIMER_RIGHT_{i}"
        if left_key not in result or right_key not in result:
            continue
        left_start, left_len = [int(value) for value in result[left_key]]
        right_pos, right_len = [int(value) for value in result[right_key]]
        right_start = right_pos - right_len + 1
        right_end = right_pos + 1
        forward = _make_primer(
            name=f"{window.amplicon_id}_F",
            sequence=str(result.get(f"PRIMER_LEFT_{i}_SEQUENCE", target_sequence[left_start : left_start + left_len])),
            direction="F",
            start=left_start,
            end=left_start + left_len,
            config=config,
            provided_tm=result.get(f"PRIMER_LEFT_{i}_TM"),
            provided_gc=result.get(f"PRIMER_LEFT_{i}_GC_PERCENT"),
            provided_hairpin_tm=result.get(f"PRIMER_LEFT_{i}_HAIRPIN_TH"),
            provided_self_any_tm=result.get(f"PRIMER_LEFT_{i}_SELF_ANY_TH"),
            provided_self_end_tm=result.get(f"PRIMER_LEFT_{i}_SELF_END_TH"),
            provided_end_stability=result.get(f"PRIMER_LEFT_{i}_END_STABILITY"),
        )
        reverse = _make_primer(
            name=f"{window.amplicon_id}_R",
            sequence=str(result.get(f"PRIMER_RIGHT_{i}_SEQUENCE", reverse_complement(target_sequence[right_start:right_end]))),
            direction="R",
            start=right_start,
            end=right_end,
            config=config,
            provided_tm=result.get(f"PRIMER_RIGHT_{i}_TM"),
            provided_gc=result.get(f"PRIMER_RIGHT_{i}_GC_PERCENT"),
            provided_hairpin_tm=result.get(f"PRIMER_RIGHT_{i}_HAIRPIN_TH"),
            provided_self_any_tm=result.get(f"PRIMER_RIGHT_{i}_SELF_ANY_TH"),
            provided_self_end_tm=result.get(f"PRIMER_RIGHT_{i}_SELF_END_TH"),
            provided_end_stability=result.get(f"PRIMER_RIGHT_{i}_END_STABILITY"),
        )
        pair = _pair_from_primers(
            window=window,
            forward=forward,
            reverse=reverse,
            config=config,
            stage=stage,
            primer_length=primer_length,
            status="pass",
            notes="primer3_candidate",
            source="primer3",
            used_sequences=used_sequences,
        )
        pair_with_primer3_metrics = replace(
            pair,
            pair_compl_any_tm=float(result.get(f"PRIMER_PAIR_{i}_COMPL_ANY_TH", pair.pair_compl_any_tm) or 0.0),
            pair_compl_end_tm=float(result.get(f"PRIMER_PAIR_{i}_COMPL_END_TH", pair.pair_compl_end_tm) or 0.0),
            score=0.0,
        )
        candidates.append(
            replace(
                pair_with_primer3_metrics,
                score=score_primer_pair(pair_with_primer3_metrics, config, used_sequences=used_sequences),
            )
        )
    explain = "; ".join(
        str(result.get(key, ""))
        for key in ("PRIMER_LEFT_EXPLAIN", "PRIMER_RIGHT_EXPLAIN", "PRIMER_PAIR_EXPLAIN")
        if result.get(key)
    )
    return candidates, explain


def build_primer3_global_args(
    *,
    config: DesignConfig,
    primer_length: int,
    tm_low: float,
    tm_high: float,
    gc_low: float,
    gc_high: float,
    product_low: int,
    product_high: int,
    target_product_size: int,
    tm_diff_delta: float,
) -> dict[str, Any]:
    return {
        "PRIMER_TASK": "generic",
        "PRIMER_PICK_LEFT_PRIMER": 1,
        "PRIMER_PICK_RIGHT_PRIMER": 1,
        "PRIMER_PICK_INTERNAL_OLIGO": 0,
        "PRIMER_NUM_RETURN": config.primer3_num_return,
        "PRIMER_OPT_SIZE": primer_length,
        "PRIMER_MIN_SIZE": primer_length,
        "PRIMER_MAX_SIZE": primer_length,
        "PRIMER_MIN_TM": tm_low,
        "PRIMER_OPT_TM": (config.optimal_tm_low + config.optimal_tm_high) / 2,
        "PRIMER_MAX_TM": tm_high,
        "PRIMER_MIN_GC": gc_low,
        "PRIMER_OPT_GC_PERCENT": (config.optimal_gc_low + config.optimal_gc_high) / 2,
        "PRIMER_MAX_GC": gc_high,
        "PRIMER_MAX_NS_ACCEPTED": 1 if config.allow_ambiguous_primers else 0,
        "PRIMER_MAX_POLY_X": config.max_homopolymer_length,
        "PRIMER_PAIR_MAX_DIFF_TM": config.max_tm_difference + tm_diff_delta,
        "PRIMER_PRODUCT_SIZE_RANGE": [[product_low, product_high]],
        "PRIMER_PRODUCT_OPT_SIZE": target_product_size,
        "PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT": 1,
        "PRIMER_MAX_SELF_ANY_TH": config.max_self_any_th,
        "PRIMER_MAX_SELF_END_TH": config.max_self_end_th,
        "PRIMER_PAIR_MAX_COMPL_ANY_TH": config.max_pair_compl_any_th,
        "PRIMER_PAIR_MAX_COMPL_END_TH": config.max_pair_compl_end_th,
        "PRIMER_MAX_HAIRPIN_TH": config.max_hairpin_th,
        "PRIMER_MAX_END_STABILITY": config.max_end_stability,
        "PRIMER_WT_SELF_END_TH": config.wt_self_end_th,
        "PRIMER_PAIR_WT_COMPL_END_TH": config.pair_wt_compl_end_th,
        "PRIMER_PAIR_WT_PRODUCT_SIZE_LT": config.pair_wt_product_size_lt,
        "PRIMER_PAIR_WT_PRODUCT_SIZE_GT": config.pair_wt_product_size_gt,
        "PRIMER_PAIR_WT_DIFF_TM": config.pair_wt_diff_tm,
        "PRIMER_WT_GC_PERCENT_LT": config.wt_gc_percent_lt,
        "PRIMER_WT_GC_PERCENT_GT": config.wt_gc_percent_gt,
        "PRIMER_WT_TM_LT": config.wt_tm_lt,
        "PRIMER_WT_TM_GT": config.wt_tm_gt,
        "PRIMER_EXPLAIN_FLAG": 1,
        **config.primer3_chemistry_args(),
    }


def _manual_candidate_lists(
    target_sequence: str,
    window: AmpliconWindow,
    config: DesignConfig,
    stage: _RelaxationStage,
    primer_length: int,
) -> tuple[list[PrimerCandidate], list[PrimerCandidate]]:
    target_length = len(target_sequence)
    region_start, region_end = _expanded_region(window, target_length, stage)
    product_low, _product_high = _product_range(config, target_length, stage, window)

    if window.is_first:
        left_starts = [0]
    else:
        left_high = min(region_start + config.primer_search_flank, region_end - product_low)
        left_starts = list(range(region_start, max(region_start, left_high) + 1))
        if window.start not in left_starts and region_start <= window.start <= max(region_start, left_high):
            left_starts.append(window.start)

    if window.is_last:
        if stage.allow_3prime_terminal_skip and config.allow_3prime_terminal_skip:
            min_right_end = max(0, target_length - config.max_3prime_terminal_skip)
            right_ends = list(range(min_right_end, target_length + 1))
        else:
            right_ends = [target_length]
    else:
        right_low = max(region_start + product_low, region_end - config.primer_search_flank)
        right_ends = list(range(min(region_end, right_low), region_end + 1))
        if window.end not in right_ends and min(region_end, right_low) <= window.end <= region_end:
            right_ends.append(window.end)

    forward_candidates: list[PrimerCandidate] = []
    for start in sorted(set(left_starts)):
        end = start + primer_length
        if end > target_length:
            continue
        forward_candidates.append(
            _make_primer(
                name=f"{window.amplicon_id}_F",
                sequence=target_sequence[start:end],
                direction="F",
                start=start,
                end=end,
                config=config,
            )
        )

    reverse_candidates: list[PrimerCandidate] = []
    for end in sorted(set(right_ends)):
        start = end - primer_length
        if start < 0:
            continue
        reverse_candidates.append(
            _make_primer(
                name=f"{window.amplicon_id}_R",
                sequence=reverse_complement(target_sequence[start:end]),
                direction="R",
                start=start,
                end=end,
                config=config,
            )
        )

    tm_low, tm_high = _tm_bounds(config, stage)
    gc_low, gc_high = _gc_bounds(config, stage)

    def primer_ok(primer: PrimerCandidate) -> bool:
        if primer.rejection_reason:
            return False
        if distance_to_range(primer.tm, tm_low, tm_high):
            return False
        if distance_to_range(primer.gc, gc_low, gc_high):
            return False
        if primer.hairpin_tm > config.max_hairpin_th:
            return False
        if primer.self_any_tm > config.max_self_any_th or primer.self_end_tm > config.max_self_end_th:
            return False
        if primer.end_stability > config.max_end_stability:
            return False
        return True

    forward_candidates = [primer for primer in forward_candidates if primer_ok(primer)]
    reverse_candidates = [primer for primer in reverse_candidates if primer_ok(primer)]
    forward_candidates.sort(key=lambda primer: primer_individual_score(primer, config))
    reverse_candidates.sort(key=lambda primer: primer_individual_score(primer, config))
    return forward_candidates[:80], reverse_candidates[:80]


def _manual_design_candidates(
    target_sequence: str,
    window: AmpliconWindow,
    config: DesignConfig,
    stage: _RelaxationStage,
    primer_length: int,
    used_sequences: set[str],
) -> list[PrimerPairDesign]:
    target_length = len(target_sequence)
    product_low, product_high = _product_range(config, target_length, stage, window)
    forward_candidates, reverse_candidates = _manual_candidate_lists(
        target_sequence,
        window,
        config,
        stage,
        primer_length,
    )
    pairs: list[PrimerPairDesign] = []
    for forward in forward_candidates:
        for reverse in reverse_candidates:
            amplicon_length = reverse.end - forward.start
            if amplicon_length < product_low or amplicon_length > product_high:
                continue
            pair = _pair_from_primers(
                window=window,
                forward=forward,
                reverse=reverse,
                config=config,
                stage=stage,
                primer_length=primer_length,
                status="pass",
                notes="bounded_local_scan_candidate",
                source="bounded_local_scan",
                used_sequences=used_sequences,
            )
            pairs.append(pair)
    return pairs


def _guide_radii(config: DesignConfig) -> list[int]:
    radii = {0, config.guide_initial_shift, min(config.guide_max_shift, config.guide_initial_shift * 2), config.guide_max_shift}
    return sorted(radius for radius in radii if 0 <= radius <= config.guide_max_shift)


def _guide_anchor(guide: ResolvedGuideAmplicon, direction: str) -> int:
    return guide.forward_anchor_start if direction == "F" else guide.reverse_anchor_end


def _guide_primer_shift(primer: PrimerCandidate, guide: ResolvedGuideAmplicon) -> int:
    anchor = _guide_anchor(guide, primer.direction)
    current = primer.start if primer.direction == "F" else primer.end
    return abs(current - anchor)


def _guide_pair_shift(pair: PrimerPairDesign, guide: ResolvedGuideAmplicon) -> int:
    if pair.forward is None or pair.reverse is None:
        return 10_000_000
    return _guide_primer_shift(pair.forward, guide) + _guide_primer_shift(pair.reverse, guide)


def _guide_target_length(guide: ResolvedGuideAmplicon) -> int:
    return max(1, guide.reverse_anchor_end - guide.forward_anchor_start)


def _guide_sort_key(pair: PrimerPairDesign, guide: ResolvedGuideAmplicon) -> tuple[int, int, int, float]:
    source_rank = {"guide_exact": 0, "guide_missing_mate_rescue": 1, "guide_rescue": 2}.get(pair.source, 3)
    return (
        source_rank,
        _guide_pair_shift(pair, guide),
        abs(pair.amplicon_length - _guide_target_length(guide)),
        pair.score,
    )


def _guide_stage(config: DesignConfig, radius: int, window: AmpliconWindow) -> _RelaxationStage:
    tm_diff_delta = max(0.0, config.relaxed_max_tm_difference - config.max_tm_difference)
    return _RelaxationStage(
        name=f"guide_radius_{radius}",
        search_pad=radius,
        tm_delta=2.0,
        tm_diff_delta=tm_diff_delta,
        use_relaxed_lengths=True,
        allow_short_end_amplicon=window.is_first or window.is_last,
        allow_3prime_terminal_skip=window.is_last,
    )


def _primer_individual_ok(primer: PrimerCandidate, config: DesignConfig, stage: _RelaxationStage) -> bool:
    tm_low, tm_high = _tm_bounds(config, stage)
    gc_low, gc_high = _gc_bounds(config, stage)
    if primer.rejection_reason:
        return False
    if not (tm_low <= primer.tm <= tm_high):
        return False
    if not (gc_low <= primer.gc <= gc_high):
        return False
    if primer.hairpin_tm > config.max_hairpin_th:
        return False
    if primer.self_any_tm > config.max_self_any_th or primer.self_end_tm > config.max_self_end_th:
        return False
    if primer.end_stability > config.max_end_stability:
        return False
    return True


def _guide_existing_candidate(
    target_sequence: str,
    guide_primer: GuidePrimer | None,
    config: DesignConfig,
) -> PrimerCandidate | None:
    if guide_primer is None or not config.guide_keep_valid_exact:
        return None
    matches = guide_match_summary(
        guide_primer,
        target_sequence=target_sequence,
        seed_length=config.specificity_3prime_seed_length,
    )
    if not matches.is_unique_intended or matches.seed_total_count != 1:
        return None
    start, end = matches.intended_positions[0]
    return _make_primer(
        name=f"Amplicon_{guide_primer.primer_set:03d}_{guide_primer.direction}",
        sequence=guide_primer.sequence,
        direction=guide_primer.direction,
        start=start,
        end=end,
        config=config,
    )


def _guided_primer_candidates(
    target_sequence: str,
    *,
    window: AmpliconWindow,
    guide: ResolvedGuideAmplicon,
    config: DesignConfig,
    stage: _RelaxationStage,
    radius: int,
) -> tuple[list[PrimerCandidate], list[PrimerCandidate]]:
    target_length = len(target_sequence)
    lengths = primer_length_order(
        config.preferred_primer_length,
        config.relaxed_min_primer_length,
        config.relaxed_max_primer_length,
    )
    forward_starts = [0] if window.is_first else range(
        max(0, guide.forward_anchor_start - radius),
        min(target_length, guide.forward_anchor_start + radius + 1),
    )
    if window.is_last and config.allow_3prime_terminal_skip:
        right_low = max(0, target_length - config.max_3prime_terminal_skip)
        terminal_right_ends = range(right_low, target_length + 1)
    elif window.is_last:
        terminal_right_ends = [target_length]
    else:
        terminal_right_ends = []
    right_end_values = set(
        range(
            max(1, guide.reverse_anchor_end - radius),
            min(target_length, guide.reverse_anchor_end + radius) + 1,
        )
    )
    right_end_values.update(terminal_right_ends)

    forward_candidates: dict[tuple[str, int, int], PrimerCandidate] = {}
    reverse_candidates: dict[tuple[str, int, int], PrimerCandidate] = {}

    existing_forward = _guide_existing_candidate(target_sequence, guide.forward, config)
    existing_reverse = _guide_existing_candidate(target_sequence, guide.reverse, config)
    for primer in (existing_forward, existing_reverse):
        if primer is None or _guide_primer_shift(primer, guide) > radius:
            continue
        if primer.direction == "F":
            forward_candidates[(primer.sequence, primer.start, primer.end)] = primer
        else:
            reverse_candidates[(primer.sequence, primer.start, primer.end)] = primer

    for primer_length in lengths:
        for start in forward_starts:
            end = start + primer_length
            if end > target_length:
                continue
            primer = _make_primer(
                name=f"{window.amplicon_id}_F",
                sequence=target_sequence[start:end],
                direction="F",
                start=start,
                end=end,
                config=config,
            )
            if _primer_individual_ok(primer, config, stage):
                forward_candidates[(primer.sequence, primer.start, primer.end)] = primer
        for end in right_end_values:
            start = end - primer_length
            if start < 0:
                continue
            primer = _make_primer(
                name=f"{window.amplicon_id}_R",
                sequence=reverse_complement(target_sequence[start:end]),
                direction="R",
                start=start,
                end=end,
                config=config,
            )
            if _primer_individual_ok(primer, config, stage):
                reverse_candidates[(primer.sequence, primer.start, primer.end)] = primer

    forward = sorted(
        forward_candidates.values(),
        key=lambda primer: (_guide_primer_shift(primer, guide), primer_individual_score(primer, config)),
    )
    reverse = sorted(
        reverse_candidates.values(),
        key=lambda primer: (_guide_primer_shift(primer, guide), primer_individual_score(primer, config)),
    )
    return forward[:35], reverse[:35]


def _guided_manual_design_candidates(
    target_sequence: str,
    *,
    window: AmpliconWindow,
    guide: ResolvedGuideAmplicon,
    config: DesignConfig,
    stage: _RelaxationStage,
    radius: int,
    used_sequences: set[str],
) -> list[PrimerPairDesign]:
    product_low, product_high = _product_range(config, len(target_sequence), stage, window)
    forward_candidates, reverse_candidates = _guided_primer_candidates(
        target_sequence,
        window=window,
        guide=guide,
        config=config,
        stage=stage,
        radius=radius,
    )
    missing_mate = guide.forward is None or guide.reverse is None
    pairs: list[PrimerPairDesign] = []
    for forward in forward_candidates:
        for reverse in reverse_candidates:
            amplicon_length = reverse.end - forward.start
            if amplicon_length < product_low or amplicon_length > product_high:
                continue
            if _guide_primer_shift(forward, guide) > radius or _guide_primer_shift(reverse, guide) > radius:
                continue
            old_forward = bool(guide.forward and forward.sequence == guide.forward.sequence)
            old_reverse = bool(guide.reverse and reverse.sequence == guide.reverse.sequence)
            if old_forward and old_reverse and not missing_mate:
                source = "guide_exact"
            elif missing_mate:
                source = "guide_missing_mate_rescue"
            else:
                source = "guide_rescue"
            pair = _pair_from_primers(
                window=window,
                forward=forward,
                reverse=reverse,
                config=config,
                stage=stage,
                primer_length=forward.length,
                status="pass",
                notes=(
                    f"{source};guide_radius={radius};"
                    f"forward_shift={_guide_primer_shift(forward, guide)};"
                    f"reverse_shift={_guide_primer_shift(reverse, guide)}"
                ),
                source=source,
                used_sequences=used_sequences,
            )
            pairs.append(pair)
    return pairs


def _guided_primer3_candidates(
    target_sequence: str,
    *,
    window: AmpliconWindow,
    guide: ResolvedGuideAmplicon,
    config: DesignConfig,
    stage: _RelaxationStage,
    radius: int,
    logger: logging.Logger,
    used_sequences: set[str],
) -> tuple[list[PrimerPairDesign], str]:
    candidates: list[PrimerPairDesign] = []
    explain_parts: list[str] = []
    for primer_length in primer_length_order(
        config.preferred_primer_length,
        config.relaxed_min_primer_length,
        config.relaxed_max_primer_length,
    ):
        pairs, explain = _primer3_design_candidates(
            target_sequence,
            window,
            config,
            stage,
            primer_length,
            logger,
            used_sequences,
        )
        if explain:
            explain_parts.append(explain)
        for pair in pairs:
            if pair.forward is None or pair.reverse is None:
                continue
            if _guide_primer_shift(pair.forward, guide) > radius or _guide_primer_shift(pair.reverse, guide) > radius:
                continue
            candidates.append(
                replace(
                    pair,
                    source="guide_rescue",
                    notes=(
                        f"{pair.notes};guide_primer3_candidate;guide_radius={radius};"
                        f"forward_shift={_guide_primer_shift(pair.forward, guide)};"
                        f"reverse_shift={_guide_primer_shift(pair.reverse, guide)}"
                    ),
                )
            )
    return candidates, " | ".join(explain_parts[-3:])


def design_guided_primer_pair_for_window(
    target_sequence: str,
    window: AmpliconWindow,
    guide: ResolvedGuideAmplicon,
    config: DesignConfig,
    *,
    used_sequences: set[str] | None = None,
    logger: logging.Logger | None = None,
) -> PrimerPairDesign:
    logger = logger or logging.getLogger(__name__)
    used_sequences = used_sequences or set()
    best_failed: PrimerPairDesign | None = None
    failure_notes: list[str] = []
    target_length = len(target_sequence)

    for radius in _guide_radii(config):
        stage = _guide_stage(config, radius, window)
        logger.info("%s: trying guided radius %s bp", window.amplicon_id, radius)
        manual_candidates = _guided_manual_design_candidates(
            target_sequence,
            window=window,
            guide=guide,
            config=config,
            stage=stage,
            radius=radius,
            used_sequences=used_sequences,
        )
        for candidate in sorted(manual_candidates, key=lambda pair: _guide_sort_key(pair, guide)):
            reasons = _validation_reasons(
                candidate,
                config=config,
                target_length=target_length,
                stage=stage,
                target_sequence=target_sequence,
            )
            if reasons:
                failed = _with_status(candidate, "fail", ",".join(reasons))
                if best_failed is None or _guide_sort_key(failed, guide) < _guide_sort_key(best_failed, guide):
                    best_failed = failed
                continue
            logger.info(
                "%s: accepted guided design %s-%s length=%s shift=%s score=%.2f source=%s",
                window.amplicon_id,
                candidate.amplicon_start + 1,
                candidate.amplicon_end,
                candidate.amplicon_length,
                _guide_pair_shift(candidate, guide),
                candidate.score,
                candidate.source,
            )
            return candidate

    for radius in _guide_radii(config):
        stage = _guide_stage(config, radius, window)
        logger.info("%s: trying guided Primer3 fallback radius %s bp", window.amplicon_id, radius)
        primer3_candidates, explain = _guided_primer3_candidates(
            target_sequence,
            window=window,
            guide=guide,
            config=config,
            stage=stage,
            radius=radius,
            logger=logger,
            used_sequences=used_sequences,
        )
        if explain:
            failure_notes.append(f"guide_radius={radius}: {explain}")
        for candidate in sorted(primer3_candidates, key=lambda pair: _guide_sort_key(pair, guide)):
            reasons = _validation_reasons(
                candidate,
                config=config,
                target_length=target_length,
                stage=stage,
                target_sequence=target_sequence,
            )
            if reasons:
                failed = _with_status(candidate, "fail", ",".join(reasons))
                if best_failed is None or _guide_sort_key(failed, guide) < _guide_sort_key(best_failed, guide):
                    best_failed = failed
                continue
            logger.info(
                "%s: accepted guided Primer3 fallback design %s-%s length=%s shift=%s score=%.2f source=%s",
                window.amplicon_id,
                candidate.amplicon_start + 1,
                candidate.amplicon_end,
                candidate.amplicon_length,
                _guide_pair_shift(candidate, guide),
                candidate.score,
                candidate.source,
            )
            return candidate

    if best_failed is not None:
        notes = best_failed.notes
        if failure_notes:
            notes = f"{notes}; {' | '.join(failure_notes[-3:])}"
        logger.warning("%s: guided design failed, returning best failed candidate: %s", window.amplicon_id, notes)
        return _with_status(best_failed, "fail", notes)

    notes = "guided_no_candidate_pairs_found"
    if failure_notes:
        notes = f"{notes}; {' | '.join(failure_notes[-3:])}"
    logger.warning("%s: guided design failed with no candidate pairs", window.amplicon_id)
    return PrimerPairDesign(
        amplicon_id=window.amplicon_id,
        window=window,
        forward=None,
        reverse=None,
        amplicon_start=window.start,
        amplicon_end=window.end,
        amplicon_length=window.length,
        pair_heterodimer_tm=math.inf,
        tm_difference=math.inf,
        score=math.inf,
        constraint_relaxation_used="guided_all_attempts_failed",
        status="fail",
        notes=notes,
        source="guide_rescue",
    )


def design_primer_pair_for_window(
    target_sequence: str,
    window: AmpliconWindow,
    config: DesignConfig,
    *,
    used_sequences: set[str] | None = None,
    logger: logging.Logger | None = None,
) -> PrimerPairDesign:
    logger = logger or logging.getLogger(__name__)
    used_sequences = used_sequences or set()
    best_failed: PrimerPairDesign | None = None
    failure_notes: list[str] = []
    target_length = len(target_sequence)

    for stage in _relaxation_stages(config):
        if stage.allow_short_end_amplicon and not (window.is_first or window.is_last):
            continue
        if stage.allow_3prime_terminal_skip and not window.is_last:
            continue
        for primer_length in _length_order_for_stage(config, stage):
            label = _stage_label(stage, primer_length)
            logger.info("%s: trying %s", window.amplicon_id, label)
            primer3_candidates, explain = _primer3_design_candidates(
                target_sequence,
                window,
                config,
                stage,
                primer_length,
                logger,
                used_sequences,
            )
            if explain:
                failure_notes.append(f"{label}: {explain}")
            manual_candidates = _manual_design_candidates(
                target_sequence,
                window,
                config,
                stage,
                primer_length,
                used_sequences,
            )
            candidates = primer3_candidates + manual_candidates
            if stage.allow_3prime_terminal_skip:
                candidates.sort(key=lambda pair: (_three_prime_skip_bases(pair, target_length), pair.score))
            else:
                candidates.sort(key=lambda pair: pair.score)
            for candidate in candidates:
                reasons = _validation_reasons(
                    candidate,
                    config=config,
                    target_length=target_length,
                    stage=stage,
                    target_sequence=target_sequence,
                )
                if reasons:
                    failed = _with_status(candidate, "fail", ",".join(reasons))
                    if best_failed is None or failed.score < best_failed.score:
                        best_failed = failed
                    continue
                logger.info(
                    "%s: accepted %s-%s length=%s score=%.2f source=%s",
                    window.amplicon_id,
                    candidate.amplicon_start + 1,
                    candidate.amplicon_end,
                    candidate.amplicon_length,
                    candidate.score,
                    candidate.source,
                )
                return candidate

    if best_failed is not None:
        notes = best_failed.notes
        if failure_notes:
            notes = f"{notes}; {' | '.join(failure_notes[-3:])}"
        logger.warning("%s: failed, returning best failed candidate: %s", window.amplicon_id, notes)
        return _with_status(best_failed, "fail", notes)

    notes = "no_candidate_pairs_found"
    if failure_notes:
        notes = f"{notes}; {' | '.join(failure_notes[-3:])}"
    logger.warning("%s: failed with no candidate pairs", window.amplicon_id)
    return PrimerPairDesign(
        amplicon_id=window.amplicon_id,
        window=window,
        forward=None,
        reverse=None,
        amplicon_start=window.start,
        amplicon_end=window.end,
        amplicon_length=window.length,
        pair_heterodimer_tm=math.inf,
        tm_difference=math.inf,
        score=math.inf,
        constraint_relaxation_used="all_attempts_failed",
        status="fail",
        notes=notes,
        source="none",
    )
