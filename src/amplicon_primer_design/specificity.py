from __future__ import annotations

from dataclasses import dataclass
from typing import Any

from .config import DesignConfig
from .primer_qc import normalize_sequence, reverse_complement


@dataclass(frozen=True, slots=True)
class PrimerSpecificityResult:
    primer_name: str
    amplicon_id: str
    direction: str
    sequence: str
    full_forward_count: int
    full_reverse_count: int
    full_total_count: int
    full_match_positions: str
    seed_sequence: str
    seed_reverse_complement: str
    seed_forward_count: int
    seed_reverse_count: int
    seed_total_count: int
    seed_match_positions: str
    status: str
    reasons: str

    @property
    def is_pass(self) -> bool:
        return self.status == "pass"


def _find_all(sequence: str, pattern: str) -> list[int]:
    if not pattern:
        return []
    starts: list[int] = []
    start = 0
    while True:
        idx = sequence.find(pattern, start)
        if idx == -1:
            return starts
        starts.append(idx)
        start = idx + 1


def _format_positions(matches: set[tuple[int, int, str]]) -> str:
    return ";".join(f"{start + 1}-{end}:{strand}" for start, end, strand in sorted(matches))


def _scan_patterns(target_sequence: str, forward_pattern: str, reverse_pattern: str) -> tuple[int, int, set[tuple[int, int, str]]]:
    forward_matches = {(start, start + len(forward_pattern), "+") for start in _find_all(target_sequence, forward_pattern)}
    if forward_pattern == reverse_pattern:
        return len(forward_matches), 0, forward_matches
    reverse_matches = {(start, start + len(reverse_pattern), "-") for start in _find_all(target_sequence, reverse_pattern)}
    all_matches = forward_matches | reverse_matches
    return len(forward_matches), len(reverse_matches), all_matches


def scan_primer_specificity(
    primer: Any,
    *,
    amplicon_id: str,
    target_sequence: str,
    config: DesignConfig,
) -> PrimerSpecificityResult:
    target = normalize_sequence(target_sequence)
    sequence = normalize_sequence(primer.sequence)
    rc_sequence = reverse_complement(sequence)
    full_forward_count, full_reverse_count, full_matches = _scan_patterns(target, sequence, rc_sequence)

    seed_len = min(config.specificity_3prime_seed_length, len(sequence))
    seed_sequence = sequence[-seed_len:] if seed_len else sequence
    seed_rc = reverse_complement(seed_sequence)
    seed_forward_count, seed_reverse_count, seed_matches = _scan_patterns(target, seed_sequence, seed_rc)

    reasons: list[str] = []
    if len(full_matches) > 1:
        reasons.append("multiple_full_length_target_matches")
    if config.fail_on_3prime_seed_multi_bind and len(seed_matches) > 1:
        reasons.append("multiple_3prime_seed_target_matches")
    if len(full_matches) == 0:
        reasons.append("no_full_length_target_match")

    return PrimerSpecificityResult(
        primer_name=primer.name,
        amplicon_id=amplicon_id,
        direction=primer.direction,
        sequence=sequence,
        full_forward_count=full_forward_count,
        full_reverse_count=full_reverse_count,
        full_total_count=len(full_matches),
        full_match_positions=_format_positions(full_matches),
        seed_sequence=seed_sequence,
        seed_reverse_complement=seed_rc,
        seed_forward_count=seed_forward_count,
        seed_reverse_count=seed_reverse_count,
        seed_total_count=len(seed_matches),
        seed_match_positions=_format_positions(seed_matches),
        status="fail" if reasons else "pass",
        reasons=",".join(reasons),
    )


def scan_design_specificity(
    designs: list[Any],
    *,
    target_sequence: str,
    config: DesignConfig,
) -> list[PrimerSpecificityResult]:
    rows: list[PrimerSpecificityResult] = []
    for design in designs:
        if not getattr(design, "is_success", False):
            continue
        for primer in (design.forward, design.reverse):
            if primer is not None:
                rows.append(
                    scan_primer_specificity(
                        primer,
                        amplicon_id=design.amplicon_id,
                        target_sequence=target_sequence,
                        config=config,
                    )
                )
    return rows


def specificity_failure_reasons(
    primer: Any,
    *,
    amplicon_id: str,
    target_sequence: str,
    config: DesignConfig,
    prefix: str,
) -> list[str]:
    result = scan_primer_specificity(
        primer,
        amplicon_id=amplicon_id,
        target_sequence=target_sequence,
        config=config,
    )
    if result.is_pass:
        return []
    return [f"{prefix}_{reason}" for reason in result.reasons.split(",") if reason]
