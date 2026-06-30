from __future__ import annotations

import math
from dataclasses import dataclass

from .config import ConfigError, DesignConfig


@dataclass(frozen=True, slots=True)
class AmpliconWindow:
    amplicon_id: str
    index: int
    start: int
    end: int
    target_start: int
    target_end: int
    target_size: int
    is_first: bool = False
    is_last: bool = False
    notes: str = ""

    @property
    def length(self) -> int:
        return self.end - self.start

    @property
    def center(self) -> float:
        return (self.start + self.end) / 2


def _amplicon_id(index: int) -> str:
    return f"Amplicon_{index + 1:03d}"


def _feasibility_error(target_length: int, config: DesignConfig, required_window_length: int) -> str:
    return (
        "Requested tiled design cannot physically cover the target with the current settings. "
        f"Target length: {target_length} bp; requested amplicons: {config.num_amplicons}; "
        f"maximum amplicon size: {config.max_amplicon_size} bp; minimum overlap: "
        f"{config.min_amplicon_overlap} bp; minimum coverage: {config.min_coverage}. "
        f"Required approximate amplicon length is {required_window_length} bp. "
        "Increase --num-amplicons, increase --amplicon-size-range upper bound, "
        "or lower --min-amplicon-overlap/--min-coverage."
    )


def _make_single_full_target_window(target_length: int) -> AmpliconWindow:
    return AmpliconWindow(
        amplicon_id=_amplicon_id(0),
        index=0,
        start=0,
        end=target_length,
        target_start=0,
        target_end=target_length,
        target_size=target_length,
        is_first=True,
        is_last=True,
        notes="single_amplicon_full_target",
    )


def _renumber_windows(windows: list[AmpliconWindow]) -> list[AmpliconWindow]:
    ordered = sorted(windows, key=lambda window: (window.start, window.end, window.index))
    return [
        AmpliconWindow(
            amplicon_id=_amplicon_id(i),
            index=i,
            start=window.start,
            end=window.end,
            target_start=window.target_start,
            target_end=window.target_end,
            target_size=window.target_size,
            is_first=window.start == 0,
            is_last=window.end == max(w.end for w in ordered),
            notes=window.notes,
        )
        for i, window in enumerate(ordered)
    ]


def _single_coverage_windows(target_length: int, config: DesignConfig) -> list[AmpliconWindow]:
    n = config.num_amplicons
    max_window = min(config.max_amplicon_size, target_length)
    overlap_required_len = math.ceil((target_length + ((n - 1) * config.min_amplicon_overlap)) / n)
    coverage_required_len = math.ceil((target_length * config.min_coverage) / n)
    required_window_length = max(overlap_required_len, coverage_required_len)
    if required_window_length > max_window:
        raise ConfigError(_feasibility_error(target_length, config, required_window_length))

    desired = max(config.target_amplicon_size, config.min_amplicon_size, required_window_length)
    window_len = min(max_window, desired)
    if target_length < config.min_amplicon_size:
        window_len = target_length

    max_start = target_length - window_len
    if max_start <= 0:
        starts = [0 for _ in range(n)]
    else:
        starts = [round((max_start * i) / (n - 1)) for i in range(n)]
        starts[0] = 0
        starts[-1] = max_start

    windows: list[AmpliconWindow] = []
    for i, start in enumerate(starts):
        end = min(target_length, start + window_len)
        if i == n - 1:
            end = target_length
            start = max(0, end - window_len)
        note_parts: list[str] = []
        if target_length < config.min_amplicon_size:
            note_parts.append("target_shorter_than_requested_min_amplicon_size")
        windows.append(
            AmpliconWindow(
                amplicon_id=_amplicon_id(i),
                index=i,
                start=start,
                end=end,
                target_start=start,
                target_end=end,
                target_size=end - start,
                is_first=i == 0,
                is_last=i == n - 1,
                notes=";".join(note_parts),
            )
        )
    return windows


def _lane_counts(total_windows: int, coverage: int) -> list[int]:
    base = total_windows // coverage
    remainder = total_windows % coverage
    return [base + (1 if lane < remainder else 0) for lane in range(coverage)]


def _lane_window_length(target_length: int, config: DesignConfig, lane_count: int, lane_index: int) -> int:
    max_window = min(config.max_amplicon_size, target_length)
    required = math.ceil(target_length / lane_count)
    base_len = max(config.target_amplicon_size, config.min_amplicon_size, required)
    base_len = min(max_window, base_len)
    if target_length < config.min_amplicon_size:
        return target_length
    extra_room = max(0, max_window - base_len)
    extra = min(extra_room, round(config.target_amplicon_size * 0.1) * lane_index)
    return min(max_window, base_len + extra)


def _coverage_lane_windows(
    target_length: int,
    config: DesignConfig,
    *,
    lane_index: int,
    lane_count: int,
) -> list[AmpliconWindow]:
    window_len = _lane_window_length(target_length, config, lane_count, lane_index)
    if math.ceil(target_length / lane_count) > window_len:
        raise ConfigError(_feasibility_error(target_length, config, math.ceil(target_length / lane_count)))

    if lane_count == 1:
        starts = [0]
    else:
        max_start = target_length - window_len
        starts = [round((max_start * i) / (lane_count - 1)) for i in range(lane_count)]
        starts[0] = 0
        starts[-1] = max_start

    windows: list[AmpliconWindow] = []
    for offset, start in enumerate(starts):
        end = min(target_length, start + window_len)
        if offset == lane_count - 1:
            end = target_length
            start = max(0, end - window_len)
        note_parts = [f"coverage_lane={lane_index + 1}", f"lane_window={offset + 1}_of_{lane_count}"]
        if start == 0:
            note_parts.append("terminal_5prime_redundancy")
        if end == target_length:
            note_parts.append("terminal_3prime_redundancy")
        windows.append(
            AmpliconWindow(
                amplicon_id="",
                index=(lane_index * 10000) + offset,
                start=start,
                end=end,
                target_start=start,
                target_end=end,
                target_size=end - start,
                is_first=start == 0,
                is_last=end == target_length,
                notes=";".join(note_parts),
            )
        )
    return windows


def _multi_coverage_windows(target_length: int, config: DesignConfig) -> list[AmpliconWindow]:
    n = config.num_amplicons
    coverage = config.min_coverage
    if n < coverage:
        raise ConfigError(
            f"Requested {coverage}x coverage needs at least {coverage} amplicons, but only {n} were requested."
        )
    lane_counts = _lane_counts(n, coverage)
    if any(count < 1 for count in lane_counts):
        raise ConfigError(
            f"Requested {coverage}x coverage needs at least {coverage} amplicons, but only {n} were requested."
        )
    min_per_lane = math.ceil(target_length / min(config.max_amplicon_size, target_length))
    if any(count < min_per_lane for count in lane_counts):
        raise ConfigError(
            "Requested tiled design cannot physically provide per-base coverage with the current settings. "
            f"Target length: {target_length} bp; requested amplicons: {n}; coverage: {coverage}x; "
            f"maximum amplicon size: {config.max_amplicon_size} bp. "
            f"Each coverage lane needs at least {min_per_lane} amplicons. "
            "Increase --num-amplicons, increase --amplicon-size-range upper bound, or lower --min-coverage."
        )

    windows: list[AmpliconWindow] = []
    for lane_index, lane_count in enumerate(lane_counts):
        windows.extend(
            _coverage_lane_windows(
                target_length,
                config,
                lane_index=lane_index,
                lane_count=lane_count,
            )
        )
    return _renumber_windows(windows)


def plan_amplicon_windows(target_length: int, config: DesignConfig) -> list[AmpliconWindow]:
    """Plan deterministic 0-based, half-open amplicon windows before primer design."""
    config.resolve_for_target_length(target_length)
    config.validate(target_length=target_length)
    if config.num_amplicons == 1:
        if target_length > config.max_amplicon_size:
            raise ConfigError(_feasibility_error(target_length, config, target_length))
        return [_make_single_full_target_window(target_length)]
    if config.min_coverage > 1:
        return _multi_coverage_windows(target_length, config)
    return _single_coverage_windows(target_length, config)


def neighboring_overlaps(intervals: list[tuple[int, int]]) -> list[int]:
    overlaps: list[int] = []
    for previous, current in zip(intervals, intervals[1:]):
        overlaps.append(max(0, previous[1] - current[0]))
    return overlaps
