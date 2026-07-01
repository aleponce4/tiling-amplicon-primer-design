from __future__ import annotations

import re
from dataclasses import dataclass, replace
from pathlib import Path

from .config import ConfigError, DesignConfig
from .primer_qc import normalize_sequence, reverse_complement
from .windows import AmpliconWindow


_SNAPGENE_NAME_RE = re.compile(r"Primer\s+Set\s*(?P<set>\d+)\s*-?\s*(?P<direction>FWD|REV)\b", re.IGNORECASE)
_SNAPGENE_BIND_RE = re.compile(
    r"Binds\s+at:\s*(?P<a>[\d,]+)\s*(?P<arrow>->|<-)\s*(?P<b>[\d,]+)",
    re.IGNORECASE,
)


@dataclass(frozen=True, slots=True)
class GuidePrimer:
    primer_set: int
    direction: str
    sequence: str
    start: int
    end: int
    arrow: str
    raw_name: str
    line_number: int


@dataclass(frozen=True, slots=True)
class GuideAmplicon:
    primer_set: int
    amplicon_id: str
    forward: GuidePrimer | None
    reverse: GuidePrimer | None


@dataclass(frozen=True, slots=True)
class ResolvedGuideAmplicon:
    primer_set: int
    amplicon_id: str
    forward: GuidePrimer | None
    reverse: GuidePrimer | None
    forward_anchor_start: int
    reverse_anchor_end: int
    is_first: bool
    is_last: bool
    notes: str


@dataclass(frozen=True, slots=True)
class GuideMatchSummary:
    intended_positions: tuple[tuple[int, int], ...]
    opposite_positions: tuple[tuple[int, int], ...]
    seed_positions: tuple[tuple[int, int], ...]

    @property
    def exact_total_count(self) -> int:
        return len(set(self.intended_positions) | set(self.opposite_positions))

    @property
    def seed_total_count(self) -> int:
        return len(set(self.seed_positions))

    @property
    def is_unique_intended(self) -> bool:
        return len(self.intended_positions) == 1 and self.exact_total_count == 1


@dataclass(frozen=True, slots=True)
class GuidePrimerCheck:
    primer_set: int
    direction: str
    old_sequence: str
    old_start_1based: int | str
    old_end_1based: int | str
    old_exact_match_count: int | str
    old_3prime_seed_match_count: int | str
    status: str
    notes: str


@dataclass(frozen=True, slots=True)
class GuidedRedesignRecord:
    primer_set: int
    direction: str
    old_sequence: str
    old_start_1based: int | str
    old_end_1based: int | str
    old_exact_match_count: int | str
    old_3prime_seed_match_count: int | str
    action: str
    new_sequence: str
    new_start_1based: int | str
    new_end_1based: int | str
    shift_bp: int | str
    status: str
    notes: str


def _amplicon_id(primer_set: int) -> str:
    return f"Amplicon_{primer_set:03d}"


def _parse_int(value: str) -> int:
    return int(value.replace(",", ""))


def parse_snapgene_guide_primer_set(path: Path) -> list[GuideAmplicon]:
    primers: dict[tuple[int, str], GuidePrimer] = {}
    malformed: list[str] = []
    for line_number, raw_line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
        line = raw_line.strip()
        if not line:
            continue
        name_match = _SNAPGENE_NAME_RE.search(line)
        bind_match = _SNAPGENE_BIND_RE.search(line)
        columns = raw_line.split("\t")
        sequence = normalize_sequence(columns[1]) if len(columns) > 1 else ""
        if not name_match or not bind_match or not sequence:
            malformed.append(f"line {line_number}")
            continue
        primer_set = int(name_match.group("set"))
        direction = "F" if name_match.group("direction").upper() == "FWD" else "R"
        arrow = bind_match.group("arrow")
        if (direction == "F" and arrow != "->") or (direction == "R" and arrow != "<-"):
            malformed.append(f"line {line_number} direction/arrow mismatch")
            continue
        a = _parse_int(bind_match.group("a"))
        b = _parse_int(bind_match.group("b"))
        start = min(a, b) - 1
        end = max(a, b)
        key = (primer_set, direction)
        if key in primers:
            raise ConfigError(f"Duplicate guide primer for Primer Set {primer_set} {direction}.")
        primers[key] = GuidePrimer(
            primer_set=primer_set,
            direction=direction,
            sequence=sequence,
            start=start,
            end=end,
            arrow=arrow,
            raw_name=columns[0].strip(),
            line_number=line_number,
        )
    if malformed:
        raise ConfigError(f"Malformed guide primer line(s) in {path}: {', '.join(malformed)}.")
    if not primers:
        raise ConfigError(f"No guide primers found in {path}.")

    primer_sets = sorted({primer_set for primer_set, _direction in primers})
    return [
        GuideAmplicon(
            primer_set=primer_set,
            amplicon_id=_amplicon_id(primer_set),
            forward=primers.get((primer_set, "F")),
            reverse=primers.get((primer_set, "R")),
        )
        for primer_set in primer_sets
    ]


def parse_guide_primer_set(path: Path, guide_format: str) -> list[GuideAmplicon]:
    if guide_format.lower() != "snapgene":
        raise ConfigError("Only guide_primer_format='snapgene' is currently supported.")
    return parse_snapgene_guide_primer_set(path)


def _terminal_count(config: DesignConfig, guide_count: int) -> int:
    return max(1, min(config.min_coverage, guide_count))


def resolve_guided_amplicons(
    guides: list[GuideAmplicon],
    *,
    target_length: int,
    config: DesignConfig,
) -> tuple[list[AmpliconWindow], list[ResolvedGuideAmplicon]]:
    terminal_count = _terminal_count(config, len(guides))
    windows: list[AmpliconWindow] = []
    resolved: list[ResolvedGuideAmplicon] = []
    for index, guide in enumerate(guides):
        is_first = index < terminal_count
        is_last = index >= len(guides) - terminal_count
        notes: list[str] = ["guided_from_primer_set"]

        if guide.forward is not None:
            forward_anchor = guide.forward.start
        elif is_first:
            forward_anchor = 0
            notes.append("missing_forward_inferred_from_5prime_end")
        elif guide.reverse is not None:
            forward_anchor = max(0, guide.reverse.end - int(config.target_amplicon_size))
            notes.append("missing_forward_inferred_from_reverse")
        else:
            forward_anchor = min(target_length - 1, round((target_length * index) / max(1, len(guides) - 1)))
            notes.append("missing_forward_inferred_from_set_order")

        if guide.reverse is not None:
            reverse_anchor = guide.reverse.end
        elif is_last:
            reverse_anchor = target_length
            notes.append("missing_reverse_inferred_from_3prime_end")
        elif guide.forward is not None:
            reverse_anchor = min(target_length, guide.forward.start + int(config.target_amplicon_size))
            notes.append("missing_reverse_inferred_from_forward")
        else:
            reverse_anchor = min(target_length, forward_anchor + int(config.target_amplicon_size))
            notes.append("missing_reverse_inferred_from_target_size")

        if is_first:
            forward_anchor = 0
        if is_last and guide.reverse is None:
            reverse_anchor = target_length

        forward_anchor = max(0, min(target_length - 1, forward_anchor))
        reverse_anchor = max(forward_anchor + 1, min(target_length, reverse_anchor))
        window = AmpliconWindow(
            amplicon_id=guide.amplicon_id,
            index=index,
            start=forward_anchor,
            end=reverse_anchor,
            target_start=forward_anchor,
            target_end=reverse_anchor,
            target_size=reverse_anchor - forward_anchor,
            is_first=is_first,
            is_last=is_last,
            notes=";".join(notes),
        )
        resolved_guide = ResolvedGuideAmplicon(
            primer_set=guide.primer_set,
            amplicon_id=guide.amplicon_id,
            forward=guide.forward,
            reverse=guide.reverse,
            forward_anchor_start=forward_anchor,
            reverse_anchor_end=reverse_anchor,
            is_first=is_first,
            is_last=is_last,
            notes=window.notes,
        )
        windows.append(window)
        resolved.append(resolved_guide)
    return _repair_guided_window_coverage(windows, resolved, target_length=target_length, config=config)


def _window_max_length(window: AmpliconWindow, config: DesignConfig, target_length: int) -> int:
    if window.is_first or window.is_last:
        return min(target_length, config.end_max_amplicon_size)
    return min(target_length, config.max_amplicon_size)


def _window_coverage(windows: list[AmpliconWindow], target_length: int) -> list[int]:
    coverage = [0] * target_length
    for window in windows:
        for pos in range(max(0, window.start), min(target_length, window.end)):
            coverage[pos] += 1
    return coverage


def _with_note(note: str, addition: str) -> str:
    return f"{note};{addition}" if note else addition


def _replace_window_start(window: AmpliconWindow, start: int) -> AmpliconWindow:
    notes = _with_note(window.notes, f"guide_window_coverage_repaired_start={start + 1}")
    return replace(
        window,
        start=start,
        target_start=start,
        target_size=window.end - start,
        notes=notes,
    )


def _replace_window_end(window: AmpliconWindow, end: int) -> AmpliconWindow:
    notes = _with_note(window.notes, f"guide_window_coverage_repaired_end={end}")
    return replace(
        window,
        end=end,
        target_end=end,
        target_size=end - window.start,
        notes=notes,
    )


def _repair_guided_window_coverage(
    windows: list[AmpliconWindow],
    resolved: list[ResolvedGuideAmplicon],
    *,
    target_length: int,
    config: DesignConfig,
) -> tuple[list[AmpliconWindow], list[ResolvedGuideAmplicon]]:
    if config.min_coverage <= 1:
        return windows, resolved
    windows = list(windows)
    resolved = list(resolved)
    for _attempt in range(len(windows) * 4):
        coverage = _window_coverage(windows, target_length)
        low_positions = [idx for idx, value in enumerate(coverage) if value < config.min_coverage]
        if not low_positions:
            return windows, resolved
        pos = low_positions[0]
        best: tuple[int, int, str] | None = None
        for idx, window in enumerate(windows):
            max_length = _window_max_length(window, config, target_length)
            if window.start > pos:
                delta = window.start - pos
                if delta <= config.guide_max_shift and window.end - pos <= max_length:
                    candidate = (delta, idx, "start")
                    if best is None or candidate < best:
                        best = candidate
            if window.end <= pos:
                delta = (pos + 1) - window.end
                if delta <= config.guide_max_shift and (pos + 1) - window.start <= max_length:
                    candidate = (delta, idx, "end")
                    if best is None or candidate < best:
                        best = candidate
        if best is None:
            return windows, resolved
        _delta, idx, side = best
        if side == "start":
            windows[idx] = _replace_window_start(windows[idx], pos)
            resolved[idx] = replace(
                resolved[idx],
                forward_anchor_start=pos,
                notes=_with_note(resolved[idx].notes, f"guide_window_coverage_repaired_start={pos + 1}"),
            )
        else:
            new_end = pos + 1
            windows[idx] = _replace_window_end(windows[idx], new_end)
            resolved[idx] = replace(
                resolved[idx],
                reverse_anchor_end=new_end,
                notes=_with_note(resolved[idx].notes, f"guide_window_coverage_repaired_end={new_end}"),
            )
    return windows, resolved


def _find_all(sequence: str, pattern: str) -> tuple[tuple[int, int], ...]:
    if not pattern:
        return ()
    starts: list[tuple[int, int]] = []
    start = 0
    while True:
        idx = sequence.find(pattern, start)
        if idx == -1:
            return tuple(starts)
        starts.append((idx, idx + len(pattern)))
        start = idx + 1


def guide_match_summary(
    primer: GuidePrimer,
    *,
    target_sequence: str,
    seed_length: int,
) -> GuideMatchSummary:
    target = normalize_sequence(target_sequence)
    sequence = normalize_sequence(primer.sequence)
    intended_pattern = sequence if primer.direction == "F" else reverse_complement(sequence)
    opposite_pattern = reverse_complement(intended_pattern)
    intended = _find_all(target, intended_pattern)
    opposite = () if opposite_pattern == intended_pattern else _find_all(target, opposite_pattern)
    seed = sequence[-min(seed_length, len(sequence)) :]
    seed_rc = reverse_complement(seed)
    seed_positions = set(_find_all(target, seed)) | set(_find_all(target, seed_rc))
    return GuideMatchSummary(
        intended_positions=intended,
        opposite_positions=opposite,
        seed_positions=tuple(sorted(seed_positions)),
    )


def build_guide_primer_checks(
    guides: list[ResolvedGuideAmplicon],
    *,
    target_sequence: str,
    config: DesignConfig,
) -> list[GuidePrimerCheck]:
    rows: list[GuidePrimerCheck] = []
    for guide in guides:
        for direction, primer in (("F", guide.forward), ("R", guide.reverse)):
            if primer is None:
                rows.append(
                    GuidePrimerCheck(
                        primer_set=guide.primer_set,
                        direction=direction,
                        old_sequence="",
                        old_start_1based="",
                        old_end_1based="",
                        old_exact_match_count="",
                        old_3prime_seed_match_count="",
                        status="missing",
                        notes="guide_mate_missing",
                    )
                )
                continue
            matches = guide_match_summary(
                primer,
                target_sequence=target_sequence,
                seed_length=config.specificity_3prime_seed_length,
            )
            status = "exact_unique" if matches.is_unique_intended and matches.seed_total_count == 1 else "needs_redesign"
            rows.append(
                GuidePrimerCheck(
                    primer_set=guide.primer_set,
                    direction=direction,
                    old_sequence=primer.sequence,
                    old_start_1based=primer.start + 1,
                    old_end_1based=primer.end,
                    old_exact_match_count=matches.exact_total_count,
                    old_3prime_seed_match_count=matches.seed_total_count,
                    status=status,
                    notes="",
                )
            )
    return rows


def build_guided_redesign_records(
    guides: list[ResolvedGuideAmplicon],
    designs: list[object],
    checks: list[GuidePrimerCheck],
) -> list[GuidedRedesignRecord]:
    check_by_key = {(row.primer_set, row.direction): row for row in checks}
    design_by_id = {getattr(design, "amplicon_id", ""): design for design in designs}
    records: list[GuidedRedesignRecord] = []
    for guide in guides:
        design = design_by_id.get(guide.amplicon_id)
        for direction, old_primer in (("F", guide.forward), ("R", guide.reverse)):
            check = check_by_key.get((guide.primer_set, direction))
            new_primer = getattr(design, "forward" if direction == "F" else "reverse", None) if design else None
            old_start = old_primer.start + 1 if old_primer else ""
            old_end = old_primer.end if old_primer else ""
            new_start = new_primer.start + 1 if new_primer else ""
            new_end = new_primer.end if new_primer else ""
            if old_primer and new_primer:
                old_anchor = old_primer.start if direction == "F" else old_primer.end
                new_anchor = new_primer.start if direction == "F" else new_primer.end
                shift: int | str = abs(new_anchor - old_anchor)
            else:
                shift = ""
            if new_primer is None:
                action = "failed"
            elif old_primer is None:
                action = "missing_mate_rescued"
            elif new_primer.sequence == old_primer.sequence:
                action = "kept_exact"
            else:
                action = "guide_rescue"
            records.append(
                GuidedRedesignRecord(
                    primer_set=guide.primer_set,
                    direction=direction,
                    old_sequence=old_primer.sequence if old_primer else "",
                    old_start_1based=old_start,
                    old_end_1based=old_end,
                    old_exact_match_count=check.old_exact_match_count if check else "",
                    old_3prime_seed_match_count=check.old_3prime_seed_match_count if check else "",
                    action=action,
                    new_sequence=new_primer.sequence if new_primer else "",
                    new_start_1based=new_start,
                    new_end_1based=new_end,
                    shift_bp=shift,
                    status=getattr(design, "status", "fail") if design else "fail",
                    notes=getattr(design, "notes", "") if design else "missing_design",
                )
            )
    return records
