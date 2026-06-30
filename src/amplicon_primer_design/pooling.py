from __future__ import annotations

from dataclasses import dataclass

from .config import DesignConfig
from .primer_design import PrimerCandidate, PrimerPairDesign
from .primer_qc import calc_end_stability_tm, calc_heterodimer_tm


@dataclass(frozen=True, slots=True)
class PoolAssignment:
    pool_id: str
    amplicon_id: str
    primer_name: str
    direction: str
    sequence_5_to_3: str


@dataclass(frozen=True, slots=True)
class PoolInteraction:
    primer_a: str
    primer_b: str
    amplicon_a: str
    amplicon_b: str
    pool_a: str
    pool_b: str
    same_pool: bool
    heterodimer_tm: float
    end_complementarity_tm: float
    conflict: bool
    reasons: str


@dataclass(frozen=True, slots=True)
class PoolingResult:
    pool_count: int
    assignments: list[PoolAssignment]
    interactions: list[PoolInteraction]
    unresolved_conflicts: list[str]

    @property
    def is_pass(self) -> bool:
        return not self.unresolved_conflicts


def _successful_designs(designs: list[PrimerPairDesign]) -> list[PrimerPairDesign]:
    return [design for design in designs if design.is_success]


def _overlap_bp(a: PrimerPairDesign, b: PrimerPairDesign) -> int:
    return max(0, min(a.amplicon_end, b.amplicon_end) - max(a.amplicon_start, b.amplicon_start))


def _primer_interaction(
    primer_a: PrimerCandidate,
    primer_b: PrimerCandidate,
    *,
    config: DesignConfig,
) -> tuple[float, float, list[str]]:
    kwargs = config.thermo_kwargs()
    try:
        heterodimer_tm = float(calc_heterodimer_tm(primer_a.sequence, primer_b.sequence, **kwargs))
    except Exception:
        heterodimer_tm = float("inf")
    try:
        end_tm = max(
            float(calc_end_stability_tm(primer_a.sequence, primer_b.sequence, **kwargs)),
            float(calc_end_stability_tm(primer_b.sequence, primer_a.sequence, **kwargs)),
        )
    except Exception:
        end_tm = float("inf")
    reasons: list[str] = []
    if heterodimer_tm > config.max_pair_compl_any_th:
        reasons.append("heterodimer_tm_too_high")
    if end_tm > config.max_pair_compl_end_th:
        reasons.append("end_complementarity_tm_too_high")
    return heterodimer_tm, end_tm, reasons


def _design_conflict_reasons(a: PrimerPairDesign, b: PrimerPairDesign, config: DesignConfig) -> tuple[list[str], float, float]:
    reasons: list[str] = []
    if config.pool_overlap_conflict_bp and _overlap_bp(a, b) >= config.pool_overlap_conflict_bp:
        reasons.append("overlapping_amplicons")
    if config.pool_shared_primer_conflict:
        a_sequences = {primer.sequence for primer in (a.forward, a.reverse) if primer is not None}
        b_sequences = {primer.sequence for primer in (b.forward, b.reverse) if primer is not None}
        if a_sequences & b_sequences:
            reasons.append("shared_primer_sequence")

    worst_heterodimer = 0.0
    worst_end = 0.0
    for primer_a in (a.forward, a.reverse):
        for primer_b in (b.forward, b.reverse):
            if primer_a is None or primer_b is None:
                continue
            heterodimer_tm, end_tm, primer_reasons = _primer_interaction(primer_a, primer_b, config=config)
            worst_heterodimer = max(worst_heterodimer, heterodimer_tm)
            worst_end = max(worst_end, end_tm)
            reasons.extend(primer_reasons)
    return sorted(set(reasons)), worst_heterodimer, worst_end


def _build_conflict_graph(designs: list[PrimerPairDesign], config: DesignConfig) -> dict[tuple[int, int], list[str]]:
    edges: dict[tuple[int, int], list[str]] = {}
    for i, design_a in enumerate(designs):
        for j in range(i + 1, len(designs)):
            design_b = designs[j]
            reasons, _worst_heterodimer, _worst_end = _design_conflict_reasons(design_a, design_b, config)
            if reasons:
                edges[(i, j)] = reasons
    return edges


def _can_color(
    node: int,
    color: int,
    colors: dict[int, int],
    edges: dict[tuple[int, int], list[str]],
) -> bool:
    for (a, b), _reasons in edges.items():
        other = None
        if a == node:
            other = b
        elif b == node:
            other = a
        if other is not None and colors.get(other) == color:
            return False
    return True


def _color_graph(node_count: int, edges: dict[tuple[int, int], list[str]], pool_count: int) -> dict[int, int] | None:
    degree = {idx: 0 for idx in range(node_count)}
    for a, b in edges:
        degree[a] += 1
        degree[b] += 1
    order = sorted(range(node_count), key=lambda idx: (-degree[idx], idx))
    colors: dict[int, int] = {}

    def backtrack(position: int) -> bool:
        if position == len(order):
            return True
        node = order[position]
        for color in range(pool_count):
            if _can_color(node, color, colors, edges):
                colors[node] = color
                if backtrack(position + 1):
                    return True
                colors.pop(node)
        return False

    return colors if backtrack(0) else None


def _pool_id(color: int) -> str:
    return f"Pool_{color + 1}"


def _assignments(designs: list[PrimerPairDesign], colors: dict[int, int]) -> list[PoolAssignment]:
    rows: list[PoolAssignment] = []
    for idx, design in enumerate(designs):
        pool_id = _pool_id(colors[idx])
        for primer in (design.forward, design.reverse):
            if primer is None:
                continue
            rows.append(
                PoolAssignment(
                    pool_id=pool_id,
                    amplicon_id=design.amplicon_id,
                    primer_name=primer.name,
                    direction=primer.direction,
                    sequence_5_to_3=primer.sequence,
                )
            )
    return rows


def _interaction_rows(
    designs: list[PrimerPairDesign],
    colors: dict[int, int],
    edges: dict[tuple[int, int], list[str]],
    config: DesignConfig,
) -> list[PoolInteraction]:
    rows: list[PoolInteraction] = []
    for i, design_a in enumerate(designs):
        for j in range(i + 1, len(designs)):
            design_b = designs[j]
            same_pool = colors[i] == colors[j]
            edge_reasons = edges.get((i, j), [])
            for primer_a in (design_a.forward, design_a.reverse):
                for primer_b in (design_b.forward, design_b.reverse):
                    if primer_a is None or primer_b is None:
                        continue
                    heterodimer_tm, end_tm, primer_reasons = _primer_interaction(primer_a, primer_b, config=config)
                    conflict_reasons = sorted(set(edge_reasons + primer_reasons))
                    conflict = bool(conflict_reasons)
                    if same_pool or conflict:
                        rows.append(
                            PoolInteraction(
                                primer_a=primer_a.name,
                                primer_b=primer_b.name,
                                amplicon_a=design_a.amplicon_id,
                                amplicon_b=design_b.amplicon_id,
                                pool_a=_pool_id(colors[i]),
                                pool_b=_pool_id(colors[j]),
                                same_pool=same_pool,
                                heterodimer_tm=heterodimer_tm,
                                end_complementarity_tm=end_tm,
                                conflict=conflict,
                                reasons=",".join(conflict_reasons),
                            )
                        )
    return rows


def assign_primer_pools(designs: list[PrimerPairDesign], config: DesignConfig) -> PoolingResult:
    successful = _successful_designs(designs)
    if not successful:
        return PoolingResult(0, [], [], ["no_successful_amplicons_for_pooling"])
    edges = _build_conflict_graph(successful, config)
    last_interactions: list[PoolInteraction] = []
    for pool_count in range(config.min_primer_pools, config.max_primer_pools + 1):
        colors = _color_graph(len(successful), edges, pool_count)
        if colors is None:
            continue
        assignments = _assignments(successful, colors)
        interactions = _interaction_rows(successful, colors, edges, config)
        unresolved = [
            f"{row.amplicon_a}:{row.primer_a}__{row.amplicon_b}:{row.primer_b}:{row.reasons}"
            for row in interactions
            if row.same_pool and row.conflict
        ]
        if not unresolved:
            return PoolingResult(pool_count, assignments, interactions, [])
        last_interactions = interactions
    fallback_colors = {idx: idx % config.max_primer_pools for idx in range(len(successful))}
    assignments = _assignments(successful, fallback_colors)
    interactions = last_interactions or _interaction_rows(successful, fallback_colors, edges, config)
    unresolved = [
        f"{row.amplicon_a}:{row.primer_a}__{row.amplicon_b}:{row.primer_b}:{row.reasons}"
        for row in interactions
        if row.same_pool and row.conflict
    ]
    if not unresolved and edges:
        unresolved = [f"{successful[a].amplicon_id}__{successful[b].amplicon_id}:{','.join(reasons)}" for (a, b), reasons in edges.items()]
    return PoolingResult(config.max_primer_pools, assignments, interactions, unresolved)
