from __future__ import annotations

from collections.abc import Iterable
from dataclasses import asdict
from pathlib import Path

import pandas as pd
import yaml

from .config import DesignConfig
from .coverage import CoverageSummary
from .guide import GuidedRedesignRecord, GuidePrimerCheck
from .pooling import PoolingResult
from .primer_design import PrimerCandidate, PrimerPairDesign
from .specificity import PrimerSpecificityResult
from .windows import AmpliconWindow


def ensure_outdir(outdir: Path) -> None:
    outdir.mkdir(parents=True, exist_ok=True)


def output_dir(outdir: Path, section: str) -> Path:
    path = outdir / section
    path.mkdir(parents=True, exist_ok=True)
    return path


def tables_dir(outdir: Path) -> Path:
    return output_dir(outdir, "tables")


def config_dir(outdir: Path) -> Path:
    return output_dir(outdir, "config")


def logs_dir(outdir: Path) -> Path:
    return output_dir(outdir, "logs")


def plots_dir(outdir: Path) -> Path:
    return output_dir(outdir, "plots")


def ensure_output_layout(outdir: Path) -> None:
    ensure_outdir(outdir)
    tables_dir(outdir)
    plots_dir(outdir)
    config_dir(outdir)
    logs_dir(outdir)


def _fmt(value: object) -> object:
    if value is None:
        return ""
    if isinstance(value, float):
        if value == float("inf"):
            return ""
        return round(value, 4)
    return value


def _primer_fields(prefix: str, primer: PrimerCandidate | None) -> dict[str, object]:
    return {
        f"{prefix}_primer_name": primer.name if primer else "",
        f"{prefix}_sequence_5_to_3": primer.sequence if primer else "",
        f"{prefix}_start_1based": primer.start + 1 if primer else "",
        f"{prefix}_end_1based": primer.end if primer else "",
        f"{prefix}_length": primer.length if primer else "",
        f"{prefix}_tm": _fmt(primer.tm if primer else None),
        f"{prefix}_gc": _fmt(primer.gc if primer else None),
        f"{prefix}_hairpin_tm": _fmt(primer.hairpin_tm if primer else None),
        f"{prefix}_homodimer_tm": _fmt(primer.homodimer_tm if primer else None),
        f"{prefix}_self_any_tm": _fmt(primer.self_any_tm if primer else None),
        f"{prefix}_self_end_tm": _fmt(primer.self_end_tm if primer else None),
        f"{prefix}_end_stability": _fmt(primer.end_stability if primer else None),
    }


def _primer_specificity_fields(
    prefix: str,
    primer: PrimerCandidate | None,
    specificity_by_name: dict[str, PrimerSpecificityResult],
) -> dict[str, object]:
    if primer is None or primer.name not in specificity_by_name:
        return {
            f"{prefix}_target_full_match_count": "",
            f"{prefix}_target_3prime_seed_match_count": "",
            f"{prefix}_target_specificity_status": "",
            f"{prefix}_target_specificity_reasons": "",
        }
    specificity = specificity_by_name[primer.name]
    return {
        f"{prefix}_target_full_match_count": specificity.full_total_count,
        f"{prefix}_target_3prime_seed_match_count": specificity.seed_total_count,
        f"{prefix}_target_specificity_status": specificity.status,
        f"{prefix}_target_specificity_reasons": specificity.reasons,
    }


def amplicon_rows(
    designs: list[PrimerPairDesign],
    *,
    config: DesignConfig | None = None,
    specificity_results: list[PrimerSpecificityResult] | None = None,
) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    specificity_by_name = {row.primer_name: row for row in (specificity_results or [])}
    sequence_counts: dict[str, int] = {}
    for design in designs:
        for primer in (design.forward, design.reverse):
            if primer is not None:
                sequence_counts[primer.sequence] = sequence_counts.get(primer.sequence, 0) + 1
    previous_end: int | None = None
    for design in designs:
        overlap = ""
        if previous_end is not None:
            overlap = max(0, previous_end - design.amplicon_start)
        previous_end = design.amplicon_end
        row: dict[str, object] = {
            "amplicon_id": design.amplicon_id,
            "amplicon_start_1based": design.amplicon_start + 1,
            "amplicon_end_1based": design.amplicon_end,
            "amplicon_length": design.amplicon_length,
            "three_prime_terminal_skip_bases": (
                max(0, design.window.end - design.amplicon_end) if design.window.is_last else 0
            ),
            "tm_difference": _fmt(design.tm_difference),
            "overlap_with_previous_amplicon": overlap,
            "constraint_relaxation_used": design.constraint_relaxation_used,
            "source": design.source,
            "pass_fail_status": design.status,
            "notes": design.notes,
        }
        row.update(_primer_fields("forward", design.forward))
        row.update(_primer_fields("reverse", design.reverse))
        row.update(_primer_specificity_fields("forward", design.forward, specificity_by_name))
        row.update(_primer_specificity_fields("reverse", design.reverse, specificity_by_name))
        row["forward_duplicate_sequence"] = (
            bool(design.forward and sequence_counts.get(design.forward.sequence, 0) > 1)
        )
        row["reverse_duplicate_sequence"] = (
            bool(design.reverse and sequence_counts.get(design.reverse.sequence, 0) > 1)
        )
        row["pair_heterodimer_tm"] = _fmt(design.pair_heterodimer_tm)
        row["pair_compl_any_tm"] = _fmt(design.pair_compl_any_tm)
        row["pair_compl_end_tm"] = _fmt(design.pair_compl_end_tm)
        if config is not None:
            row["max_self_any_th"] = config.max_self_any_th
            row["max_self_end_th"] = config.max_self_end_th
            row["max_pair_compl_any_th"] = config.max_pair_compl_any_th
            row["max_pair_compl_end_th"] = config.max_pair_compl_end_th
            row["max_hairpin_th"] = config.max_hairpin_th
            row["max_end_stability"] = config.max_end_stability
        rows.append(row)
    return rows


def write_primers_order(
    designs: list[PrimerPairDesign],
    outdir: Path,
    *,
    include_failed: bool = False,
) -> Path:
    rows: list[dict[str, object]] = []
    for design in designs:
        if not design.is_success and not include_failed:
            continue
        for primer in (design.forward, design.reverse):
            if primer is None:
                continue
            rows.append(
                {
                    "primer_name": primer.name,
                    "sequence_5_to_3": primer.sequence,
                    "direction": primer.direction,
                    "amplicon_id": design.amplicon_id,
                }
            )
    path = tables_dir(outdir) / "primers_order.tsv"
    pd.DataFrame(rows, columns=["primer_name", "sequence_5_to_3", "direction", "amplicon_id"]).to_csv(
        path,
        sep="\t",
        index=False,
    )
    return path


def _oligo_molecular_weight_da(sequence: str) -> float:
    """Approximate ssDNA oligo molecular weight in daltons."""
    base_masses = {
        "A": 313.21,
        "C": 289.18,
        "G": 329.21,
        "T": 304.20,
    }
    average_mass = sum(base_masses.values()) / len(base_masses)
    seq = sequence.upper()
    if not seq:
        return 0.0
    return sum(base_masses.get(base, average_mass) for base in seq) - 61.96


def _snapgene_primer_name(amplicon_id: str, direction: str) -> str:
    set_id = amplicon_id
    if amplicon_id.startswith("Amplicon_"):
        raw_id = amplicon_id.removeprefix("Amplicon_")
        try:
            set_id = str(int(raw_id))
        except ValueError:
            set_id = raw_id
    label = "FWD" if direction == "F" else "REV"
    return f"Primer Set {set_id} - {label}"


def _snapgene_line(primer: PrimerCandidate, primer_name: str | None = None) -> str:
    arrow = "->" if primer.direction == "F" else "<-"
    start = primer.start + 1
    end = primer.end
    return "\t".join(
        [
            primer_name or primer.name,
            primer.sequence,
            f"{primer.length}-mer",
            "",
            f"{round(primer.gc):.0f}% GC",
            f"{_oligo_molecular_weight_da(primer.sequence):.1f} Da",
            f"Binds at: {start} {arrow} {end}",
        ]
    )


def write_snapgene_primers(
    designs: list[PrimerPairDesign],
    outdir: Path,
    *,
    include_failed: bool = False,
) -> Path:
    path = tables_dir(outdir) / "snapgene_primers.txt"
    with path.open("w", encoding="utf-8") as handle:
        for design in designs:
            if not design.is_success and not include_failed:
                continue
            for primer in (design.forward, design.reverse):
                if primer is None:
                    continue
                name = _snapgene_primer_name(design.amplicon_id, primer.direction)
                handle.write(_snapgene_line(primer, name) + "\n")
    return path


def write_amplicons_detailed(
    designs: list[PrimerPairDesign],
    outdir: Path,
    *,
    config: DesignConfig,
    specificity_results: list[PrimerSpecificityResult] | None = None,
) -> Path:
    columns = [
        "amplicon_id",
        "amplicon_start_1based",
        "amplicon_end_1based",
        "amplicon_length",
        "three_prime_terminal_skip_bases",
        "forward_primer_name",
        "forward_sequence_5_to_3",
        "forward_start_1based",
        "forward_end_1based",
        "forward_length",
        "forward_tm",
        "forward_gc",
        "forward_hairpin_tm",
        "forward_homodimer_tm",
        "forward_self_any_tm",
        "forward_self_end_tm",
        "forward_end_stability",
        "forward_target_full_match_count",
        "forward_target_3prime_seed_match_count",
        "forward_target_specificity_status",
        "forward_target_specificity_reasons",
        "forward_duplicate_sequence",
        "reverse_primer_name",
        "reverse_sequence_5_to_3",
        "reverse_start_1based",
        "reverse_end_1based",
        "reverse_length",
        "reverse_tm",
        "reverse_gc",
        "reverse_hairpin_tm",
        "reverse_homodimer_tm",
        "reverse_self_any_tm",
        "reverse_self_end_tm",
        "reverse_end_stability",
        "reverse_target_full_match_count",
        "reverse_target_3prime_seed_match_count",
        "reverse_target_specificity_status",
        "reverse_target_specificity_reasons",
        "reverse_duplicate_sequence",
        "pair_heterodimer_tm",
        "pair_compl_any_tm",
        "pair_compl_end_tm",
        "max_self_any_th",
        "max_self_end_th",
        "max_pair_compl_any_th",
        "max_pair_compl_end_th",
        "max_hairpin_th",
        "max_end_stability",
        "tm_difference",
        "overlap_with_previous_amplicon",
        "constraint_relaxation_used",
        "source",
        "pass_fail_status",
        "notes",
    ]
    path = tables_dir(outdir) / "amplicons_detailed.tsv"
    rows = amplicon_rows(designs, config=config, specificity_results=specificity_results)
    pd.DataFrame(rows, columns=columns).to_csv(path, sep="\t", index=False)
    return path


def write_coverage_summary(summary: CoverageSummary, outdir: Path) -> Path:
    path = tables_dir(outdir) / "coverage_summary.tsv"
    pd.DataFrame([summary]).to_csv(path, sep="\t", index=False)
    return path


def write_settings_used(config: DesignConfig, designs: Iterable[PrimerPairDesign], outdir: Path) -> Path:
    strict_label = f"strict;primer_length={config.preferred_primer_length}"
    relaxations = {
        design.amplicon_id: design.constraint_relaxation_used
        for design in designs
        if design.constraint_relaxation_used != strict_label
    }
    data = config.to_dict()
    data["constraint_relaxations_used_by_amplicon"] = relaxations
    path = config_dir(outdir) / "settings_used.yaml"
    with path.open("w", encoding="utf-8") as handle:
        yaml.safe_dump(data, handle, sort_keys=False)
    return path


def write_target_specificity(results: list[PrimerSpecificityResult], outdir: Path) -> Path:
    path = tables_dir(outdir) / "target_specificity.tsv"
    pd.DataFrame([asdict(result) for result in results]).to_csv(path, sep="\t", index=False)
    return path


def write_pool_outputs(pooling: PoolingResult, outdir: Path) -> tuple[Path, Path, Path]:
    primer_pools = tables_dir(outdir) / "primer_pools.tsv"
    pd.DataFrame([asdict(row) for row in pooling.assignments]).to_csv(primer_pools, sep="\t", index=False)

    pool_summary = tables_dir(outdir) / "pool_summary.tsv"
    summary_rows: list[dict[str, object]] = []
    by_pool: dict[str, list[str]] = {}
    primer_counts: dict[str, int] = {}
    for assignment in pooling.assignments:
        by_pool.setdefault(assignment.pool_id, [])
        if assignment.amplicon_id not in by_pool[assignment.pool_id]:
            by_pool[assignment.pool_id].append(assignment.amplicon_id)
        primer_counts[assignment.pool_id] = primer_counts.get(assignment.pool_id, 0) + 1
    for pool_id in sorted(by_pool):
        summary_rows.append(
            {
                "pool_id": pool_id,
                "amplicon_count": len(by_pool[pool_id]),
                "primer_count": primer_counts.get(pool_id, 0),
                "amplicons": ",".join(by_pool[pool_id]),
            }
        )
    pd.DataFrame(summary_rows).to_csv(pool_summary, sep="\t", index=False)

    pool_interactions = tables_dir(outdir) / "pool_interactions.tsv"
    pd.DataFrame([asdict(row) for row in pooling.interactions]).to_csv(pool_interactions, sep="\t", index=False)
    return primer_pools, pool_summary, pool_interactions


def write_guide_outputs(
    *,
    primer_checks: list[GuidePrimerCheck],
    redesign_records: list[GuidedRedesignRecord],
    outdir: Path,
) -> tuple[Path, Path]:
    guide_check = tables_dir(outdir) / "guide_primer_check.tsv"
    pd.DataFrame([asdict(row) for row in primer_checks]).to_csv(guide_check, sep="\t", index=False)

    redesign_summary = tables_dir(outdir) / "guided_redesign_summary.tsv"
    pd.DataFrame([asdict(row) for row in redesign_records]).to_csv(redesign_summary, sep="\t", index=False)
    return guide_check, redesign_summary


def write_windows_preview(windows: list[AmpliconWindow], outdir: Path) -> Path:
    rows = [
        {
            "amplicon_id": window.amplicon_id,
            "start_1based": window.start + 1,
            "end_1based": window.end,
            "length": window.length,
            "is_first": window.is_first,
            "is_last": window.is_last,
            "notes": window.notes,
        }
        for window in windows
    ]
    path = tables_dir(outdir) / "planned_windows.tsv"
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    return path


def _bed_chrom_name(chrom: str) -> str:
    """Return a BED-safe chromosome name.

    BED is whitespace delimited, so any whitespace in a FASTA record id would
    corrupt the file. Record ids normally have none, but concatenated inputs and
    hand-edited FASTA headers can, so collapse whitespace to underscores.
    """
    name = "_".join(str(chrom).split())
    if not name:
        raise ValueError("BED chromosome name cannot be empty.")
    return name


def write_bed(designs: list[PrimerPairDesign], outdir: Path, *, chrom: str) -> Path:
    """Write amplicon intervals as BED, using the input FASTA record id as chrom."""
    chrom_name = _bed_chrom_name(chrom)
    path = tables_dir(outdir) / "amplicons.bed"
    with path.open("w", encoding="utf-8") as handle:
        for design in designs:
            handle.write(
                "\t".join(
                    [
                        chrom_name,
                        str(design.amplicon_start),
                        str(design.amplicon_end),
                        design.amplicon_id,
                        "0",
                        ".",
                    ]
                )
                + "\n"
            )
    return path


def write_all_outputs(
    *,
    designs: list[PrimerPairDesign],
    summary: CoverageSummary,
    config: DesignConfig,
    outdir: Path,
    target_record_id: str,
    specificity_results: list[PrimerSpecificityResult] | None = None,
    pooling_result: PoolingResult | None = None,
    guide_primer_checks: list[GuidePrimerCheck] | None = None,
    guided_redesign_records: list[GuidedRedesignRecord] | None = None,
) -> None:
    ensure_output_layout(outdir)
    write_primers_order(designs, outdir, include_failed=config.allow_failed_designs)
    write_snapgene_primers(designs, outdir, include_failed=config.allow_failed_designs)
    write_amplicons_detailed(designs, outdir, config=config, specificity_results=specificity_results)
    write_coverage_summary(summary, outdir)
    if specificity_results is not None:
        write_target_specificity(specificity_results, outdir)
    if pooling_result is not None:
        write_pool_outputs(pooling_result, outdir)
    if guide_primer_checks is not None and guided_redesign_records is not None:
        write_guide_outputs(
            primer_checks=guide_primer_checks,
            redesign_records=guided_redesign_records,
            outdir=outdir,
        )
    write_settings_used(config, designs, outdir)
    if config.bed_output:
        write_bed(designs, outdir, chrom=target_record_id)
