from __future__ import annotations

import logging
from pathlib import Path
from typing import Optional, Tuple

import typer

from .config import ConfigError, DesignConfig, build_config, load_config_file
from .coverage import CoverageSummary, compute_coverage
from .fasta import FastaError, load_target_sequence
from .guide import (
    build_guide_primer_checks,
    build_guided_redesign_records,
    parse_guide_primer_set,
    resolve_guided_amplicons,
)
from .output import (
    ensure_output_layout,
    logs_dir,
    write_all_outputs,
    write_bed,
    write_settings_used,
    write_windows_preview,
)
from .plotting import plot_design_overview
from .pooling import PoolingResult, assign_primer_pools
from .primer_design import (
    PrimerPairDesign,
    apply_terminal_primer_reuse,
    design_guided_primer_pair_for_window,
    design_primer_pair_for_window,
)
from .validation import validate_final_designs
from .windows import AmpliconWindow, plan_amplicon_windows

app = typer.Typer(add_completion=False, help="Design tiled amplicon primer pairs across one target sequence.")


def _setup_logging(outdir: Path, verbose: bool = False) -> logging.Logger:
    ensure_output_layout(outdir)
    logger = logging.getLogger("amplicon_primer_design")
    logger.setLevel(logging.DEBUG if verbose else logging.INFO)
    logger.handlers.clear()
    formatter = logging.Formatter("%(asctime)s %(levelname)s %(message)s")

    file_handler = logging.FileHandler(logs_dir(outdir) / "run.log", mode="w", encoding="utf-8")
    file_handler.setFormatter(formatter)
    file_handler.setLevel(logging.DEBUG)
    logger.addHandler(file_handler)

    stream_handler = logging.StreamHandler()
    stream_handler.setFormatter(logging.Formatter("%(levelname)s %(message)s"))
    stream_handler.setLevel(logging.DEBUG if verbose else logging.INFO)
    logger.addHandler(stream_handler)
    return logger


def _successful_intervals(designs: list[PrimerPairDesign]) -> list[tuple[int, int]]:
    return [design.interval for design in designs if design.is_success]


def _coverage_metric(summary: CoverageSummary, failed_count: int, requested_min_coverage: int) -> tuple[float, ...]:
    min_shortfall = max(0, requested_min_coverage - summary.min_coverage)
    return (
        float(failed_count),
        float(summary.number_uncovered_bases),
        float(min_shortfall),
        float(summary.coverage_cv),
        float(summary.max_coverage - summary.min_coverage),
    )


def _make_refined_window(
    window: AmpliconWindow,
    *,
    target_length: int,
    focus_position: int | None,
    config: DesignConfig,
) -> AmpliconWindow:
    length = min(target_length, max(window.length, config.target_amplicon_size, config.max_amplicon_size))
    if window.is_first:
        start = 0
    elif window.is_last:
        start = max(0, target_length - length)
    elif focus_position is not None:
        start = int(round(focus_position - (length / 2)))
        start = max(0, min(target_length - length, start))
    else:
        start = int(round(window.center - (length / 2)))
        start = max(0, min(target_length - length, start))
    end = min(target_length, start + length)
    return AmpliconWindow(
        amplicon_id=window.amplicon_id,
        index=window.index,
        start=start,
        end=end,
        target_start=start,
        target_end=end,
        target_size=end - start,
        is_first=window.is_first,
        is_last=window.is_last,
        notes="refinement_pass",
    )


def _lowest_coverage_position(coverage_values) -> int | None:
    if len(coverage_values) == 0:
        return None
    min_value = coverage_values.min()
    positions = [int(idx) for idx, value in enumerate(coverage_values) if value == min_value]
    if not positions:
        return None
    return positions[len(positions) // 2]


def _refine_designs_once(
    *,
    target_sequence: str,
    windows: list[AmpliconWindow],
    designs: list[PrimerPairDesign],
    config: DesignConfig,
    logger: logging.Logger,
) -> list[PrimerPairDesign]:
    intervals = _successful_intervals(designs)
    coverage_values, summary = compute_coverage(
        len(target_sequence),
        intervals,
        target_amplicon_size=config.target_amplicon_size,
    )
    failed_count = sum(1 for design in designs if not design.is_success)
    if (
        failed_count == 0
        and summary.min_coverage >= config.min_coverage
        and summary.coverage_cv <= config.max_coverage_cv
    ):
        return designs

    logger.info(
        "Starting one refinement pass: failed_amplicons=%s min_coverage=%s coverage_cv=%.4f",
        failed_count,
        summary.min_coverage,
        summary.coverage_cv,
    )
    best_designs = list(designs)
    best_metric = _coverage_metric(summary, failed_count, config.min_coverage)
    low_position = _lowest_coverage_position(coverage_values)

    target_indices = [i for i, design in enumerate(designs) if not design.is_success]
    if not target_indices and low_position is not None:
        target_indices = [min(range(len(windows)), key=lambda idx: abs(windows[idx].center - low_position))]

    for idx in target_indices[: max(1, min(3, len(target_indices)))]:
        used = {
            primer.sequence
            for j, design in enumerate(best_designs)
            if j != idx and design.is_success
            for primer in (design.forward, design.reverse)
            if primer is not None
        }
        refined_window = _make_refined_window(
            windows[idx],
            target_length=len(target_sequence),
            focus_position=low_position,
            config=config,
        )
        logger.info("%s: refinement window %s-%s", refined_window.amplicon_id, refined_window.start + 1, refined_window.end)
        refined_design = design_primer_pair_for_window(
            target_sequence,
            refined_window,
            config,
            used_sequences=used,
            logger=logger,
        )
        trial_designs = list(best_designs)
        trial_designs[idx] = refined_design
        trial_intervals = _successful_intervals(trial_designs)
        _trial_cov, trial_summary = compute_coverage(
            len(target_sequence),
            trial_intervals,
            target_amplicon_size=config.target_amplicon_size,
        )
        trial_failed = sum(1 for design in trial_designs if not design.is_success)
        trial_metric = _coverage_metric(trial_summary, trial_failed, config.min_coverage)
        if trial_metric < best_metric:
            logger.info("%s: refinement accepted", refined_window.amplicon_id)
            best_designs = trial_designs
            best_metric = trial_metric
        else:
            logger.info("%s: refinement did not improve coverage/failure metric", refined_window.amplicon_id)

    return best_designs


def run_pipeline(config: DesignConfig, *, verbose: bool = False) -> int:
    ensure_output_layout(config.outdir)
    logger = _setup_logging(config.outdir, verbose=verbose)
    logger.info("Starting tiled amplicon primer design")
    logger.info("Output directory: %s", config.outdir)

    target = load_target_sequence(
        config.fasta,
        record_id=config.record_id,
        concatenate_records=config.concatenate_records,
    )
    resolved_guides = None
    guide_primer_checks = None
    if config.guide_primer_set is not None:
        guide_amplicons = parse_guide_primer_set(config.guide_primer_set, config.guide_primer_format)
        config.num_amplicons = len(guide_amplicons)
        config.settings_notes.append(
            f"guided mode: num_amplicons set from guide_primer_set ({config.num_amplicons} primer sets)"
        )
    config.resolve_for_target_length(target.length)
    config.validate(target_length=target.length)
    logger.info("Loaded target %s (%s bp)", target.record_id, target.length)
    logger.info(
        "Using preset=%s target_amplicon_size=%s allowed_amplicon_size_range=%s-%s min_coverage=%sx",
        config.preset,
        config.target_amplicon_size,
        config.min_amplicon_size,
        config.max_amplicon_size,
        config.min_coverage,
    )
    if len(target.source_records) > 1:
        logger.info("Concatenated FASTA records in input order: %s", ", ".join(target.source_records))
        logger.info(target.description)

    if config.guide_primer_set is not None:
        windows, resolved_guides = resolve_guided_amplicons(
            guide_amplicons,
            target_length=target.length,
            config=config,
        )
        guide_primer_checks = build_guide_primer_checks(
            resolved_guides,
            target_sequence=target.sequence,
            config=config,
        )
        logger.info(
            "Guided mode loaded %s primer set(s) from %s",
            len(resolved_guides),
            config.guide_primer_set,
        )
        for check in guide_primer_checks:
            logger.info(
                "Guide check set=%s direction=%s status=%s exact_matches=%s seed_matches=%s",
                check.primer_set,
                check.direction,
                check.status,
                check.old_exact_match_count,
                check.old_3prime_seed_match_count,
            )
    else:
        windows = plan_amplicon_windows(target.length, config)
    logger.info("Planned %s amplicon windows", len(windows))
    write_windows_preview(windows, config.outdir)

    if config.dry_run_windows_only:
        logger.info("Dry-run requested; writing planned windows only.")
        write_settings_used(config, [], config.outdir)
        if config.bed_output:
            preview_designs = [
                PrimerPairDesign(
                    amplicon_id=window.amplicon_id,
                    window=window,
                    forward=None,
                    reverse=None,
                    amplicon_start=window.start,
                    amplicon_end=window.end,
                    amplicon_length=window.length,
                    pair_heterodimer_tm=0.0,
                    tm_difference=0.0,
                    score=0.0,
                    constraint_relaxation_used="dry_run_windows_only",
                    status="planned",
                    notes=window.notes,
                    source="window_planner",
                )
                for window in windows
            ]
            write_bed(preview_designs, config.outdir)
        return 0

    designs: list[PrimerPairDesign] = []
    used_sequences: set[str] = set()
    guide_by_amplicon = {guide.amplicon_id: guide for guide in (resolved_guides or [])}
    for window in windows:
        if window.amplicon_id in guide_by_amplicon:
            design = design_guided_primer_pair_for_window(
                target.sequence,
                window,
                guide_by_amplicon[window.amplicon_id],
                config,
                used_sequences=used_sequences,
                logger=logger,
            )
        else:
            design = design_primer_pair_for_window(
                target.sequence,
                window,
                config,
                used_sequences=used_sequences,
                logger=logger,
            )
        designs.append(design)
        if design.is_success and design.forward is not None and design.reverse is not None:
            used_sequences.add(design.forward.sequence)
            used_sequences.add(design.reverse.sequence)
        elif design.is_success:
            logger.warning("%s marked pass without both primers; final validation will fail it.", design.amplicon_id)

    if resolved_guides is None:
        designs = _refine_designs_once(
            target_sequence=target.sequence,
            windows=windows,
            designs=designs,
            config=config,
            logger=logger,
        )
    designs = apply_terminal_primer_reuse(
        designs,
        config=config,
        target_length=target.length,
        logger=logger,
    )

    final_validation = validate_final_designs(
        designs,
        target_sequence=target.sequence,
        config=config,
    )
    designs = final_validation.designs
    coverage_values = final_validation.coverage_values
    summary = final_validation.coverage_summary

    pooling_result: PoolingResult | None = None
    if not final_validation.global_failures:
        pooling_result = assign_primer_pools(designs, config)
        if pooling_result.is_pass:
            logger.info("Assigned primers to %s pool(s)", pooling_result.pool_count)
        else:
            logger.error("Primer pooling failed with %s unresolved conflict(s)", len(pooling_result.unresolved_conflicts))
            for conflict in pooling_result.unresolved_conflicts[:20]:
                logger.error("Unresolved pool conflict: %s", conflict)

    guided_redesign_records = None
    if resolved_guides is not None and guide_primer_checks is not None:
        guided_redesign_records = build_guided_redesign_records(
            resolved_guides,
            designs,
            guide_primer_checks,
        )

    write_all_outputs(
        designs=designs,
        summary=summary,
        config=config,
        outdir=config.outdir,
        specificity_results=final_validation.specificity_results,
        pooling_result=pooling_result,
        guide_primer_checks=guide_primer_checks,
        guided_redesign_records=guided_redesign_records,
    )
    plot_design_overview(designs, coverage_values, target_length=target.length, outdir=config.outdir)

    failed = [design for design in designs if not design.is_success]
    logger.info(
        "Final coverage: min=%s effective_min=%s max=%s mean=%.4f cv=%.4f uncovered=%s effective_uncovered=%s allowed_3prime_skip=%s",
        summary.min_coverage,
        summary.effective_min_coverage,
        summary.max_coverage,
        summary.mean_coverage,
        summary.coverage_cv,
        summary.number_uncovered_bases,
        summary.effective_number_uncovered_bases,
        summary.allowed_3prime_terminal_skip_bases,
    )
    if summary.effective_min_coverage < config.min_coverage:
        logger.error(
            "Minimum coverage target not met: observed %s, requested %s",
            summary.effective_min_coverage,
            config.min_coverage,
        )
    if failed:
        logger.error("%s amplicon design(s) failed.", len(failed))
        for design in failed:
            logger.error("%s failed: %s", design.amplicon_id, design.notes)
    if final_validation.global_failures:
        for reason in final_validation.global_failures:
            logger.error("Final validation failed: %s", reason)
    if failed and not config.allow_failed_designs:
        logger.error("Outputs were written, but exiting nonzero because failed designs are not allowed.")
        return 2
    if summary.effective_min_coverage < config.min_coverage:
        return 3
    if final_validation.global_failures:
        return 4
    if pooling_result is not None and not pooling_result.is_pass:
        return 5
    logger.info("Design complete")
    return 0


@app.command()
def main(
    fasta: Optional[Path] = typer.Option(None, "--fasta", help="Input FASTA containing one target sequence."),
    config_file: Optional[Path] = typer.Option(None, "--config", help="YAML config file."),
    preset: Optional[str] = typer.Option(None, "--preset", help="Preset name. Default: lab_tiled_1kb."),
    record_id: Optional[str] = typer.Option(None, "--record-id", help="FASTA record id to use when input has multiple records."),
    concatenate_records: Optional[bool] = typer.Option(None, "--concatenate-records/--no-concatenate-records", help="Concatenate multiple FASTA records in input order when --record-id is not set."),
    num_amplicons: Optional[int] = typer.Option(None, "--num-amplicons", help="Number of primer pairs / amplicons."),
    target_amplicon_size: Optional[str] = typer.Option(None, "--target-amplicon-size", help="Target amplicon size in bp, or 'auto'."),
    fallback_target_amplicon_size: Optional[int] = typer.Option(None, "--fallback-target-amplicon-size", help="Practical size used when auto target sizing is near this value."),
    amplicon_size_range: Optional[Tuple[int, int]] = typer.Option(None, "--amplicon-size-range", help="Allowed amplicon size range: MIN MAX."),
    end_amplicon_size_range: Optional[Tuple[int, int]] = typer.Option(None, "--end-amplicon-size-range", help="Terminal rescue amplicon size range: MIN MAX."),
    primer_length_range: Optional[Tuple[int, int]] = typer.Option(None, "--primer-length-range", help="Allowed primer length range: MIN MAX."),
    preferred_primer_length: Optional[int] = typer.Option(None, "--preferred-primer-length", help="Preferred primer length."),
    primer_tm_range: Optional[Tuple[float, float]] = typer.Option(None, "--primer-tm-range", help="Allowed primer Tm range: MIN MAX."),
    optimal_primer_tm: Optional[Tuple[float, float]] = typer.Option(None, "--optimal-primer-tm", help="Optimal primer Tm range: MIN MAX."),
    max_tm_difference: Optional[float] = typer.Option(None, "--max-tm-difference", help="Maximum forward/reverse Tm difference."),
    primer_gc_range: Optional[Tuple[float, float]] = typer.Option(None, "--primer-gc-range", help="Allowed primer GC range: MIN MAX."),
    max_homopolymer_length: Optional[int] = typer.Option(None, "--max-homopolymer-length", help="Maximum allowed homopolymer run."),
    min_amplicon_overlap: Optional[int] = typer.Option(None, "--min-amplicon-overlap", help="Minimum overlap between neighboring amplicons."),
    min_coverage: Optional[int] = typer.Option(None, "--min-coverage", help="Minimum per-base theoretical amplicon coverage."),
    allow_3prime_terminal_skip: Optional[bool] = typer.Option(None, "--allow-3prime-terminal-skip/--no-allow-3prime-terminal-skip", help="Allow bounded upstream movement of the final reverse primer when the true 3-prime end is unprimeable."),
    max_3prime_terminal_skip: Optional[int] = typer.Option(None, "--max-3prime-terminal-skip", help="Maximum uncovered 3-prime tail allowed during terminal rescue."),
    guide_primer_set: Optional[Path] = typer.Option(None, "--guide-primer-set", help="Existing SnapGene-style primer set to use as a coordinate guide."),
    guide_primer_format: Optional[str] = typer.Option(None, "--guide-primer-format", help="Guide primer set format. Currently: snapgene."),
    guide_max_shift: Optional[int] = typer.Option(None, "--guide-max-shift", help="Maximum allowed primer movement from guide coordinates."),
    guide_initial_shift: Optional[int] = typer.Option(None, "--guide-initial-shift", help="First local rescue radius around guide coordinates."),
    guide_keep_valid_exact: Optional[bool] = typer.Option(None, "--guide-keep-valid-exact/--no-guide-keep-valid-exact", help="Keep old primers only when they exact-bind uniquely and pass QC."),
    outdir: Optional[Path] = typer.Option(None, "--outdir", help="Output directory."),
    allow_ambiguous_primers: Optional[bool] = typer.Option(None, "--allow-ambiguous-primers/--no-allow-ambiguous-primers", help="Allow IUPAC ambiguity codes in primers."),
    allow_failed_designs: Optional[bool] = typer.Option(None, "--allow-failed-designs/--no-allow-failed-designs", help="Write failed primers to primers_order.tsv and exit zero if designs fail."),
    bed_output: Optional[bool] = typer.Option(None, "--bed-output/--no-bed-output", help="Write amplicons.bed."),
    dry_run_windows_only: Optional[bool] = typer.Option(None, "--dry-run-windows-only/--no-dry-run-windows-only", help="Only plan windows; skip primer design."),
    verbose: bool = typer.Option(False, "--verbose", help="Print debug-level runtime details."),
) -> None:
    file_data = load_config_file(config_file) if config_file else None
    overrides = {
        "preset": preset,
        "fasta": fasta,
        "record_id": record_id,
        "concatenate_records": concatenate_records,
        "num_amplicons": num_amplicons,
        "target_amplicon_size": target_amplicon_size,
        "fallback_target_amplicon_size": fallback_target_amplicon_size,
        "amplicon_size_range": amplicon_size_range,
        "end_amplicon_size_range": end_amplicon_size_range,
        "primer_length_range": primer_length_range,
        "preferred_primer_length": preferred_primer_length,
        "primer_tm_range": primer_tm_range,
        "optimal_primer_tm": optimal_primer_tm,
        "max_tm_difference": max_tm_difference,
        "primer_gc_range": primer_gc_range,
        "max_homopolymer_length": max_homopolymer_length,
        "min_amplicon_overlap": min_amplicon_overlap,
        "min_coverage": min_coverage,
        "allow_3prime_terminal_skip": allow_3prime_terminal_skip,
        "max_3prime_terminal_skip": max_3prime_terminal_skip,
        "guide_primer_set": guide_primer_set,
        "guide_primer_format": guide_primer_format,
        "guide_max_shift": guide_max_shift,
        "guide_initial_shift": guide_initial_shift,
        "guide_keep_valid_exact": guide_keep_valid_exact,
        "outdir": outdir,
        "allow_ambiguous_primers": allow_ambiguous_primers,
        "allow_failed_designs": allow_failed_designs,
        "bed_output": bed_output,
        "dry_run_windows_only": dry_run_windows_only,
    }
    try:
        design_config = build_config(file_data=file_data, overrides=overrides)
        code = run_pipeline(design_config, verbose=verbose)
    except (ConfigError, FastaError) as exc:
        typer.echo(f"ERROR: {exc}", err=True)
        raise typer.Exit(1) from exc
    except RuntimeError as exc:
        typer.echo(f"ERROR: {exc}", err=True)
        raise typer.Exit(1) from exc
    raise typer.Exit(code)


if __name__ == "__main__":
    app()
