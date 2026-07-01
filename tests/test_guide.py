from pathlib import Path

from amplicon_primer_design.cli import run_pipeline
from amplicon_primer_design.config import DesignConfig
from amplicon_primer_design.guide import (
    build_guide_primer_checks,
    parse_snapgene_guide_primer_set,
    resolve_guided_amplicons,
)
from amplicon_primer_design.primer_design import design_guided_primer_pair_for_window
from amplicon_primer_design.primer_qc import reverse_complement


def _loose_config(**kwargs) -> DesignConfig:
    values = {
        "fasta": Path("target.fasta"),
        "target_amplicon_size": 180,
        "min_amplicon_size": 120,
        "max_amplicon_size": 220,
        "end_min_amplicon_size": 80,
        "end_max_amplicon_size": 220,
        "min_coverage": 1,
        "min_primer_length": 18,
        "preferred_primer_length": 20,
        "max_primer_length": 22,
        "relaxed_min_primer_length": 18,
        "relaxed_max_primer_length": 22,
        "min_primer_tm": 0,
        "max_primer_tm": 100,
        "min_primer_gc": 0,
        "max_primer_gc": 100,
        "max_tm_difference": 100,
        "relaxed_max_tm_difference": 100,
        "max_self_any_th": 100,
        "max_self_end_th": 100,
        "max_pair_compl_any_th": 100,
        "max_pair_compl_end_th": 100,
        "max_hairpin_th": 100,
        "max_end_stability": 100,
        "specificity_3prime_seed_length": 10,
        "guide_initial_shift": 10,
        "guide_max_shift": 20,
    }
    values.update(kwargs)
    return DesignConfig(**values)


def _example_target() -> tuple[str, str, str]:
    forward = "ATGCGTACGTTAGCGTACGA"
    reverse_target = "CGATGCTAGTACGATCGTAC"
    filler = "TTAACCGGAT" * 14
    target = forward + filler + reverse_target
    reverse = reverse_complement(reverse_target)
    return target, forward, reverse


def test_snapgene_parser_handles_spacing_commas_and_missing_mate(tmp_path):
    guide_file = tmp_path / "primers.txt"
    guide_file.write_text(
        "\n".join(
            [
                "Primer Set 6- REV\tTTATCCATGGATCACC\t16-mer\t\t44% GC\t4816.2 Da\tBinds at: 2,928 <- 2,943",
                "Primer Set 24 - FWD\tCTCCTGTGAACTTCAATGG\t19-mer\t\t47% GC\t5778.8 Da\tBinds at: 10,455 -> 10,473",
            ]
        ),
        encoding="utf-8",
    )

    guides = parse_snapgene_guide_primer_set(guide_file)

    by_set = {guide.primer_set: guide for guide in guides}
    assert by_set[6].reverse is not None
    assert by_set[6].reverse.start == 2927
    assert by_set[6].reverse.end == 2943
    assert by_set[24].forward is not None
    assert by_set[24].reverse is None


def test_guided_exact_primer_pair_is_kept(tmp_path):
    target, forward, reverse = _example_target()
    guide_file = tmp_path / "primers.txt"
    guide_file.write_text(
        "\n".join(
            [
                f"Primer Set 1 - FWD\t{forward}\t20-mer\t\t50% GC\t0 Da\tBinds at: 1 -> 20",
                f"Primer Set 1 - REV\t{reverse}\t20-mer\t\t50% GC\t0 Da\tBinds at: 161 <- 180",
            ]
        ),
        encoding="utf-8",
    )
    config = _loose_config(guide_primer_set=guide_file)
    guides = parse_snapgene_guide_primer_set(guide_file)
    windows, resolved = resolve_guided_amplicons(guides, target_length=len(target), config=config)

    design = design_guided_primer_pair_for_window(target, windows[0], resolved[0], config)

    assert design.is_success
    assert design.source == "guide_exact"
    assert design.forward.sequence == forward
    assert design.reverse.sequence == reverse


def test_guided_nonmatching_primer_is_rescued_near_coordinate(tmp_path):
    target, _forward, reverse = _example_target()
    old_forward = "AAAAAAAAAAAAAAAAAAAA"
    guide_file = tmp_path / "primers.txt"
    guide_file.write_text(
        "\n".join(
            [
                f"Primer Set 1 - FWD\t{old_forward}\t20-mer\t\t0% GC\t0 Da\tBinds at: 1 -> 20",
                f"Primer Set 1 - REV\t{reverse}\t20-mer\t\t50% GC\t0 Da\tBinds at: 161 <- 180",
            ]
        ),
        encoding="utf-8",
    )
    config = _loose_config(guide_primer_set=guide_file)
    guides = parse_snapgene_guide_primer_set(guide_file)
    windows, resolved = resolve_guided_amplicons(guides, target_length=len(target), config=config)

    checks = build_guide_primer_checks(resolved, target_sequence=target, config=config)
    design = design_guided_primer_pair_for_window(target, windows[0], resolved[0], config)

    forward_check = [row for row in checks if row.direction == "F"][0]
    assert forward_check.status == "needs_redesign"
    assert design.is_success
    assert design.source == "guide_rescue"
    assert design.forward.sequence != old_forward
    assert design.forward.start == 0


def test_guided_windows_repair_small_min_coverage_gap(tmp_path):
    guide_file = tmp_path / "primers.txt"
    rows = [
        "Primer Set 1 - FWD\tATGCGTACGTTAGCGTACGA\t20-mer\t\t50% GC\t0 Da\tBinds at: 1 -> 20",
        "Primer Set 1 - REV\tGTACGATCGTACTAGCATCG\t20-mer\t\t50% GC\t0 Da\tBinds at: 81 <- 100",
        "Primer Set 2 - FWD\tATGCGTACGTTAGCGTACGA\t20-mer\t\t50% GC\t0 Da\tBinds at: 1 -> 20",
        "Primer Set 2 - REV\tGTACGATCGTACTAGCATCG\t20-mer\t\t50% GC\t0 Da\tBinds at: 181 <- 200",
        "Primer Set 3 - FWD\tATGCGTACGTTAGCGTACGA\t20-mer\t\t50% GC\t0 Da\tBinds at: 102 -> 121",
        "Primer Set 3 - REV\tGTACGATCGTACTAGCATCG\t20-mer\t\t50% GC\t0 Da\tBinds at: 281 <- 300",
        "Primer Set 4 - FWD\tATGCGTACGTTAGCGTACGA\t20-mer\t\t50% GC\t0 Da\tBinds at: 201 -> 220",
        "Primer Set 4 - REV\tGTACGATCGTACTAGCATCG\t20-mer\t\t50% GC\t0 Da\tBinds at: 281 <- 300",
    ]
    guide_file.write_text("\n".join(rows), encoding="utf-8")
    config = _loose_config(
        guide_primer_set=guide_file,
        target_amplicon_size=100,
        min_amplicon_size=80,
        max_amplicon_size=220,
        end_max_amplicon_size=220,
        min_coverage=2,
        guide_max_shift=10,
    )

    guides = parse_snapgene_guide_primer_set(guide_file)
    windows, resolved = resolve_guided_amplicons(guides, target_length=300, config=config)

    coverage_at_gap = sum(1 for window in windows if window.start <= 100 < window.end)
    assert coverage_at_gap == 2
    assert (
        "guide_window_coverage_repaired_end=101" in windows[0].notes
        or "guide_window_coverage_repaired_start=101" in windows[2].notes
    )
    assert resolved[0].reverse_anchor_end == 101 or resolved[2].forward_anchor_start == 100


def test_guided_pipeline_writes_diagnostic_outputs(tmp_path):
    target, forward, reverse = _example_target()
    fasta = tmp_path / "target.fasta"
    fasta.write_text(f">target\n{target}\n", encoding="utf-8")
    guide_file = tmp_path / "primers.txt"
    guide_file.write_text(
        "\n".join(
            [
                f"Primer Set 1 - FWD\t{forward}\t20-mer\t\t50% GC\t0 Da\tBinds at: 1 -> 20",
                f"Primer Set 1 - REV\t{reverse}\t20-mer\t\t50% GC\t0 Da\tBinds at: 161 <- 180",
            ]
        ),
        encoding="utf-8",
    )
    outdir = tmp_path / "out"
    config = _loose_config(fasta=fasta, guide_primer_set=guide_file, outdir=outdir)

    assert run_pipeline(config) == 0
    assert (outdir / "tables" / "guide_primer_check.tsv").is_file()
    assert (outdir / "tables" / "guided_redesign_summary.tsv").is_file()
    assert (outdir / "tables" / "primers_order.tsv").is_file()
