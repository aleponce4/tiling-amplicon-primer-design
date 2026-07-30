from pathlib import Path
import pandas as pd
import pytest

from amplicon_primer_design.config import build_config
from amplicon_primer_design.cli import run_pipeline


def test_full_pipeline_integration_run(tmp_path: Path):
    """End-to-end integration test verifying complete pipeline execution and output schemas."""
    example_fasta = Path("examples/example_target.fasta")
    assert example_fasta.exists(), "Example target FASTA must exist for integration testing"

    out_dir = tmp_path / "integration_run"
    config = build_config(
        overrides={
            "fasta": example_fasta,
            "num_amplicons": 25,
            "outdir": out_dir,
            "bed_output": True,
        }
    )

    exit_code = run_pipeline(config, verbose=False)
    assert exit_code == 0, "Pipeline run should exit with 0"

    # Verify expected file layout
    tables_dir = out_dir / "tables"
    plots_dir = out_dir / "plots"
    logs_dir = out_dir / "logs"
    config_dir = out_dir / "config"

    assert (tables_dir / "primers_order.tsv").is_file()
    assert (tables_dir / "snapgene_primers.txt").is_file()
    assert (tables_dir / "amplicons_detailed.tsv").is_file()
    assert (tables_dir / "coverage_summary.tsv").is_file()
    assert (tables_dir / "primer_pools.tsv").is_file()
    assert (tables_dir / "amplicons.bed").is_file()

    assert (plots_dir / "design_overview.png").is_file()
    assert (plots_dir / "design_overview.pdf").is_file()
    assert (logs_dir / "run.log").is_file()
    assert (config_dir / "settings_used.yaml").is_file()

    # Validate output schema & row counts
    df_order = pd.read_csv(tables_dir / "primers_order.tsv", sep="\t")
    required_cols = {"primer_name", "sequence_5_to_3", "direction", "amplicon_id"}
    assert required_cols.issubset(set(df_order.columns))
    assert 45 <= len(df_order) <= 50  # 25 amplicons x 2 primers (with potential terminal primer reuse)

    df_pools = pd.read_csv(tables_dir / "primer_pools.tsv", sep="\t")
    assert "pool_id" in df_pools.columns
    assert df_pools["pool_id"].nunique() >= 1

    # Verify SnapGene format lines
    snapgene_text = (tables_dir / "snapgene_primers.txt").read_text(encoding="utf-8")
    assert "Primer Set 1 - FWD" in snapgene_text
    assert "Primer Set 1 - REV" in snapgene_text
