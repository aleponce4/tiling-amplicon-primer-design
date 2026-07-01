# Tiling Amplicon Primer Design

Small Python CLI for tiled amplicon primer design.

It takes one FASTA target, plans tiled amplicons, designs primers with Primer3, checks basic primer QC/specificity against the target, assigns primer pools, and writes order tables plus plots.

## Setup

```bash
micromamba env create -f environment.yml
micromamba activate amplicon-primer-design
pip install -e .
```

`mamba` works too.

## Run

```bash
amplicon-primer-design --config examples/example_config.yaml
```

Or:

```bash
amplicon-primer-design \
  --fasta examples/example_target.fasta \
  --num-amplicons 25 \
  --outdir runs/example_run \
  --bed-output
```

Dry-run windows only:

```bash
amplicon-primer-design --config examples/example_config.yaml --dry-run-windows-only
```

Use an old SnapGene-style primer set as a coordinate guide:

```bash
amplicon-primer-design \
  --config examples/example_config.yaml \
  --guide-primer-set examples/example_primer_set.txt \
  --outdir runs/guided_example
```

In guide mode, old primers are kept only if they exact-bind uniquely and pass QC. Otherwise the tool redesigns nearby.

## Defaults I Usually Want

- Preset: `lab_tiled_1kb`
- Amplicons around 1 kb
- About 2x theoretical coverage
- Primer length around 19 nt
- Primer3 / primer3-py for Tm and thermodynamic checks
- Target specificity checked against the input FASTA
- Primer pools: 4 first, then 5 or 6 if needed
- 3-prime terminal rescue can move the last reverse primer upstream by up to 120 bp if the true end is not primeable

The 3-prime rescue does not amplify the skipped tail. The output reports the skipped bases.

## Main Outputs

Outputs are written under the selected run directory:

```text
tables/
  primers_order.tsv
  snapgene_primers.txt
  amplicons_detailed.tsv
  coverage_summary.tsv
  target_specificity.tsv
  primer_pools.tsv
  pool_summary.tsv
  pool_interactions.tsv
  guide_primer_check.tsv
  guided_redesign_summary.tsv
plots/
  design_overview.png
  design_overview.pdf
config/
  settings_used.yaml
logs/
  run.log
```

`snapgene_primers.txt` uses names like:

```text
Primer Set 1 - FWD
Primer Set 1 - REV
```

## Notes

- Coordinates in TSV/SnapGene-style output are 1-based.
- BED output is 0-based half-open.
- Primer quality is computational only. It does not guarantee wet-lab performance.
- Off-target specificity outside the provided FASTA is not checked yet.

## Tests

```bash
pytest
```
