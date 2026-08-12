# Tiling Amplicon Primer Design

[![CI](https://github.com/aleponce4/tiling-amplicon-primer-design/actions/workflows/ci.yml/badge.svg)](https://github.com/aleponce4/tiling-amplicon-primer-design/actions/workflows/ci.yml)

Python CLI for tiled amplicon primer design across small viral genomes. The defaults and the test suite target genomes in roughly the 5-30 kb range; nothing in the pipeline is organism-specific, but larger or repeat-rich genomes have not been tested.

The tool parses a target sequence, plans overlapping amplicon windows for specified theoretical coverage, designs candidate primers with Primer3, performs thermodynamic QC and target specificity checks, assigns non-conflicting primer pools, and exports order tables, BED files, and summary plots.

## Setup

```bash
micromamba env create -f environment.yml
micromamba activate amplicon-primer-design
pip install -e .
```

Alternatively, standard `mamba` or `conda` can be used.

## Usage

Run design with a configuration file:

```bash
amplicon-primer-design --config examples/example_config.yaml
```

Run directly from CLI flags:

```bash
amplicon-primer-design \
  --fasta examples/example_target.fasta \
  --num-amplicons 25 \
  --outdir runs/example_run \
  --bed-output
```

Dry-run window planning without primer design:

```bash
amplicon-primer-design --config examples/example_config.yaml --dry-run-windows-only
```

Use an existing primer set as a coordinate guide:

```bash
amplicon-primer-design \
  --config examples/example_config.yaml \
  --guide-primer-set examples/example_primer_set.txt \
  --outdir runs/guided_example
```

In guide mode, existing primers are preserved if they exact-bind uniquely and pass QC checks. Otherwise, localized redesign is performed near guide coordinates.

## Default Parameters (`lab_tiled_1kb` preset)

- **Target amplicon size**: ~1,000 bp (850–1,150 bp range)
- **Target coverage**: 2x per-base theoretical coverage
- **Primer length**: 19 nt preferred (16–23 nt range, relaxing to 15–24 nt when a window is hard to prime)
- **Thermodynamics**: Primer3 / `primer3-py` for Tm calculation (55–65 °C allowed, 58–62 °C optimal) and hairpin/dimer checks
- **Target specificity**: Exact matching and 3'-seed multi-binding checks against the input FASTA sequence
- **Multiplex pooling**: 4 initial pools (expanded up to 5 or 6 pools if cross-dimer conflicts arise)
- **Terminal rescue**: Bounded 3'-terminal rescue allowing up to 120 bp upstream shift for the final reverse primer when the target end is unprimeable

## Architecture & Data Flow

```text
[ Input FASTA ] ──> [ fasta.py: Sequence Parsing & Validation ]
                           │
                           ▼
                 [ windows.py: Amplicon Window Planning ]
                           │
                           ▼
                 [ primer_design.py: Primer3 Search & 3'-Terminal Rescue ]
                           │
                           ▼
                 [ primer_qc.py & specificity.py: Tm / GC / Seed Checks ]
                           │
                           ▼
                 [ pooling.py: Interaction Graph & Multiplex Pool Assignment ]
                           │
                           ▼
                 [ output.py & plotting.py: TSV, BED & Matplotlib Visualizations ]
```

### Core Module Breakdown

- `config.py`: Preset management (`lab_tiled_1kb`), YAML configuration parsing, and parameter validation.
- `fasta.py`: FASTA file reading, sequence concatenation, and IUPAC base validation.
- `windows.py`: Calculates amplicon target sizes, tile overlaps, and per-lane window distributions.
- `primer_design.py`: Wraps `primer3-py` to generate candidate pairs per window with terminal rescue logic.
- `primer_qc.py` & `specificity.py`: Evaluates thermodynamic properties and screens for multi-binding off-targets within the sequence.
- `pooling.py`: Constructs primer interaction graphs and allocates non-interfering primers into multiplex pools.
- `output.py` & `plotting.py`: Generates structured order TSVs, SnapGene primer files, BED tracks, settings records, and summary plots.

## Coordinate Conventions

- **TSV Tables & SnapGene Outputs**: Use **1-based inclusive** coordinates (`start`, `end`).
- **BED Output (`amplicons.bed`)**: Uses standard **0-based half-open** coordinates (`chrom`, `chromStart`, `chromEnd`).

## Main Outputs

![Tiled Amplicon Design Overview](docs/images/design_overview.png)

Outputs are saved under the specified run directory:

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

## Testing & Quality Assurance

Install the development extras, then run the test suite and the linter:

```bash
pip install -e ".[dev]"
pytest
ruff check .
```

The ruff rules live in `pyproject.toml`, so a local `ruff check .` enforces exactly what CI enforces.

The test suite includes:
- Unit tests covering configuration, window allocation, FASTA parsing, thermodynamic QC, pooling, and specificity checks.
- Integration tests executing full end-to-end design runs on reference sequences.

## Documentation

- [Design notes](docs/design-notes.md): what the tool does, the window-planning algorithm, QC and final validation, the pooling strategy, and why the default parameters are what they are.
- [Future improvements](docs/future_improvements.md): ideas that are not implemented.
- [Known issues](docs/known_issues.md): reproducible bugs and their status.

## Limitations

- Primer evaluation is computational. Wet-lab performance (e.g., amplification efficiency, reaction kinetics) requires experimental validation.
- Target specificity screening is limited to the provided input FASTA. External host background screening (e.g., human genome off-target binding) is not performed by this package.
- Only small viral genomes have been tested. Larger, repetitive, or highly polymorphic targets may need different presets and are not covered by the test suite.

## Credits

Primer design and all thermodynamic calculations are performed by [Primer3](https://primer3.org/) through the [`primer3-py`](https://github.com/libnano/primer3-py) bindings. This package plans windows, applies QC, pools, and reports; Primer3 does the primer search itself.

> Untergasser A, Cutcutache I, Koressaar T, Ye J, Faircloth BC, Remm M, Rozen SG. Primer3 — new capabilities and interfaces. *Nucleic Acids Research* 2012;40(15):e115.

FASTA parsing uses [Biopython](https://biopython.org/).

## License

Released under the MIT License. See [LICENSE](LICENSE).
