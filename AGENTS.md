# AGENTS.md

## Project purpose

General-purpose tiled amplicon primer design pipeline. The tool takes one target DNA sequence and designs tiled amplicons across the full sequence.

Do not hard-code organism-specific assumptions.

## Defaults

- Default preset is `lab_tiled_1kb`
- 25 primer pairs
- target amplicon size is `auto`, normally resolving near 1000 bp
- 850-1150 bp allowed amplicon range
- 400-1150 bp terminal rescue range
- 16-23 nt primer length
- preferred primer length 19 nt
- relaxed primer length 15-24 nt
- 55-65 deg C primer Tm
- optimal primer Tm 58-62 deg C
- 35-67% allowed GC, 45-60% preferred GC
- first and last bases must be covered
- default minimum per-base theoretical coverage is 2x, including the ends
- exception: the 3-prime terminal reverse primer may shift upstream by at most 120 bp when the true terminal tail is unprimeable; report skipped bases explicitly
- multiple FASTA records are concatenated in input order by default unless `--record-id` is provided
- duplicate terminal primers are allowed and flagged in detailed output
- Primer3 thermodynamic end-complementarity and chemistry settings are part of design and final QC
- exact target-specificity scanning is enabled against the provided target
- primer pooling tries 4, then 5, then 6 pools
- guided redesign mode can use a SnapGene-style primer list as a coordinate guide; old primers are not locked unless they exact-bind uniquely and pass QC

Use Primer3 / primer3-py for primer design and thermodynamic checks. Use Biopython only for FASTA parsing and sequence handling if useful.

## Design notes

Keep the pipeline modular:
1. parse FASTA,
2. validate settings,
3. plan amplicon windows,
4. design primers,
5. score/QC primers,
6. perform final validation on actual primer-defined amplicons,
7. evaluate coverage and target specificity,
8. assign primer pools,
9. plot,
10. write outputs.

Do not silently relax constraints. If constraints are relaxed, record that in the detailed output and log.

Use 1-based coordinates in user-facing outputs. Reverse primers must be reported 5-prime to 3-prime as the sequence to order.

The current relaxation order is: move local binding sites, relax primer length to 15-24 nt, widen Tm tolerance, widen pair Tm difference, allow shorter terminal amplicons for end rescue, then allow bounded 3-prime terminal reverse-primer shift if configured.

Guided redesign uses primer set numbers and binding coordinates from `--guide-primer-set`. It tries exact-valid old primers first, then local rescue radii of 0, initial shift, double initial shift, and max shift. It may make small pre-design boundary repairs when the guide intervals themselves miss requested coverage.

Final outputs must be based on post-reuse/post-refinement validation. If a terminal primer is reused or any primer is swapped later, rerun amplicon size, primer QC, target specificity, duplicate policy, pair thermodynamics, and coverage validation before writing final results.

Do not hide 3-prime terminal skips. Full-target coverage should still show the skipped tail as uncovered. Pass/fail can use `effective_min_coverage` only for the configured bounded 3-prime terminal skip exception.

Use hard-vs-soft config names consistently. `require_*` and `allow_*` settings must be enforced as hard rules. Preference-only behavior should use `prefer_*` or `penalize_*`.

## Expected outputs

- `primers_order.tsv`
- `snapgene_primers.txt`
- `amplicons_detailed.tsv`
- `coverage_summary.tsv`
- `target_specificity.tsv`
- `primer_pools.tsv`
- `pool_summary.tsv`
- `pool_interactions.tsv`
- `guide_primer_check.tsv` for guided runs
- `guided_redesign_summary.tsv` for guided runs
- `design_overview.png/.pdf`
- `settings_used.yaml`
- `run.log`

Run outputs are organized into `tables/`, `plots/`, `config/`, and `logs/` under the chosen output directory.

## Known limitations

Computational primer quality does not guarantee wet-lab success. Specificity is only checked against the provided target unless an off-target module is added. Pooling is an in-silico risk screen for 4-6 pools and does not replace empirical multiplex optimization.

## Future improvements

Record ideas here, such as off-target checking, full all-set dimer reporting, GFF3/GenBank output, HTML plots, config-only mode, expanded multiple FASTA workflows, masked regions, locked/manual primers, and explicit `_v2` alternative primer output.

## Known issues

Record reproducible bugs here with command, input, expected behavior, observed behavior, suspected cause, and status.

## Future agent instructions

When changing the project, update tests, README, and this file when behavior, assumptions, limitations, bugs, or future plans change.
