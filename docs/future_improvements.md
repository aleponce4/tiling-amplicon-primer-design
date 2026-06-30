# Future Improvements

- Add `--specificity-fasta` for user-provided off-target screening.
- Add full all-vs-all primer interaction reporting across the full primer set, beyond the current within-pool risk checks.
- Add GFF3 or GenBank-style output.
- Add interactive HTML plots.
- Add masked-region support and locked/manual primer constraints.
- Add manually supplied or locked primers for reused primers, `_v2` alternatives, and manually rescued lab designs.
- Emit multiple ranked alternatives per amplicon when `alternative_primers.allow` is enabled.
- Expand multi-record FASTA workflows beyond `--record-id`.
- Add optional BLAST/minimap2-based off-target specificity screening against user-provided genomes or transcriptomes.
