# Design Notes

This project uses a deterministic window planner followed by Primer3-backed local primer design. Coordinates are stored internally as 0-based half-open intervals and written in user-facing TSV files as 1-based inclusive coordinates.

Constraint relaxation is explicit and recorded per amplicon. End amplicons prioritize full target-end coverage over perfect centering.

Multiple FASTA records are concatenated in input order by default. Use `--record-id` when only one FASTA record should be tiled.

For `min_coverage > 1`, the window planner builds separate coverage lanes. Each lane covers the full target, so terminal bases receive true repeated coverage. The default 2x plan intentionally creates repeated 5-prime anchored and 3-prime anchored windows so terminal primers can be reused while the opposite primer varies.

The default `lab_tiled_1kb` preset uses automatic target amplicon sizing:

```text
target_amplicon_size = target_length * min_coverage / num_amplicons
```

The computed size is rounded to a practical value and snapped to the 1000 bp fallback when nearby. The allowed product range is 850-1150 bp, with a 400-1150 bp range only for terminal rescue.

Relaxation order is:

1. move primer binding sites within the allowed local window,
2. allow relaxed primer lengths of 15-24 nt,
3. widen Tm tolerance,
4. widen pair Tm difference up to the preset relaxed maximum,
5. allow shorter terminal amplicons if end rescue is needed,
6. for the 3-prime terminal amplicons only, allow the reverse primer to move upstream by a bounded number of bases.

The 3-prime terminal shift is a rescue for unprimeable AT-rich or low-complexity tails. It is not treated as true last-base amplification. The skipped tail remains visible in full-target coverage metrics, while pass/fail uses effective coverage outside the configured skipped tail only when enough terminal-shifted amplicons satisfy `min_coverage`.

Primer3 receives the intended optimization targets rather than acting only as a candidate generator. The global Primer3 arguments include product optimum and product-size weights, Tm and GC weights, pair Tm-difference weight, thermodynamic 3-prime/end-complementarity thresholds, and the configured chemistry.

Final validation runs after refinement and terminal primer reuse. It validates actual primer-defined amplicon intervals, not planned windows. A successful final design must satisfy requested minimum coverage at base 1 and either the last base or the configured bounded 3-prime terminal exception, amplicon size limits, primer length/Tm/GC limits, pair Tm difference, hairpin, homodimer, heterodimer, self-end and pair-end complementarity, duplicate policy, and target-specificity rules.

Target specificity is checked against the provided target sequence. The scanner counts exact full-length primer matches and reverse-complement matches, then counts exact 3-prime seed matches and reverse-complement seed matches. Full-length multi-binding is a hard failure, and multiple 3-prime seed sites are a hard failure by default.

Primer pooling is performed after final validation by graph coloring successful amplicons. The algorithm tries 4 pools first, then 5 and 6. Conflict edges are created for high-risk within-pool heterodimers/end complementarity, shared primer reuse when configured, and adjacent or overlapping amplicons. Unresolved conflicts at 6 pools are reported in `pool_interactions.tsv` and make the run fail.
