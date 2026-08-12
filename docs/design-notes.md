# Design Notes

How the tiled amplicon primer designer works and why it is built this way. This
is the reference for anyone reading or changing the code; the README covers
installation and day-to-day use.

## What the tool does

Given one target DNA sequence and a requested number of amplicons, the tool
plans overlapping amplicon windows across the whole target, designs a primer
pair per window with Primer3, checks each pair thermodynamically and for
specificity against the target, assigns the surviving pairs to multiplex pools,
and writes order tables, a BED track, plots, and a record of the settings used.

Nothing in the pipeline is specific to a particular organism. The defaults were
chosen for small viral genomes in the 5-30 kb range, which is what the tool has
been used and tested on, but the only real assumptions are that the target fits
in memory and that specificity can be judged against the target itself.

## Pipeline stages

1. Parse the FASTA and validate the sequence.
2. Validate settings and resolve any that depend on target length.
3. Plan amplicon windows.
4. Design primers per window.
5. Score and QC each candidate pair.
6. Re-validate against the amplicons the chosen primers actually define.
7. Evaluate coverage and target specificity.
8. Assign primer pools.
9. Plot.
10. Write outputs.

Each stage lives in its own module (`fasta.py`, `config.py`, `windows.py`,
`primer_design.py`, `primer_qc.py` and `scoring.py`, `validation.py`,
`coverage.py` and `specificity.py`, `pooling.py`, `plotting.py`, `output.py`),
which keeps the stages independently testable.

Coordinates are stored internally as 0-based half-open intervals and written in
user-facing TSV and SnapGene files as 1-based inclusive coordinates. BED output
stays 0-based half-open, as the format requires, and uses the FASTA record id as
the chromosome name. Reverse primers are always reported 5' to 3', as the
sequence to order.

Multiple FASTA records are concatenated in input order by default, which suits
segmented genomes handled as one design. `--record-id` selects a single record
instead.

## Window planning

The planner is deterministic. For `min_coverage > 1` it builds one coverage lane
per requested fold of coverage, and each lane tiles the full target on its own.
That is what makes terminal bases genuinely covered `min_coverage` times rather
than covered once at the ends and twice in the middle. The default 2x plan
deliberately produces repeated 5'-anchored and 3'-anchored windows, so the
terminal primers can be shared between lanes while the opposite primer differs.

The `lab_tiled_1kb` preset sizes amplicons automatically:

```text
target_amplicon_size = target_length * min_coverage / num_amplicons
```

The result is rounded to a practical value, snapped to the 1000 bp fallback when
it lands near it, and clamped into the allowed product range. Sizing from the
requested amplicon count rather than a fixed length is what lets the same preset
serve an 8 kb and a 30 kb target without hand-tuning.

## Primer design and relaxation

Primer3 is given the intended optimisation targets, not just a search region: a
product size optimum with size penalties, Tm and GC weights, a pair Tm-difference
weight, thermodynamic end-complementarity thresholds, and the reaction chemistry.
Handing Primer3 the objective rather than filtering its output afterwards
produces better-centred amplicons and far fewer discarded candidates.

Constraints are relaxed in a fixed order, and only as far as needed:

1. move the primer binding sites within the allowed local window,
2. allow relaxed primer lengths of 15-24 nt,
3. widen the Tm tolerance,
4. widen the pair Tm difference up to the preset's relaxed maximum,
5. allow shorter terminal amplicons where end rescue needs them,
6. for the 3'-terminal amplicons only, allow the reverse primer to move upstream
   by a bounded number of bases.

Relaxation is never silent. Whatever stage a pair was accepted at is recorded per
amplicon in `amplicons_detailed.tsv` and in the run log.

## The bounded 3'-terminal skip

AT-rich or low-complexity tails are sometimes unprimeable at any acceptable Tm.
Rather than failing the whole design, the final reverse primer may shift upstream
by up to `max_3prime_terminal_skip` bases (120 by default).

This is a rescue, not last-base amplification, and the reporting keeps that
distinction visible. Full-target coverage still shows the skipped tail as
uncovered; only the pass/fail decision may use `effective_min_coverage`, which
excludes the configured skipped tail, and only when enough terminal-shifted
amplicons meet `min_coverage`.

## QC and final validation

Final validation runs after refinement and after terminal primer reuse, and it
validates the amplicon intervals the chosen primers actually define rather than
the planned windows. Anything that swaps a primer late — terminal reuse, a
refinement pass, guided redesign — invalidates earlier checks, so amplicon size,
primer QC, specificity, duplicate policy, pair thermodynamics, and coverage are
all recomputed before results are written.

A design passes when it satisfies the requested minimum coverage at base 1 and
at either the last base or the bounded terminal exception, plus amplicon size
limits, primer length, Tm and GC limits, pair Tm difference, hairpin, homodimer,
heterodimer, self-end and pair-end complementarity, the duplicate policy, and the
target-specificity rules.

Target specificity is checked against the provided target sequence. The scanner
counts exact full-length matches of each primer and of its reverse complement,
then does the same for the 3' seed (the last 12 nt by default, where a mismatch
is least forgiving). More than one full-length site is a hard failure with no
configuration switch to disable it. More than one 3' seed site is also a failure
by default.

Settings follow a naming convention that mirrors how strictly they are enforced:
`require_*` and `allow_*` are hard rules, while `prefer_*` and `penalize_*` only
influence scoring.

## Pooling

Pooling runs after final validation and is a graph colouring over the successful
amplicons. The algorithm tries 4 pools, then 5, then 6. Conflict edges are drawn
between amplicons whose primers form high-risk heterodimers or 3'-end
complementarity within a pool, between amplicons that share a primer when
`pool_shared_primer_conflict` is set, and between adjacent or overlapping
amplicons, which would otherwise produce short products in the same tube.

Starting at 4 pools keeps the plate layout practical; stopping at 6 keeps the
reaction count reasonable. If conflicts remain unresolved at 6 pools the run
reports them in `pool_interactions.tsv` and fails rather than shipping a pooling
that will not multiplex.

## Guided redesign

`--guide-primer-set` takes an existing SnapGene-style primer list and uses its
numbering and binding coordinates as a coordinate guide. An old primer is kept
only when it binds the target exactly and uniquely and passes QC; nothing is
locked simply because it was used before. Where a guide primer does not survive
that check, redesign is attempted locally with rescue radii of 0, the initial
shift, twice the initial shift, and finally the maximum shift. Small pre-design
boundary repairs are allowed when the guide intervals themselves miss requested
coverage.

## Chosen defaults

The `lab_tiled_1kb` preset reflects a standard short-read tiling protocol:

- 25 primer pairs and `auto` amplicon sizing, normally resolving near 1000 bp
- 850-1150 bp allowed products, widening to 400-1150 bp only for terminal rescue
- 2x minimum per-base theoretical coverage, ends included
- 16-23 nt primers, 19 nt preferred, relaxing to 15-24 nt under pressure
- 55-65 °C Tm with a 58-62 °C optimum, and at most 2 °C between the two primers
  of a pair (4 °C relaxed)
- 35-67% GC allowed, 45-60% preferred
- 4 to 6 primer pools
- a 12 nt 3' seed for specificity scanning
- duplicate terminal primers allowed, and flagged in the detailed output

`legacy_tiled_1kb` keeps the older, tighter parameters (800-1200 bp products,
18-24 nt primers, no automatic sizing) for reproducing earlier designs.

## Limitations

Computational primer quality does not predict wet-lab success; amplification
efficiency and reaction kinetics still need bench validation. Specificity is only
checked against the provided target, so host or background off-target binding is
out of scope until an off-target module exists. Pooling is an in-silico risk
screen for 4-6 pools and is not a substitute for empirical multiplex
optimisation.

Ideas that have come up but are not implemented are collected in
[future_improvements.md](future_improvements.md); reproducible bugs are recorded
in [known_issues.md](known_issues.md).
