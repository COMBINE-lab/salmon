# The NUTS posterior sampler: developer notes

These notes are for people who maintain or evaluate `--posteriorSampler nuts`.
The user guide (`website/src/content/docs/guides/inferential-replicates.mdx`)
says when and how to use the engine. This note records how it works, why its
prior range is what it is, how it was validated for 2.14.0 and what remains
open. The module documentation in `crates/salmon-infer/src/nuts/mod.rs` is the
authoritative description of the code. This file summarizes it and adds the
evaluation record.

## Design

Both engines draw from the same posterior. NUTS works in coordinates where
every transcript's rate is 1: `ν_t = (0.1 + effLen_t) μ_t`, with class weights
`w / (0.1 + effLen)`.

1. **Exact draws.** Single transcripts and eligible simple components are drawn
   directly. This covers complete components (`direct_simplex`), one-row pairs
   (`direct_pair`) and small singletons (`exact_scalar`).
2. **Identical columns.** Transcripts with identical likelihood columns are
   integrated out exactly (`aliases.rs`). Their conditional shares are drawn
   separately for every replicate.
3. **Blocks.** Each remaining component gets a centre fitted in `log ν`. Its
   strongly coupled transcripts are grouped into blocks of at most 400. The
   blocks are coloured so that blocks of one colour share no class.
4. **Block updates.** Each block is updated conditional on the rest:
   - Coupled, highly expressed blocks without a weakly anchored pair use NUTS
     with a dense Laplace metric `J G J`, in compressed log/linear coordinates.
     The metric is a local precision approximation that drops the
     score-times-map-curvature and log-Jacobian terms. It affects only
     preconditioning, not the invariant density.
   - Sparse blocks and weak-pair blocks use local diagonal scales.
   - Some blocks use tangent rejection draws or exact conditional updates.
5. **Metropolis moves.** Sparse and weakly anchored blocks also try Metropolis
   moves:
   - split pairs (Beta, Uniform and Sparse proposals);
   - triplets;
   - quartet/cycle line moves;
   - joint exchanges (`faces::Exchange`);
   - repeated sparse transitions.
6. **Allocation refreshes.** At small priors, components refresh allocations
   and abundances every sweep when a block shape is below 0.5, and every 4
   sweeps when it is below 1.

Step sizes adapt only during warmup, and thinning applies to the sweeps that
follow. Moves are routed by each block's own shapes, not by the run's prior.
Every kernel leaves its block's conditional invariant. Each block owns an RNG
stream derived from the run seed, the component and the block. Parallel
reductions run over fixed chunks, so draws are identical at any thread count.

## Prior range

- **Flat priors.** Any flat per-transcript prior of at least
  `NUTS_SPARSE_MIN_PRIOR` (0.05) is supported. This is a range, not a set of
  validated points.
- **Sparse configuration.** Below `NUTS_MIN_PRIOR` (0.5), blocks whose shapes
  are under 0.5 use the sparse configuration: compressed coordinates, split
  moves and an allocation refresh every sweep. Blocks whose shapes are lifted
  to 0.5 or more by unique counts or merging still get the dense compressed
  metric.
- **Warmup.** Below `LONG_WARMUP_BELOW` (0.1), sparse components adapt for 12
  sweeps instead of 8.
- **Length-scaled priors** (`--perNucleotidePrior`) need a base `--vbPrior` of
  at least 0.5. This is checked by `GibbsOptions::check_sampler_prior`.
- **Very large priors.** An explicit `--gibbsPrior` of 2^53 or more is
  rejected even when no samples are drawn. The sampler also checks the scaled
  prior on every active transcript. At that scale, double precision cannot
  reliably distinguish successive integer counts.

The original 0.5 floor came from a 10M-fragment GENCODE simulation, compared
with exact quadrature on two-transcript components and a long Gibbs reference.
The table is in the `NUTS_MIN_PRIOR` doc comment. At 0.1 the original geometry
hit the depth cap about 22,000 times per 500 sweeps. The sparse configuration
is what makes 0.05–0.5 usable.

## Excluded classes and draw validation

- **Singleton classes.** A class with a single transcript keeps its fragments
  even when its weight is zero.
- **Other classes.** A positive-count class whose raw weight sum is at or below
  `f64::MIN_POSITIVE` is excluded from sampling. The run warns and records the
  exclusion in `posterior_sampler.dropped_classes` and `dropped_fragments`. The
  point estimator tests abundance-weighted combined weights instead, so the
  totals can differ.
- **Invalid weights.** Negative or non-finite weights stop posterior sampling,
  including on singleton classes.
- **Draw checks.** Each draw must be finite and nonnegative and must conserve
  the retained fragment total within tolerance. A failed check stops
  publication of the new draws.

## `posterior_sampler.nuts` counters

The user reference documents the diagnostic counters (`warmup_sweeps`,
`transitions`, `divergences`, `max_tree_depth_hits`, `max_block_divergences`,
`max_block_depth_hits`). The rest describe what the kernels did. They are for
development and may change between releases. Counts exclude warmup.

- **Components.** `components` includes:
  - `direct_components` (single transcripts);
  - `dirichlet_components` (exact share draws);
  - `exact_pair_components` (finite allocation mixtures).

  `collapsed_columns` counts redundant likelihood columns integrated out
  before sampling.
- **Blocks.** `blocks` counts `nuts_blocks` and `gibbs_blocks`.
  - NUTS blocks include `compressed_blocks` (log/linear coordinates) and
    `diag_metric_blocks` (a dense metric was attempted and fell back to
    diagonal scales after a failed numerical check). The two can overlap.
  - Gibbs blocks include `tangent_blocks` and `exact_scalar_blocks`. An exact
    singleton draw conditions on all other blocks.
  - `global_da_sweeps` counts allocation refreshes.
- **Moves.**
  - `pair_proposals` and `pair_acceptances` count pair moves.
  - `triplet_proposals`, `quartet_proposals` and `exchange_proposals` count
    scheduled attempts, which can include skipped or invalid moves.
  - `exchange_acceptances` counts successful joint moves.
- **NUTS work.** `mean_tree_depth` and `leapfrog_steps` measure NUTS work.
  Most NUTS blocks run one transition per sweep. `repeated_blocks` counts sparse
  blocks taking additional transitions, and `extra_transitions` counts those
  transitions. They are already included in `transitions`.

The run warns above 1% divergences overall. Low totals can hide a difficult
block, and zero events do not establish convergence.

## Validation for 2.14.0

**Protocol.**
- Each cell was 16 independent runs of 30 draws on fresh seeds, scored against
  long references.
- At 0.1, 0.25, 0.45 and 0.5, the references used dispersed starts: 2
  uniform-start and 2 bootstrap-start chains of 600 draws, the first 200
  discarded.
- Samples: DE 3M and DE 10M simulations, SG-NEx 0.5M, SEQC A 0.5M and
  GEUVADIS ERR188044.
- Priors: 0.05, 0.1, 0.15, 0.25, 0.45, 0.5 and 1, plus the floating-point
  neighbours of 0.1 and 0.5 (where the warmup and kernel configuration
  switch).

**Screens.** Both screens use transcripts with reference mean ≥ 10.
- Pooled mean error in reference SDs.
- A per-family scan that flags transcripts with |z| > 0.4 or variance recovery
  below 0.6.

**Results.**
- No pooled mean error beyond 1 reference SD in any cell, and at most one
  beyond 0.5 SD per cell.
- The start groups of the dispersed references agree: none beyond 0.5 SD, and
  the largest difference was 0.30 SD.
- Against Gibbs at the same prior, NUTS reduces large mean errors and
  under-dispersion on ambiguous, highly expressed transcripts, mostly at small
  priors. At 0.05, Gibbs had 808 pooled errors beyond 1 SD across six samples,
  and NUTS had none.
- Around 0.5, the pooled screen passes on both sides of the switch. Just
  below 0.5, the sparse configuration costs about 2.6 times the time, is
  slightly less precise on high-count means and flags far fewer ambiguous
  family members (40 against 152 on DE 10M).

**Cost on GEUVADIS.** Posterior time only, 30 draws, 4 pinned physical cores
per job, median over 4–5 seeds:

| Prior | NUTS | Gibbs |
|---|---|---|
| 0.5 | about 21 s | 63 s |
| 0.05 | 70–76 s | 61 s |

After the optimisation pass, NUTS peaks at 2.15–2.28 GB against 0.8 GB for
Gibbs. Blocks copy their component's rows, which is about 570 MiB on GEUVADIS.
On DE 10M, before that pass, NUTS took about 7 s at 0.5 and 29 s at 0.05,
against 32–34 s for Gibbs, with about 660 MiB of peak memory against 505 MiB.
When comparing
efficiency, use the same prior and count all posterior work, including warmup
and discarded draws.

**Comparing samplers downstream.** Some edgeR workflows divide counts by the
inferential overdispersion before filtering. There, a sampler that reports
less uncertainty admits more transcripts, so discovery counts do not measure
posterior accuracy. Compare samplers on a filter chosen in advance from the
common `NumReads` matrix (`filterByExpr` on the point counts). Estimate
overdispersion with `catchSalmon` per sampler, and refit on the shared set. No
gain in differential-expression power is established.

## Known limitations and open questions

- **Short chains and splits.** A short chain can stay on one side of a split
  between near-identical transcripts, reporting the total well but the shares
  too confidently, with no divergence warning.
- **Refresh cadence at 0.5 and above.** A refresh every sweep, instead of every
  4, was tested against a rule written in advance. It cut family flags by
  10–16%, short of the required 25%, and cost 21–29% more time. Period 4 stays
  for 2.14. The cadence-versus-cost question goes to the prospective panel.
- **Cost after 2.14.** These changes alter draws, so each needs full
  revalidation:
  - the centre fit is about 22% of GEUVADIS time at 0.5;
  - vectorised `libm`;
  - blocks that reference component rows instead of copying them.
- **Before any change of default.** An independent prospective panel, with
  tolerances set in advance and frozen outside review.

## Regression sentinels

These cases need whole samples, so they live in the study harness rather than
the unit tests:

- **Short-chain variance at 0.5:** CD274-206, AGRN-211.
- **Reference-sensitivity control:** CRKL-206.
- **Concentrated divergences in a single chain:** the PRRC2A block at study
  seed 91,736,001.
- **Family cases:**
  - CDK5RAP3: four members, rescued by the line move;
  - RUBCN: the real-data case for the exchange move;
  - METTL17, DDX5, SAFB, BRD2 and ZBED1.
- **Unit-test fixtures:** the collapsed cycles, near copies, and width and mass
  stress cases.
