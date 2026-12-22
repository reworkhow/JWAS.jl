# Hybrid marker annotations for JWAS #171

## Scope

Use a shared annotation design for single-trait and two-trait BayesC and BayesR.
Keep genotype storage, marker schedules, priors, initial values and output column
order intact. Use the local SBayesAPP v0.1.1 implementation as a reference.
Work and measurements stay on the Mac Studio.

## Design

* Add `annotation_storage=:auto` and `shuffle_annotations=false` to
  `get_genotypes`. Retain an explicit Float64 matrix under `:dense` as a control.
* After marker filtering, validate the input without allocating a full extra
  dense design. In auto mode use an implicit intercept, binary row and column
  indices, sparse numeric columns at or below 25% nonzero, and dense Float64
  columns otherwise. Preserve the original feature order through a column map.
  Avoid the unused eager cross-product.
* Share read-only design data across model copies. Keep the coefficient order
  and update buffers local to each chain. Sample the intercept first. When
  enabled, shuffle the remaining columns afresh for each nonempty regression.
  Fixed order must consume no additional random numbers.
* Use the shared coordinate Gibbs sampler. Reuse the full design and traverse
  active markers without materializing a matrix per regression. Retain the
  existing latent-variable and variance updates.

## Verification

Exercise filtered inputs, matrix access, model isolation, fixed-order numerical
agreement, shuffled and empty regressions, and all four production paths. Run
the package tests and docs build. Compare full fits with the untouched 3.3.3
snapshot at `6a1706bc` using matched inputs and multiple seeds on binary, mixed
and dense panels. Record time, peak process memory and design bytes separately.
Check expected marker counts, normalized keys and one-to-one joins for each
trait before comparing results. Record limitations and the evidence for the
storage threshold in the benchmark report.
