# Hybrid marker annotations for JWAS #171

## User-facing changes

`get_genotypes` accepts `annotation_storage=:auto` (default) or `:dense`.
With automatic storage, binary columns use two compact indices. Numeric
columns with at most 25% nonzeros use sparse CSC storage. The remaining
columns use dense Float64 storage. JWAS classifies the retained markers
after quality control and adds an implicit intercept. Explicit dense mode
keeps a conventional Float64 matrix including the intercept.

The default `shuffle_annotations=false` preserves input order. With
`shuffle_annotations=true`, each nonempty regression draws its intercept,
then shuffles the slope indices. Empty steps consume no random numbers.
Output labels, priors, starting values, marker order and block schedules
are unchanged. The controls apply to the one or three BayesC regressions
and the three or seven BayesR regressions for one or two traits.

## Implementation

* `markers/annotation_validation.jl` scans each input column, including
  implicit zeros in sparse matrices. An SVD on selected rows can certify
  full rank when its smallest singular value exceeds a conservative
  bound for the entire design. Otherwise a balanced tree of QR
  factorizations carries all rows into a final rank check. This avoids
  allocating a second full dense design. As with other numerical rank
  tests, rounding can affect decisions very close to singularity.
* `markers/annotation_design.jl` retains original feature indices across
  storage groups. The binary row index supports prediction and the
  binary column index supports Gibbs updates. The design is shared by
  models built from one genotype term. Each model owns its permutation,
  coefficients, latent variables and reusable scratch buffers. The
  unused eager cross-product was removed.
* `MCMC/annotation_coordinates.jl` computes each slope's conditional
  moments on its nonzeros or contiguous numeric column. A row map links
  sparse entries to active residuals. Dense partial regressions gather
  one column at a time. All storage paths draw from the same conditional.
* `MCMC/annotation_updates.jl` keeps predictors current for every marker.
  The sampler uses these cached values for the next regression and
  computes marker prior probabilities one row at a time. The direct
  step helper also accepts freshly modified coefficients.
* The local SBayesAPP v0.1.1 reference informed the binary indices,
  numeric cutoff and shuffle policy. The benchmark measures JWAS fits.

## Verification

See the [Mac Studio report](../../benchmarks/reports/2026-12-21-hybrid-annotations/README.md)
for the fixed-order comparisons with unchanged JWAS 3.3.3 (`6a1706bc`),
the shuffled runs and the numeric density check.

On the Mac Studio with Julia 1.13.5, all 313 dedicated checks passed
independently. They cover retained marker order, sparse input, the 25%
boundary, the fallback rank check, predictor and variance updates, random
number use, changing and empty active sets, the dense control, independent
model state, and production fits with ordinary, sequential and independent
sweeps.

The regular suite with `RUN_INTEGRATION_TESTS=true` and
`RUN_METAL_TESTS=true` passed all 9,106 checks, including those 313.
The installed Metal environment was on the Julia load path. The separate
long unannotated BayesC posterior workflow was outside this run.
The local manual built successfully. Deployment was skipped.

```sh
julia --project=. --startup-file=no -e 'include("test/unit/test_hybrid_annotations.jl")'
RUN_INTEGRATION_TESTS=true RUN_METAL_TESTS=true julia --project=. --startup-file=no test/runtests.jl
julia --project=docs --startup-file=no docs/make.jl
```
