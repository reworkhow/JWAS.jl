# Annotation model setup and updates

## Names and sampling order (#174)

Both single-trait and multi-trait MCMC now call
`update_marker_annotation_model!` after sampling the marker states. That
function and `update_bayesc_binary_annotation_model!` sample the annotation
model and refresh the probabilities used by the next marker sweep.

Three deterministic helpers convert probit predictors to probabilities.

- `rebuild_bayesr_nested_probabilities!` computes four class probabilities.
- `rebuild_bayesr_mt_probabilities!` computes 16 class-pair probabilities.
- `rebuild_bayesc_mt_tree_probabilities!` computes four inclusion probabilities.

All five functions are internal. Callers and tests use the new names directly.
Functions that read or validate the conditional priors for the marker sweep
keep their names. The public API, flat intercept prior and empty-branch
sampling behavior are unchanged. Issue #181 remains deferred.

## Starting probabilities (#168 and #170)

Annotated two-trait BayesR accepts a 16-entry `Pi` in the same class-pair
order as unannotated BayesR. JWAS checks the entries and the sum before
building the model. It copies the vector and uses it for marker covariance
and the first sweep. Tests exercise ordinary, sequential block and
independent block sweeps with a distribution that the tree cannot reproduce.

Three probit intercepts use the inclusion pattern totals. Two more per trait
use class totals summed over the other trait. Undefined conditional splits
use their defaults. Only the inputs to the inverse normal CDF are bounded.
After the first annotation update the seven probits determine the marker
probabilities. Arbitrary dependence between effect sizes may disappear.

Omitting `Pi` retains 5% inclusion per trait and 75% sharing conditional on
inclusion. For compatibility, a valid single-trait four-entry vector still
leads to the annotated two-trait default, now with a warning. A single-trait
model rejects a 16-entry vector. A sum outside the existing absolute tolerance
of `1e-8` is rejected. The manual shows how to normalize rounded inputs.

Annotated two-trait BayesC still requires positive inclusion probabilities
for each trait and the shared state. The error reports all three values
and suggests how to correct the input. JWAS adds no probability mass.

## Marker covariance (#173)

The conversion still divides genomic covariance elementwise by the marker
moments `D`. For BayesR the cross term uses the product of the two square
roots of the class variance multipliers. For BayesC it uses joint inclusion.
SNP-specific probabilities use the corresponding allele-frequency weights.

For positive overlap the pairwise limit is
`D[i,j] / sqrt(D[i,i] * D[j,j])`. A common scale cancels. The absolute
genetic correlation must be strictly below the limit. Values within a
relative tolerance of `8 * eps(Float64)` count as equality to handle
roundoff at a singular boundary. The error identifies the traits, gives
the requested, allowable and implied correlations and explains four remedies.
The full positive-definiteness check remains necessary for larger models.
Deriving BayesR marker covariance requires positive shared mass at polymorphic
markers. Users can supply marker covariance directly instead.

## Verification

On an Apple M2 Ultra with Julia 1.13.5, all 9,415 tests passed with
`RUN_INTEGRATION_TESTS=true` and `RUN_METAL_TESTS=true` using
`julia --project=. --startup-file=no test/runtests.jl`. A temporary
environment on the Julia load path supplied Metal. The manual built with
`julia --project=docs --startup-file=no docs/make.jl`. All 128 local
section links checked across the three updated manual pages resolved.

The documented BayesR example ran through `runMCMC` with a generated CSV
containing 64 individuals and 50 markers. The first three probit probabilities
were 0.10, 0.50 and 0.40. A separate check reproduced rounding of a
`Float32` vector and verified the documented normalization.

The reproducibility check compared `a8353cea` with `3a1e700e` on 60
individuals and 48 shuffled marker IDs, using three mixed annotation columns.
The 32 paired fits cover annotated BayesC and BayesR, one and two traits,
`:auto` and `:dense` storage, fixed and shuffled annotation order, and seeds
168 and 174. Each fit uses one Julia thread and one BLAS thread, 100 iterations,
20 burn-in iterations and a sampling interval of two.

The comparison joined marker rows on trait and normalized marker ID, and
coefficient rows on probit step and annotation name. It verified expected
counts, unique keys, identical key sets and complete joins before comparison.
Spot checks included trait 1 of rs19 in two-trait BayesR, with an effect
estimate of 0.01523568 and inclusion frequency of 0.125 on both sides.
All 13,568 numeric values matched exactly across 2,304 marker rows and
448 coefficient rows. This checks reproducibility of existing defaults.
It does not assess chain convergence or speed.
