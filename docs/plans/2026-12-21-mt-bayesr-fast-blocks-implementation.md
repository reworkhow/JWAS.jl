# Annotated two-trait BayesR fast blocks (#172)

## Changes

The [design](2026-12-21-mt-bayesr-fast-blocks-design.md) is implemented in
the [two-trait BayesR sampler](../../src/1.JWAS/src/markers/BayesianAlphabet/MTBayesR.jl).
Ordinary, sequential and independent sweeps share one marker draw. The draw
uses the 16-state annotation row and both covariance matrices. Reusable
work vectors hold the four class probabilities, means and variances. A zero
class retains a latent effect for the marker covariance update.

Each block uses a view of the genotype matrix and a weighted Gram matrix.
The memory guard follows that choice. The projected residuals use the Gram
precision, including when the user selects Float32 sampling for Float64
genotypes. Each SNP receives as many visits as the actual block width,
including during burn-in, matching multi-trait BayesC. Annotation and
covariance updates still occur once per outer pass.

Sequential blocks reconcile both residuals immediately. Independent blocks
use one seed per block and read unchanged residuals during parallel updates.
After the thread barrier, JWAS applies their net changes in order. Multiple
genotype terms must accept the same block starts. Invalid partitions fail
before output creation. The existing single-trait BayesR schedule, default
ordinary sampling and restrictions on model type and storage remain in place.

## Validation on Julia 1.13.5

- `julia --project=. --startup-file=no test/runtests.jl` passed 7,039 checks.
- `julia --project=. --startup-file=no --threads=4 test/unit/test_annotated_bayesr.jl`
  passed 171 checks, including production fits with both schedules.
- `julia --project=. --startup-file=no --threads=4 test/unit/test_mt_bayesr_blocks.jl`
  passed 196 checks. The reference recomputes individual residuals and the
  bivariate conditional for each candidate class. Tests cover weighted and
  unweighted data, mixed precision, unequal blocks, zero classes, nonzero
  starting effects and width-one agreement with ordinary sampling.
- A local comparison against the original sampler at `f3eefe34` matched
  classes, latent and realized effects, residuals and the next random draw
  across three seeds, both precisions and both weighting modes. Four extra
  production fits exercised partially observed traits with Float64 genotypes
  and Float32 sampling.
- `julia --project=docs --startup-file=no docs/make.jl` built the manual.

## Performance and interpretation

The [benchmark and enumerated reference](../../benchmarks/reports/2026-12-21-mt-bayesr-fast-blocks/README.md)
include reproduction commands and aligned output tables. On a simulated
3,072 × 128 panel, sequential blocks were 4.24× faster and independent blocks
4.71× faster by median runtime across three seeds. Blocked fits made fewer
outer updates for the same number of marker visits. Inclusion estimates were
sensitive to the chain. Independent blocks changed cross-block moments in the
correlated reference case, so use sequential blocks for exact Gibbs updates.
