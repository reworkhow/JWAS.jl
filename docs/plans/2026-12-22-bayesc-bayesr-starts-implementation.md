# BayesC and BayesR starting probabilities

## Behavior

Omitting `Pi` selects the default for the model's trait count. A genotype
input can still be reused to build different models. For BayesC, explicit
`Pi=0.0` preserves the all-included start. The single-trait BayesR mixture
remains (0.95, 0.03, 0.015, 0.005).

Both methods start at 5% marginal inclusion. For two traits, each marker
starts with probability 1.25% for each trait-specific pattern, 3.75% for
both traits and 93.75% for neither. The probability of sharing given one
specified trait is 75%. Given activity on at least one trait, it is 60%.
Joint BayesC uses the [exchangeable distribution in the design](2026-12-22-bayesc-bayesr-starts-design.md)
for larger trait counts. Independent BayesC sweeps use the marginal exclusions.
Random regression retains its previous coefficient indicator defaults.

These starts control the probabilities in the first marker sweep. Marker
effects still start at zero unless provided. The existing initial class
and indicator choices are unchanged.

## Annotation coefficients

The [GCTB BayesRC initialization](https://github.com/jianzeng/GCTB/blob/cc7fa7d765c83a89c6375946cf77fe50ba1a317e/scr/model.cpp#L6846-L6878)
converts the starting class probabilities to conditional probabilities
and applies the inverse standard normal CDF to each. JWAS applies that
rule to its own tree, including the two-trait pattern decisions. Annotation
slopes start at zero and the cached predictors equal the intercepts.

| Model | Starting conditional probabilities | Probit intercepts |
| --- | --- | --- |
| One-trait BayesC | 0.05 | −1.6449 |
| One-trait BayesR | 0.05, 0.40, 0.25 | −1.6449, −0.2533, −0.6745 |
| Two-trait BayesC | 0.0625, 0.60, 0.50 | −1.5341, 0.2533, 0 |
| Two-trait BayesR | 0.0625, 0.60, 0.50, 0.40, 0.25, 0.40, 0.25 | −1.5341, 0.2533, 0, −0.2533, −0.6745, −0.2533, −0.6745 |

## Two-trait BayesR without annotations

One vector holds the 16 joint class probabilities across markers. When
estimating `Pi`, each outer iteration ends its marker sweep with one
`Dirichlet(counts .+ 1)` update based on the final class pair for each SNP.
This gives every class positive probability after the first update.
The 5% and 75% defaults determine the start. The Dirichlet prior has
unit concentration in each state.

With `estimatePi=false`, JWAS retains the vector. The conditional sampler
can change only one trait at a time, so fixed positive states must form
a connected set under single-trait changes. Both modes use the existing
dense ordinary, sequential block and approximate independent block
samplers with `constraint=false`. The [manual](../src/manual/bayesc_bayesr_comparison.md)
gives the class order and a worked example. Custom 16-entry vectors are
supported for unannotated fits only.

## Covariance conversion

The conversion policy in issue #173 is unchanged. The new starting
probabilities enter the marker prior whenever JWAS derives it from genomic
variance. For the two-trait defaults with genetic correlation r, the implied
marker correlation is r divided by 0.75 in BayesC. For BayesR the divisor is
`0.0375 × (0.6 × 0.1 + 0.3 × sqrt(0.1) + 0.1)^2 / 0.0068 ≈ 0.358224`.
The absolute marker correlation must be below one. Omitted genomic
covariance starts at zero. A directly supplied marker covariance bypasses
this conversion.

## Verification on the Mac Studio

- All 9,289 tests passed with Julia 1.13.5 on an Apple M2 Ultra, including
  integration and Metal coverage. The regular suite ran with
  `RUN_INTEGRATION_TESTS=true RUN_METAL_TESTS=true` and the Metal environment
  on `JULIA_LOAD_PATH` using `julia --project=. --startup-file=no test/runtests.jl`.
- The four-thread focused run passed 181 checks on starting probabilities,
  intercepts, cached predictors, model reuse, packed and dense inputs,
  Dirichlet draws, all three schedules, fixed probabilities and posterior
  summaries. The two existing missing-phenotype Gaussian posterior tests
  now specify `Pi=0.0` to make their assumed full inclusion explicit.
- The one-SNP test compares six production fits to the exact posterior.
  Each mode used seeds 168, 172 and 193 with 14,000 iterations, 2,000
  burn-in and every fourth draw retained. Trait and normalized marker ID
  uniquely identified both output rows in every fit. The largest pooled
  class-frequency errors were 0.918 percentage points with estimated
  probabilities and 0.248 with fixed probabilities. The largest error
  in the 16 posterior mean probabilities was 0.119 percentage points.
- Another 32 checks covered single-, two- and three-trait fits,
  including the legacy `runMCMC` branch with a prepared genotype term.
  The deprecated `add_genotypes` wrapper separately fails on its obsolete
  `rowID` keyword in the base version. It was left unchanged.
- Both signs of the two-trait genetic correlation were tested 0.001
  inside and outside each limit with and without annotations. All 24
  checks passed.
- `julia --project=docs --startup-file=no docs/make.jl` built the manual.
  All 257 internal anchor references checked in the six revised pages
  resolved. Local deployment was skipped.
