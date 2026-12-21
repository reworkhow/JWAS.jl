# Multi-trait BayesC posterior validation (#210)

The [reference calculation](../../test/reference/bayesc_exact.jl) integrates
two flat intercepts and a latent Gaussian effect pair per SNP. It uses the
observed residual covariance for each missingness pattern. Independent
hand calculations cover orthogonal SNPs and a correlated Gaussian example
with a partial record.

The [production comparisons](../../test/reference/bayesc_chains.jl) fit
the same fixed-prior model with dense CPU, packed CPU and optional Metal.
The two schedules are ordinary sweeps and sequential fast blocks. We check
trait-specific marker inclusion and the first two moments of realized marker
effects and intercepts. Each chain uses a separate seed and initial effects.
The code verifies draw counts, joins marker IDs and checks summaries against
binary marker draws and text intercept draws. The tests reject duplicate,
missing and substituted marker keys.

The [benchmark](../../benchmarks/bayesc_posterior.jl) also measures mixing
for the active marker count and a genetic score on a larger panel. The
[diagnostics](../../benchmarks/bayesc_mixing.jl) use raw split chains,
paired autocorrelations and a conservative cap on effective draws. No new
package dependency, sampler change or default change is needed.

## Verification

All 69 focused CPU checks passed. In the [longer validation and practical
benchmark](../../benchmarks/reports/2026-12-21-bayesc-posterior/README.md),
all 396 comparisons passed on Julia 1.13.5 with Metal.jl 1.13.0. The maximum
absolute inclusion probability difference was 1.29 percentage points.
The 24 practical chains each retained 800 draws. Results include both
traits, per-chain fit times, peak process memory and effective draws per hour.
These checks cover sampler I with fixed covariance matrices and fixed state
probabilities. They do not validate estimated hyperparameters, annotation
updates, sampler II or the approximate independent-block option.

The full Julia 1.13.5 suite passed 8,497 of 8,497 checks with integration
and Metal enabled, including 81 new checks. The local documentation build
passed. The test suite took 5 minutes 58 seconds inside the test runner.
