# Independent posterior validation for multi-trait BayesC

[Issue #210](https://github.com/reworkhow/JWAS.jl/issues/210) asks whether the
samplers target the correct posterior and how much precision they provide per
hour. Comparing two implementations alone cannot detect a shared error.

## Reference calculation

Use a small two-trait panel with correlated residuals, correlated marker
effects, fixed marker covariance G, residual covariance R and state
probabilities Pi. Enumerate the joint inclusion states of the markers.
For each state, select the observed phenotypes and corresponding Gaussian
covariance, integrate flat trait intercepts and active Gaussian coefficients,
and combine the conditional moments using normalized posterior state weights.
Check both complete and partially observed data. Include an independently
solvable Gaussian case to test the reference itself.

## Production comparisons

Use runMCMC with dense, packed CPU and optional Apple Metal on ordinary sweeps
and sequential fast blocks. Validate means, second moments and marginal
inclusion probabilities with Monte Carlo tolerances across seeds. Match the
complete set of trait and normalized marker keys with one-to-one joins
before computing any discrepancies. Check the expected saved draw count.
Keep ordinary unit tests bounded and provide a reproducible full run.

## Mixing and resources

Use one reproducible, moderately sized two-trait panel with missing phenotypes.
Run multiple independently seeded and initialized chains per configuration,
retaining every post-burn-in outer pass. Record chain settings, effective
sample size, Monte Carlo standard error and effective samples per hour for
specified scalar quantities. Show runtime and peak resident memory by
configuration. Keep fits serial, bound scratch files and preserve small
keyed comparison tables and diagnostics in benchmarks/reports. Separate
these measurements from the previous 50,000 by 50,000 comparison.

Run the integration-enabled suite with Metal where available and build the
documentation. Do not change priors, sampling defaults or output formats.
