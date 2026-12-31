# Automatic probit configuration

## Scope

For eligible single-trait annotated packed CPU BayesC fits, enabling
`better_mixing=true` without an explicit configuration selects
`BayesCProbit()`. The sampler estimates both the raw intercept and
the shared Gaussian slope variance. The standard Normal intercept gives
a uniform inclusion prior when all slopes vanish. The model retains
the inverse-gamma(1, 1) prior on the slope variance and unit probit
error variance. The starting exclusion probability remains separate.

This changes the legacy flat intercept prior when the user opts in.
Supply the same explicit configuration on both sides to compare
transition kernels alone. Existing `BayesCProbit` overrides remain
available, including a fixed positive slope SD. Conflicting sampler
settings and unsupported inputs raise errors before output creation.

## State and output

The original model owns the mutable annotation coefficients. A temporary
`ProbitAnnotations` wrapper shares those coefficients and supplies the
configuration during both trace planning and sampling. A `finally`
block restores the original object even if planning or sampling fails.
This keeps the compact trace disk estimate consistent with the files
actually written. The annotation record layout is unchanged.

`Better_mixing_prior.txt` and the corresponding result table record the
intercept prior and slope variance specification. They appear only with
improved mixing. The default remains `better_mixing=false`.

## Checks

The [public API tests](../../test/unit/test_better_mixing.jl) exercise
automatic and explicit fits with matched seeds, compact and expanded
output, vector and scalar starting probabilities, storage variants,
invalid inputs, disk preflight failure and state restoration.
The [numerical and synthetic report](../../benchmarks/reports/2026-12-30-automatic-bayesc-probit.md)
records the exact checks, legacy comparisons and remaining tail ESS
limitations. These tests do not establish convergence on a new panel.
