# Single-trait BayesC annotation variance prior

## Behavior

`BayesCProbit` now accepts `slope_variance_prior=(shape=a, scale=b)`.
The configuration stores the two values as Float64. The constructor
rejects malformed pairs, invalid values and any conflict with `slope_sd`.
The default is resolved on each run. The centered better-mixing kernel
selects IG(3, 0.08), and ordinary kernels retain IG(1, 1). Setting the pair
explicitly takes precedence. The improved sampler reports the actual prior
in `Better_mixing_prior.txt`.

The update uses the sum of squared raw slopes Q and the number of slopes K.
The new default draws `(Q + 0.16) / rand(Chisq(K + 6))`. Specifying shape
and scale of one restores `(Q + 2) / rand(Chisq(K + 2))`. The probit
intercept is excluded. The marker-effect and phenotype residual variances
continue to use their own updates.

## Compatibility

The ordinary `MarkerAnnotations` structure and the `better_mixing=false`
default are unchanged. Recreate explicit `BayesCProbit` configurations from
Julia source if upgrading from serialized experimental fits, as that
configuration gained a field. To reproduce a v3.7.0 improved fit with
estimated variance, specify `slope_variance_prior=(shape=1, scale=1)` and
keep the other settings unchanged.

The [validation record](../../benchmarks/reports/2026-12-31-annotation-variance-prior.md)
describes the numerical and compatibility checks. This change introduces
neither annotation-panel normalization nor a new variance sampler.
