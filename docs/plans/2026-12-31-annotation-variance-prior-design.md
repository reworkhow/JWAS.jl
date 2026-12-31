# Configurable prior for the shared annotation variance

## Scope

Keep ordinary annotated BayesC and the default `better_mixing=false`
unchanged. For estimated annotation variance under `better_mixing=true`,
switch the default inverse-gamma shape and scale from (1, 1) to (3, 0.08).
Use the unnormalized prior tested in the chromosome 1 milk comparison.
Its prior mean is 0.04. Generalization across traits and species remains
an open question.

## Interface

Add one optional keyword to the existing configuration passed to
`get_genotypes`, for example
`annotation_sampler=BayesCProbit(slope_variance_prior=(shape=1, scale=1))`.
Require both fields, positive finite values, and no fixed `slope_sd` in
the same configuration. Omission defers the prior choice to the sampling
path. An explicit pair overrides the default in both paths. Fixed SD
continues to bypass sampling. Record the resolved prior in the existing
better-mixing output and distinguish different priors in the benchmarks.

## Transition and checks

For K raw annotation slopes and squared norm Q, draw
`(Q + 2 * scale) / Chisq(K + 2 * shape)` using one random chi-squared
draw. Keep the intercept separate, the probit error variance at one,
and BayesR, marker and phenotype variance updates unchanged. Check seeded
default and explicit configurations, invalid arguments, fixed SD, legacy
output parity, exact posterior reference, tests and documentation.
