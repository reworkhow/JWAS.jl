# Automatic probit prior for improved mixing

Allow a single-trait annotated packed CPU BayesC fit to request `better_mixing=true`
without configuring an annotation sampler. Use the same model, compact traces
and transitions as an explicit `BayesCProbit()`. Give the raw intercept a
standard Normal prior and estimate the shared Gaussian slope variance using
the existing inverse-gamma(1, 1) prior. The probit residual variance stays at
one. With zero slopes this induces the same uniform inclusion prior as
ordinary single-trait BayesC. The starting Pi does not choose the intercept prior.

Resolve the default only for eligible runs. Preserve explicit configurations,
reject conflicting samplers, and leave ordinary calls and serialized annotation
types unchanged. Report the resolved priors. Do not retain an automatic
configuration on a model reused after a fit or an error.

Test automatic versus explicit output and random draws at matched seeds,
fixed-SD overrides, ordinary calls, compact trace accounting, invalid inputs
and cleanup. Check the complete test suite, numerical reference and manual.
Distinguish software checks from evidence for a prior on a particular panel.
