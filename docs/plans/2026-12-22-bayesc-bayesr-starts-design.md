# BayesC and BayesR starting probabilities

Use 5% marginal inclusion per trait. For any pair of traits, a marker active
on one trait has a 75% chance of being active on the other. The two-trait
probabilities in (00, 10, 01, 11) order are (0.9375, 0.0125, 0.0125, 0.0375).
Both annotated and unannotated fits should use the same starting probabilities
where the model is available.

## Distribution

- Preserve explicit BayesC exclusions, including zero, and explicit joint
  dictionaries. Distinguish an omitted input from a user-specified zero.
  Resolve defaults once the number of traits is known, independent of storage.
- For joint BayesC with three or more traits, mix an all-zero state with a
  product of Bernoulli(0.75) indicators. Give the product weight 0.05 / 0.75.
  This exchangeable extension gives the requested marginals for every pair
  and retains positive support for all patterns. Independent-trait fits have
  only marginal probabilities.
- Keep the BayesR marginal mixture (0.95, 0.03, 0.015, 0.005). In each
  nonzero trait distribute mass over small, medium and large classes with
  probabilities (0.6, 0.3, 0.1). Combine these conditionally independent
  magnitudes with the same two-trait patterns in JWAS state order.

## Annotation predictors

Follow GCTB's conditional-probit initialization. Set each intercept to the
standard-normal quantile of its branch probability. Use finite bounds at
the endpoints and zero slopes. Initialize cached predictors and SNP
probabilities consistently for dense and hybrid designs. Two-trait pattern
splits are (0.0625, 0.60, 0.50), followed for BayesR by (0.40, 0.25) per
active trait. Single-trait BayesR uses (0.05, 0.40, 0.25).

## Scope and checks

Keep the current covariance conversion (#173), starting effects, sampler
schedules, other methods and explicit priors intact. Changing default Pi
changes the marker variance prior derived from genomic G. Check marginal and
joint probabilities, intercepts, cached predictors and first-sweep inputs,
explicit overrides, genotype reuse and both storage types. Run production
fits and the full regular test and documentation builds.
