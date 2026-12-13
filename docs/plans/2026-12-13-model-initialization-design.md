# Independent JWAS model initialization

## Scope

Implement the four agreed initialization fixes in issues #190 through #193. Keep the default choice of inclusion probabilities (#169) and the missing phenotype policy (#194) separate.

## Statistical behavior

- For ordinary joint multi-trait inclusion probabilities, a pair with no joint inclusion and zero target genetic covariance starts with zero marker covariance. Reject inconsistent nonzero targets and undefined marginal variances. Continue checking positive definiteness and allow explicit marker covariances. When estimating probabilities, this is an initial value only.
- For annotated two-trait BayesC, use inverse probits of the three conditional probabilities as starting intercepts. Start slopes at zero and derive marker probabilities from the predictors. Use finite bounds at endpoints and a neutral probability for an unreachable split. Keep the existing all-shared default.
- For custom starting values, validate lengths and finite values at the sampler precision, identify invalid entries and require compatible initial mixture states. Preserve vector order and default zero starts.
- Treat a loaded genotype object as input. Each model owns its mutable priors, annotation parameters, row selections, marker effects and summaries. Share read-only genotype data where supported and give packed fits independent readers and scratch space without duplicating the file.

## Verification

Use small production analyses, including repeated fits from distinct models sharing a source, independent seeds, matched fresh-source controls, dense and packed CPU and optional Metal, single and multiple traits, ordinary and block samplers, and annotated models. Check covariance conversion, probability round trips, incompatible starts, prior and row isolation, reader lifetimes and memory sharing. Compare marker summaries by normalized trait and marker keys. Run the full suite and documentation build.
