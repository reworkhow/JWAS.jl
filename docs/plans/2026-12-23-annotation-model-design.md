# Annotation model setup and updates

Implement the decisions for issues #168, #170, #173 and #174 together.
Keep the existing flat intercept prior and empty-branch updates for now.
Issue #181 is deferred.

## Starting probabilities

For annotated two-trait BayesR accept a finite, nonnegative 16-entry
probability vector in JWAS class-pair order. Preserve that vector through
model construction and the first sweep, even when the joint distribution
cannot be expressed by the seven probits. Validate the trait count, keep
the caller's vector isolated and use it when deriving marker covariance.
Retain current omitted defaults and single-trait behavior.

Derive the three pattern splits from the four inclusion totals. For each
trait pool its active classes over all classes of the other trait to
initialize the two magnitude splits. Use the corresponding default when
a conditioning event has zero probability. Bound inverse-normal inputs
to keep the intercepts finite. After the first sweep use the usual
seven-step update. Keep existing covariance feasibility requirements.

For annotated two-trait BayesC retain the positive marginal and shared
mass checks, identify the offending probabilities, and explain how to
provide a valid start without silently changing the supplied distribution.

## Covariance diagnostics

Retain the current conversion formula. Use the actual pairwise moments
of the starting probabilities to identify infeasible implied marker
correlations, showing method, traits, requested correlation, strict
allowable interval, implied correlation and remedies. Cover global and
annotated BayesC and BayesR. Preserve full positive-definiteness checks,
direct marker covariance inputs and existing zero-overlap handling.

## Names and verification

Use `update_marker_annotation_model!` and
`update_bayesc_binary_annotation_model!` for sampling. Use
`rebuild_*_probabilities!` for deterministic transformations from probit
predictors to marker probabilities. Audit callers, tests, and live docs.
Keep terminology for actual priors conditional on the annotation model
and for prior hyperparameters. Do not add aliases for internal methods.

Verify custom starts with asymmetric and boundary cases, the first sweep
and subsequent updates, actionable errors and unchanged defaults. Run
the regular suite with integration and Metal coverage and build the manual.
