# Fast blocks for annotated two-trait BayesR (#172)

## Scope

Enable sequential and independent blocks for the existing dense, two-trait,
annotated BayesR model with unconstrained marker covariance. Preserve the
ordinary sampler as the default and keep the restrictions on packed storage,
random regression, and unsupported trait counts. Leave single-trait BayesR
unchanged.

## Sampler

Follow multi-trait BayesC scheduling. Use the existing automatic, numeric and
explicit block starts. Visit each block as many times as its actual width,
including during burn-in. Keep annotation probabilities, G and R fixed through
each outer marker sweep. Use views for blocks and the existing weighted Gram
matrices and residual projections.

For each marker, form both marker-excluded projections before either trait
draw. Preserve the current BayesR conditionals and the marker-specific 16-state
prior. Draw class and latent effect for trait one, then condition trait two
on the updated pair. Retain the latent effect even in the zero class. Update
each block projection with the Gram column times the change in realized effect
(old minus new). Apply each block's net change to both individual residuals.

Sequential blocks see all previous changes. Independent blocks read the same
initial residuals, write disjoint marker intervals with private random streams
and scratch space, then reconcile residuals in block order after all tasks
finish. This is generally approximate when blocks have nonzero weighted
cross-products.

## Verification

Compare width-one blocks against the ordinary sampler. Check unequal block
sizes, weights, both precisions, correlated traits, nonzero starts, and both
residual schedules against direct per-marker updates. Exercise both modes in
runMCMC and verify the unsupported combinations. Benchmark production fits
across seeds and compare marker summaries by checked, normalized IDs. Report
the actual pass counts and distinguish independent-block approximations from
sequential results. Run the full test suite and build the documentation.
