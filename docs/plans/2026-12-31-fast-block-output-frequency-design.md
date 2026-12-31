# Default fast-block output interval

Choose the automatic interval once the shared MCMC schedule knows the number
of complete passes after burn-in. Use `max(1, div(passes - burnin, 1000))`
for every fast-block fit, including explicit starts and better mixing.
Preserve the ordinary and random-regression default based on requested
chain length and honor explicit positive intervals.

Resolve the marker trace default from the resulting interval before disk
planning. Keep the sampler, burn-in units and inner updates unchanged.
Check the schedule arithmetic, saved files, metadata and packed runs against
an explicit interval. Run the full suite and build the manual.
