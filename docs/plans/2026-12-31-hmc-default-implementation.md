# HMC and optional marker proposals

Based on v3.8.0 (817e1ce6). The default opt-in sampler retains ordered packed
Gibbs sweeps, the centered slice update of the intercept and joint HMC for
the annotation slopes. It skips the exchange window cache and staged path.
Ordinary fits and standalone LocalBayesC keep their existing behavior.

The independent runMCMC keywords `local_exchanges` and `staged_proposals`
are false by default. Both require better mixing. Either uses the configurable
384-marker window. Local alone uses the exchange rounds setting (default 8).
Only Staged requires 500 adaptation passes. Users get a single informational
message for optional moves. Output records the choices and proposal counts.
Historical benchmark and exact-test calls explicitly request both moves.

Verified on Julia 1.13.5 with all 20,036 regular tests, the three extended
enumerated-support checks (41 assertions each), and the documentation build.
Covered all four option combinations, inactive keyword errors, logging,
metadata and unchanged ordinary sampling. On a fixed-seed 512-pass synthetic
example the full combination reproduced the v3.8.0 sample files, prior and
tuning outputs byte for byte. This verifies reproducibility on this example.
It does not establish a general cost or convergence advantage.
