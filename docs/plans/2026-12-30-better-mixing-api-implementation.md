# Joint mixing implementation and validation

## Decision

Offer `better_mixing::Bool=false` in `runMCMC`. The option is experimental
and independent of the choice of `fast_blocks`. The only supported enabled
configuration currently requires ordered 16-marker blocks. See the
[manual](../src/manual/annotated_bayesc.md) for the prior, restrictions
and runnable loop. The package has no dependency on the research driver.

## Implementation

- Keep the original marker annotation layout. Wrap it only for an explicit
  `BayesCProbit` configuration. Preserve legacy trace-plan fields, file names
  and RNG consumption when no new features are requested. With an explicit
  prior, `:auto` selects slice sampling when the flag is off. Configured
  conditional kernels and stand-alone local updates remain available separately.
- At opt-in, reject incompatible fits before creating the output directory.
  Reserve chain-local memory for grouped profiles, joint HMC and staged proposals.
  The HMC kernel uses the induced joint prior precision after centering and
  transforms draws back to their original scale for storage and reporting.
- Apply local support updates in shifted windows. Select one joint proposal
  per pass after initialization. Compute the forward and reverse ratio on
  a proposed state and commit it only after acceptance. Both branches use
  the full individual residual. Adapt slope proposals through pass 500 and
  freeze them before recording any draws. Every slope continues to receive
  its ordinary joint HMC update.
- Account for the workspace in the memory guard and coefficient traces in
  the disk guard. Return separate summaries for local moves, HMC, both
  proposal branches and the frozen slope settings.

## Checks and remaining scope

The integration-enabled suite passed 14,752 checks on Julia 1.13.5. The
six targeted test files also passed 6,756 checks on Julia 1.11.6 and again
on Julia 1.13.5 with bounds checking and two Julia threads. The
[standalone numerical test](../../test/extended/better_mixing_exact.jl)
passed 21 checks. The manual built locally and its example ran with two
seeds and a shortened schedule. See the [synthetic comparison](../../benchmarks/reports/2026-12-30-better-mixing.md)
for compatibility checks and all 41 convergence diagnostics. The release
checkout and candidate were loaded in separate Julia processes.

These checks cover specific CPU environments. Cross-platform CI, whole-genome
scaling, continuous-feature support for the joint kernel, and the mixing of
individual indicators under strong linkage disequilibrium remain separate
questions. The controls and results justify review of an opt-in feature.
