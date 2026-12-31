# Configurable windows and rounds in annotated BayesC

This change builds on [PR #230](https://github.com/reworkhow/JWAS.jl/pull/230)
at `0109ff3e`. The sampler keeps the prior selection from that commit, including
the default IG(3, 0.08) with better mixing and the explicit prior overrides.

## Settings

`runMCMC` accepts `better_mixing_window` and `better_mixing_rounds`. They
default to 384 and 8 when mixing is enabled. Both require positive integers.
The window must fit in the marker panel. Users can specify either setting
alone. Omitting `fast_blocks` with better mixing selects automatic sizing.
Specifying an integer keeps that width. Both features remain off by default.

## Implementation

The two exchange origins are separated by half a window, rounded down to a
marker. Both local exchanges and staged proposals use these partitions.
If neither partition splits a Gibbs block, the sampler retains the combined
scan, including for the existing 16/384/8 configuration. Otherwise a complete
exchange scan precedes the Gibbs scan on eligible passes. This preserves the
requested number of Gibbs updates for blocks that span window boundaries.
The two scans share the live individual residual.

The memory guard counts the extra Gibbs workspace when needed. If the
unshifted grid is identical, both scans reuse that workspace. The output
records the resolved widths, rounds and whether the scans run separately.
The additional scan and cache can increase runtime and memory use.

## Verification on Julia 1.13.5

- All 73 checks in `test/unit/test_mixing_schedule.jl` passed without
  loading observations or sampling. They include the 210/384 configuration,
  a wider Gibbs block, an odd window and an offset that splits a block.
- A separate set of 49 checks passed for Julia parsing, keyword availability,
  prior resolution and report fields using predefined values.
- The manual built successfully with doctests disabled. Documenter used its
  fallback branch name and skipped deployment.
- Before merging, the full suite with integration tests passed 19,687
  checks, including the packed local sweeps against a dense reference and
  the better-mixing fits. The run with optional Metal tests passed 21,326
  checks. All five extended cases and 164 exact-posterior checks passed.

See the [follow-up verification](2026-12-31-fast-block-output-frequency-implementation.md)
for the sampler and output checks run before merging.
