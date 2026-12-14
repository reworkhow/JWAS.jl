# Shared packed CPU decoder implementation (#209)

The ordinary and fast-block CPU paths now use the same contiguous reader and four-call-per-byte decoder in [packed_cpu_decoder.jl](../../src/1.JWAS/src/markers/packed_cpu_decoder.jl). The ordinary workspace holds up to 32 columns. It seeks to the beginning once per sweep, reads the final group at its actual width, and reuses both buffers until the fit ends. The memory guard includes both allocations. The fit releases its workspace in a `finally` block.

Single-trait BayesA, BayesB, BayesC, BayesR, BayesL and RR-BLUP and both joint multi-trait BayesC samplers consume the decoded columns in the original order. The code retains each model's existing draw and residual update. The decoder can use multiple Julia threads on Julia 1.10 and later. Earlier Julia versions use serial decoding to preserve the sampler's random-number sequence. Random-access decoding remains available for starting values and other individual marker lookups.

The [pilot](../../benchmarks/reports/2026-12-13-packed-cpu-ordered-tiles/README.md) found small rounding differences when ordinary sweeps used a matrix of cross-products. The implementation therefore keeps immediate residual updates for ordinary sweeps. The existing fast-block schedule and its optional cross-product cache remain available. No new user settings are required.

## Verification

- The [focused tests](../../test/unit/test_packed_cpu_ordinary.jl) passed 257 checks on Julia 1.12.3 with one and four Julia threads, and on Julia 1.11.6 with four. They cover both centering modes, missing calls, byte and group tails, marker-specific priors, both multi-trait samplers, residuals, marker states, the next random draw, memory accounting and cleanup.
- The full suite with integration tests enabled passed 6,728 checks. The separate Metal and CPU run passed 3,992 checks on Apple silicon. The documentation built locally.
- The [production benchmark](../../benchmarks/reports/2026-12-13-packed-cpu-209/README.md) compares the previous implementation at `18ac94e6` with `4c83e8a8`. It includes scripts, machine and model settings, timings, resource measurements and comparisons by marker ID.
