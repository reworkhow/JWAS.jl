# Packed genotype interface and compatibility

## Public API

`prepare_packed_genotypes` and `prepare_streaming_genotypes` refer to the
same Julia function. A caller can give `output_prefix="cattle"` once and
use `get_genotypes("cattle", G; storage=:packed)` in later sessions.
The return value is still the absolute prefix, and omitting the prefix
still appends `_stream` to the input stem.

`get_genotypes` accepts `:packed` and `:stream` for the same two-bit
reader. The internal `storage_mode` remains `:stream` for compatibility
with existing code. The memory estimator accepts both spellings too.
`runMCMC` resolves `compute` and the existing `packed_compute` before
model setup. Omission selects CPU. Matching values are accepted and a
conflict raises an `ArgumentError` before output creation.

The startup messages show storage and the selected packed device.
Dense CPU remains the default. The file layout, conversion modes,
sampling logic, fast blocks and cache behavior are unchanged.

## Manual

The storage guide uses the same packaged dataset for dense CPU, packed
CPU and packed Apple GPU. The supporting pages cover model restrictions,
preparation, decoding, operating system caching and memory accounting.
The advanced block page now holds the reusable Gram file example.
The former preparation function's API anchor still resolves.

## Verification on Apple M2 Ultra with Julia 1.13.5

- Ran `julia --project=. --startup-file=no test/runtests.jl` with
  `RUN_INTEGRATION_TESTS=true` and `RUN_METAL_TESTS=true`. All 9,447
  checks passed. After polishing the messages and help, added two
  assertions for alias identity and memory estimates and reran the
  dedicated interface tests with Metal. All 34 passed.
- Executed all three examples from the new guide, including the optional
  Metal fit. Each returned 964 marker rows for 400 individuals.
- Ran `julia --project=docs --startup-file=no docs/make.jl` and checked
  local links in the rendered manual, including both function anchors.

## Cross-version file reuse

Used the bundled `simulated_annotations` genotype and phenotype CSVs
with a single-trait BayesC intercept model and genetic and residual
variance inputs of 1.0. JWAS v3.5.0 (`3d16a92d`) prepared one panel.
A separate Julia session opened that same panel with the new names.
For each version, CPU and Metal each ran seeds 177 and 178 with 100
iterations, 20 burn-in iterations, a sample every two iterations, one
Julia compute thread and one BLAS thread.

For each device and seed, checked both sets of 964 marker rows against
the input header, normalized the IDs, and joined on trait and marker ID.
All four joins retained exactly 964 unique keys without drops. Inspected
m10 and m183 in each join. The CPU m10 estimate for seed 177 was
0.03236382976174354 in both versions. The Metal m10 estimate for that
seed was 0.03236382380127908 in both versions. All 11,568 paired values
for estimates, standard deviations and model frequencies matched exactly
within device across versions. This verifies compatibility for this
example. It does not assess speed or convergence.
