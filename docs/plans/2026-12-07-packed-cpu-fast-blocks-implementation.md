# Packed CPU fast blocks implementation

The standard `runMCMC` entry point now accepts sequential packed CPU fast
blocks with single-trait Float32 BayesC and unit residual weights. Automatic
and explicit block boundaries follow the existing fast-block schedule. The
memory guard accounts for a packed staging buffer, one reusable Float32
genotype tile, the work vectors, and all within-block Gram columns.

The CPU sampler decodes disjoint SNP columns in parallel on Julia 1.10 and
later. Older Julia versions decode serially to preserve the seeded draw
sequence when building or loading a Gram cache. BLAS builds a symmetric
Gram matrix and projects the residual before the CPU executes the ordered
marker visits. It then applies the net change to the residual once per
block. The sampler specializes its inner loop on the effect and prior
array types. It clears large workspace references when a fit ends or cache
setup fails so completed decoder tasks release their tile and Gram buffers
before the next fit.

CPU and Metal now share the core Gram-cache reader and writer, version-three
layout rules, and packed diagonal handling. Existing compatible caches are
reusable on the same packed source. The CPU builder validates the finite
dosage bounds and the packed diagonal before publishing a cache.

The focused CPU tests cover exact seeded replay, keyed dense parity,
partial blocks, incompatible caches, and memory limits. The packed API also
checks that at least one posterior draw can be saved after burn-in.
The standard suite passed 2,561 checks. The focused CPU and Metal suite
passed 187 checks, including cache reuse in both directions. The
documentation built successfully.

The [CPU and Metal benchmark](../../benchmarks/reports/2026-12-07-packed-cpu-vs-metal-fast-blocks.md)
records measured full-width passes, the 100,000-setting projections, and
separate Gram build timings.
