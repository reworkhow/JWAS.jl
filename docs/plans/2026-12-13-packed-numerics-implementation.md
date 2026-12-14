# Packed genotype calculations and posterior summaries

## Changes

- **#205** Both packed converters count hard calls and use a shared calculation for QC and squared norms. Centering uses the stored Float32 mean and Float32 subtraction to reproduce decoded values. Products and weighted sums use Float64. The streaming scan still uses 24 bytes per marker for its counters. The packed file format is unchanged. Rebuild existing panels and use a new Gram cache path to obtain the corrected statistics.
- **#206** Packed multi-trait BayesC sampler II uses symmetric Float64 precisions once per sweep. Each inclusion pattern needs one precision factorization. The selected pattern reuses that factor to draw effects. Reversing the order in the factorization preserves the lower-triangular noise mapping in trait order. Sampler I and the update schedules are unchanged. The [timing report](../../benchmarks/reports/2026-12-13-packed-sampler-ii/README.md) covers full and restricted support.
- **#207** Regular and random regression fits share a normalized Welford update. The internal second-moment fields hold population variances over retained draws. The public columns and divisor remain unchanged. Two Float64 marker summary vectors require 16 MB per million SNPs per trait, up 8 MB for Float32 fits. The memory guard counts those vectors separately. Sampler draws retain their requested precision.
- **#208** The [workflow example](../src/manual/workflow.md#starting-values-for-two-traits) supplies eight marker starts after filtering a fixed SNP and two intercept starts. The test runs the example from the manual.
- **#209** The [CPU experiment](../../benchmarks/reports/2026-12-13-packed-cpu-ordered-tiles/README.md) compares two ordered tiling strategies with the ordinary packed CPU sweep. Only the standalone benchmark process enables them. Both visit each marker once per sweep. Production defaults and package options are unchanged.

## Checks

On the Apple M2 Ultra with Julia 1.12.3, 6,471 checks passed in the integration-enabled suite. A separate Metal-enabled selection passed 3,992 checks, including CPU comparisons. The sets overlap. The documentation build passed.

The packed conversion fixture exercises 50,000 individuals with ordinary, nearly constant, fixed and imputed markers. In a separate end-to-end check with 999,999 ones and one two, the stored norm was 0.999999, matching the Float64 sum over decoded calls rounded to Float32. This used a 250,000-byte payload for a single SNP.

The sampler II tests condition a joint Gaussian independently of the precision calculation. They cover all positive-probability labels, nearly singular covariances and overflow of direct determinants. The summary tests check constant and nearly constant draws, two sampler precisions, pedigree and residual variances, and marker summaries against retained binary draws joined by marker ID.

The larger independent posterior study (#210) and dedicated long-test CI job (#218) remain separate work.
