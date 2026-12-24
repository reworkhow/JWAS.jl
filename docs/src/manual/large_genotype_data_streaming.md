# Memory and I/O for large genotype panels

Use this page to budget disk space for conversion and RAM for an
ordinary marker sweep. Start with the
[storage and device guide](genotype_storage.md) to choose a workflow.
Check the [supported models and inputs](streaming_genotype_backend.md#Supported-Scope)
before converting a panel.

## Estimating genotype storage

Let `N` be the number of individuals and `P` the number of markers
**retained after QC**. For an upper bound on file space before QC, use
the input marker count. All sizes below use decimal units.

| Component | Bytes | 50,000 × 1 million | 500,000 × 2 million |
| --- | ---: | ---: | ---: |
| One dense Float32 matrix in RAM | `4 * N * P` | 200 GB | 4 TB |
| Two-bit calls on disk | `cld(N, 4) * P` | 12.5 GB | 250 GB |
| Temporary packed rows during low-memory conversion | `N * cld(P, 4)` | 12.5 GB | 250 GB |
| Packed CPU buffers for 32 markers | `32 * (cld(N, 4) + 4 * N)` | 6.8 MB | 68 MB |

Julia's `cld` rounds a division up to the next integer. Each marker
starts at a whole byte in the final file. The temporary file instead
starts each individual's row at a whole byte.

For your own panel, estimate the sizes in Julia.

```julia
N, P = 50_000, 1_000_000
dense_GB = 4 * N * P / 1e9
packed_GB = cld(N, 4) * P / 1e9
temporary_GB = N * cld(P, 4) / 1e9
cpu_buffers_MB = min(32, P) * (cld(N, 4) + 4 * N) / 1e6
```

With the default `conversion_mode=:lowmem`, allow room for both packed
files during conversion, plus the original input, IDs and marker statistics.
For the smaller example that means about 25 GB of additional space for
calls alone. Use `tmpdir` to direct temporary rows to another drive.
If you replace an existing panel, its old files must also fit until
JWAS publishes the new ones.

## What contributes to peak RAM?

**Dense CPU.** A single Float32 genotype matrix takes 4 bytes per call
and Float64 takes 8. Reading a text file, filtering markers, selecting
records or using non-unit weights can require additional arrays.
See [dense BayesC memory sharing](bayesc_shared_memory.md) and the
[marker memory calculations](memory_usage.md).

**Packed CPU.** JWAS reuses a buffer for the packed bytes and another
for the decoded Float32 calls. For a fixed number of individuals their
combined size stays constant once the panel reaches 32 SNPs. Per-marker
statistics, IDs, effects, posterior summaries and any annotations still
grow with the number of markers.

**Packed Apple GPU.** The default ordinary Metal sweep processes up to
256 SNPs at once. The `packed_block_size` option sets this width for
ordinary Metal sweeps only. At 50,000 individuals and one million
markers, a 256-SNP group uses about 51 MB for decoded calls. The
cross-products used to update later SNPs in each group take another
510 MB of host memory. Multiple traits share these arrays and require
additional residual and effect buffers.

For all three workflows, model terms, residuals, working allocations
and output add to process memory. The size of a decoding buffer alone
cannot predict the peak memory of a fit.

## File reads and operating system caching

With `storage=:packed`, the calls remain on disk throughout an analysis.
JWAS requests the full sequence of packed markers on each sweep. For
50,000 individuals and one million SNPs, that amounts to 12.5 GB in
31,250 groups for an ordinary CPU sweep. The physical amount read from
the drive depends on the operating system's file cache.

If the file fits in available RAM, the operating system may serve most
subsequent reads from memory. Under memory pressure it can release cached
pages and fetch them from disk again. The cache is managed separately
from JWAS's own buffers. Process memory alone cannot tell you how much
of the file is cached.

For a run that reads every byte from the drive, the ideal time for
I/O alone is the packed file size divided by sustained drive throughput.
For example, a 250 GB panel takes about 83 seconds per sweep at 3 GB/s,
or about 23 hours of disk reads over 1,000 sweeps. This calculation
assumes no cache hits and leaves out decoding, sampling and output.
A single-trait BayesC sweep still scales as `O(N * P)` for the marker
updates.

When comparing runs, measure the initial file check and model setup
separately from repeated sweeps. Record physical disk activity alongside
elapsed time and peak process memory. The
[JWAS performance guide](https://jwas-performance-guide.miniridge2.chatgpt.site/)
gives examples for different panel sizes.

## Benchmark Snapshot

The February 2026 manual recorded these figures for the earlier packed
implementation on an Apple M1 with eight CPU threads, macOS arm64 and
Julia 1.11.7. They illustrate how conversion and fitting costs were
reported. Current implementations and hardware can give different results.

### Conversion and fitting

The synthetic input contained 10,000 individuals and 5,000 markers
in an approximately 100 MB CSV. The fit used `chain_length=25` and
`burnin=5`.

| Step | Elapsed | Maximum RSS | Peak footprint |
| --- | ---: | ---: | ---: |
| Dense loading and fitting | 24.19 s | 1.396 GB | 1.352 GB |
| One-time packed conversion | 11.99 s | 1.367 GB | 1.144 GB |
| Packed fit after conversion | 20.70 s | 0.931 GB | 0.727 GB |

A separate conversion measurement with `/usr/bin/time -l` reported
approximately 11.8 s and 1.14 GB maximum RSS. The final two-bit file and
the temporary file each occupied about 12.5 MB.

The [original benchmark tables](https://github.com/reworkhow/JWAS.jl/blob/3d16a92d63c28ab9662743012681e9b0ad8acd9b/docs/src/manual/streaming_genotype_backend.md#benchmark-snapshot)
also include an early BayesC comparison. That report does not specify
how marker IDs were aligned. For a new comparison, join by marker ID
and verify that both sets of markers match before comparing effects.
