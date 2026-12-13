# BayesC pilot with one million individuals

One million individuals and one million SNPs contain one trillion genotype calls. The genotype matrix alone would be **4 TB** in Float32 or **250 GB** in the current 2-bit packed format. The test Mac has 64 GiB of unified RAM and less than 250 GB of available disk space. The pilots therefore use the full one million individuals with 8,192 or 32,768 SNPs, and extrapolate to the target SNP count.

## Production entry points and pilot adjustments

The fits use single-trait Float32 BayesC with an intercept and unit residual weights, through `get_genotypes` and `runMCMC`. The Apple M2 Ultra runs Julia 1.11.6, Metal.jl 1.13.0, eight Julia threads, and four OpenBLAS threads. Synthetic 0/1/2 calls and phenotypes follow the [earlier packed BayesC benchmark](2026-12-06-packed-bayesc-5000-sweeps.md). The sparse case uses fixed exclusion probability 0.99 with seed 73. The high-inclusion case uses 0.10 with seed 314. Each fit completes three ordinary sweeps. Per-SNP draw files, EBVs, and heritability output are disabled. The sampling projections use the mean of sweeps 2 and 3 and exclude input conversion and setup.

Profiling the checkout at one million rows identified three operations before the genotype update could finish. The benchmark process applies equivalent replacements for these operations through temporary method overrides.

| Observed operation | Benchmark replacement |
| --- | --- |
| Scan all training indices for each phenotype row and model term | Build a Boolean mask once by setting the selected indices |
| Form a weighted sparse design intermediate during mixed-model setup with all weights equal to one | Use `X' * X` and `X' * y` |
| Form `X' * Diagonal(weights)` before every residual right-hand-side update with all weights equal to one | Use `X' * residual` |

The exact repeated right-hand-side expression took 0.84 s at 100,000 rows and 3.27 s at 200,000 rows in an isolated intercept test. Both produced the same right-hand side as the unit-weight shortcut. Quadratic extrapolation gives about **82–84 additional seconds per sweep** at one million rows, or about **4.7–4.9 days** over 5,000 sweeps. The observed stack trace entered scalar sparse insertion in Julia 1.11.6. The marker sweep projections assume this overhead is removed and apply to the tested unit-weight, single-trait intercept model.

## Verifying SSD-backed reads

The 32,768-SNP packed pilot is 8.192 GB and fits comfortably in the Mac's file cache. SSD-backed fits start from separate APFS clones of the same fixture and turn off data caching for the packed file descriptor with Darwin's `F_NOCACHE`. Device I/O counters verify traversal from storage. Changing the flag on the already-cached source file still served those pages from RAM, so that measurement is excluded from the SSD scenario.

The timing projections scale by the ratio of one million SNPs to the pilot width. The SSD projection assumes the full-size file and storage device sustain the pilot's read throughput. Fixed per-sweep work is also scaled by this ratio, which can make the small-width projection conservative.

## Results at 32,768 SNPs

The two sweep times in each cell are the sparse and high-inclusion cases. Steady-state time is the interval from the completion of sweep 1 to the completion of sweep 3, divided by two.

| Method and storage path | Measured pilot time per sweep | Projected seconds per sweep at one million SNPs | Projected 5,000 sweeps |
| --- | ---: | ---: | ---: |
| Packed Metal, cached | 2.076 / 2.213 s | 63.4 / 67.5 | 3.67 / 3.91 days |
| Packed Metal, SSD-backed | 2.578 / 2.576 s | 78.7 / 78.6 | 4.55 / 4.55 days |
| Parallel packed CPU, cached | 2.949 / 4.077 s | 90.0 / 124.4 | 5.21 / 7.20 days |
| Parallel packed CPU, SSD-backed | 3.158 / 4.302 s | 96.4 / 131.3 | 5.58 / 7.60 days |

Disk counters during the Metal runs recorded about 62,916 MiB of traffic over two SSD-backed fits. The expected packed payload is 62,500 MiB for six sweeps and two Gram setup scans. The counters during the CPU runs recorded about 47,320 MiB against 46,875 MiB of packed payload for six sweeps. The small differences include other device traffic. These tests project the performance of this SSD and access pattern.

The process RSS high-water mark was 2.40 GiB by the end of the packed Metal runs and 4.45 GiB by the end of the parallel CPU runs. Both methods ran in the same warmed process, so the measurements include earlier allocations. At the end of the 32,768-SNP Metal fits, Metal reported 1.02 GiB of device allocations. The high-water mark and device allocations can overlap on unified memory.

For cached versus SSD-backed reads, both methods produced identical saved means, standard deviations, and inclusion frequencies after joining all 32,768 unique normalized marker keys in each case. The comparison samples `snp1`, `snp16385`, and `snp32768` before computing errors. Metal versus parallel CPU differences were consistent with numerical differences in the reductions. Mean effect RMSE was 1.66e−7 for the sparse case and 2.23e−5 for the high-inclusion case. Inclusion frequency differed for zero and 21 SNPs, respectively, over three sweeps.

## Additional CPU and width checks

| Method and pilot width | Measured time per sweep, sparse / high inclusion | Projected 5,000 sweeps, sparse / high inclusion |
| --- | ---: | ---: |
| Packed Metal cached, 8,192 SNPs | 0.596 s / — | 4.21 days / — |
| Parallel packed CPU cached, 8,192 SNPs | 0.735 / 1.041 s | 5.19 / 7.35 days |
| Original packed CPU cached, 8,192 SNPs | 5.544 / 6.675 s | 39.16 / 47.15 days |
| Dense Float32 resident, 2,048 SNPs | 0.109 / 0.116 s | 3.07 / 3.28 days |

All CPU cases use four BLAS threads. The original packed CPU row uses JWAS's original one-marker decoder. The parallel CPU row uses the [benchmark-only parallel tile decoder](2026-12-07-packed-bayesc-parallel-decode.md).

The first dense pilot used an 8,192-SNP matrix of 32.768 GB and ran during heavy macOS memory compression, with 9.61 and 11.58 s per sweep. The 2,048-SNP pilot used an 8.192 GB matrix and supplied the resident dense projection. This projection assumes a host can hold the 4 TB Float32 matrix with effective bandwidth comparable to the small pilot.

The original and parallel CPU decoders matched all three saved summary fields at all 8,192 normalized marker keys in both cases. In the 8,192-SNP dense versus parallel packed comparison, inclusion frequencies matched at all keys and effect RMSE was below 6.5e−8 in both cases. For each join, the expected key count, absence of duplicates, exact keys, and sample rows were checked before computing the differences.

## Memory and storage at the target size

Each packed sweep reads 250 GB of genotype calls, for 1.25 PB of logical reads over 5,000 sweeps. If all reads come from storage, 3 GB/s sustains one scan in about 83 s and accounts for 4.82 days of read time over the run. Compute and I/O can overlap, so this read time alone does not give total wall time.

| Method | Main genotype and workspace payloads |
| --- | --- |
| Resident dense Float32 | 4 TB genotype array, plus analysis allocations |
| Original packed CPU | 250 GB file, a 4 MB decoded marker and 250 kB packed marker buffer |
| Parallel packed CPU prototype, 256 SNPs | 250 GB file and 1.088 GB of reusable decoded and packed tile buffers |
| Packed Metal, 256 SNPs | 250 GB file and 1.602 GB of workspace, including about 510 MB of triangular Gram cache |

Workspace sizes exclude phenotypes, IDs, SNP sidecars, sampler arrays, Julia runtime, and OS file cache. Metal's largest decoded tile is 1.024 GB. The pilot allocated it successfully at the full one-million-row dimension.

At this shape, the low-memory CSV converter would need about 250 GB for its intermediate spool and 250 GB for the final file, in addition to the source CSV. The short-field CSV itself is about 2 TB. The current converter also falls back to scattered writes for this row count. Exporting or converting marker-major packed genotypes upstream avoids this bottleneck in the sampling job.
