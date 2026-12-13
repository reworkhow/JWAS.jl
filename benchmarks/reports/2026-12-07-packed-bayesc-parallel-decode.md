# Parallel tile decoding for packed BayesC

This benchmark tests a CPU prototype through the production `get_genotypes(...; storage=:stream)` and `runMCMC` entry points. The prototype reads a contiguous tile of 2-bit calls, decodes its columns into a reusable Float32 buffer with eight Julia threads, then visits the decoded SNPs in their original order. It uses the existing BayesC marker update and residual calculation with four OpenBLAS threads. Decoding workers share the packed bytes for reading and write to separate columns. One thread handles file I/O. The prototype runs from the benchmark process and requires no changes to the JWAS source.

The M2 Ultra host, Julia 1.11.6, synthetic fixture, and sampler controls match the [thread-scaling benchmark](2026-12-06-bayesc-thread-scaling.md). All cases use 50,000 individuals. The two priors fix exclusion at 0.99 and 0.10 with seeds 73 and 314, respectively. Each sweep visits every SNP once. The fits keep online marker summaries and suppress per-draw marker files, EBVs, and heritability calculations.

## Tile width at 100,000 SNPs

The same process runs a five-sweep fit for each combination, with small warmups before timing. The values are total seconds inside `runMCMC`, including setup and final output.

| Decoder | Sparse | High inclusion |
| --- | ---: | ---: |
| Byte-wise decoder with packed read-ahead | 8.19 s | 9.43 s |
| Parallel decode, 64 SNPs per tile | 5.33 s | 6.63 s |
| Parallel decode, 256 SNPs per tile | 5.04 s | 6.20 s |

The 256-SNP tile uses a 51.2 MB Float32 buffer and 3.2 MB of packed staging. Both trial widths produced identical saved marker means, standard deviations, and inclusion frequencies to the CPU reference in both pilot cases.

## Full-size comparison at one million SNPs

Each method below uses eight Julia threads and four BLAS threads. The 256-SNP CPU prototype completes three full sweeps for each prior and seed. Steady-state times average sweeps 2 and 3. The 5,000-sweep projections multiply those times by 5,000 and exclude initial CSV-to-packed conversion and setup. They measure sampling throughput. Posterior convergence requires longer runs.

| Method | Steady seconds per sweep, sparse / high inclusion | Projected 5,000 sweeps, sparse / high inclusion | Peak process RSS |
| --- | ---: | ---: | ---: |
| Packed byte-wise CPU decoder with read-ahead | 12.73 / 15.14 | 17.68 / 21.02 h | 1.75–1.79 GiB |
| Packed parallel CPU decoding, 256 SNPs per tile | 6.43 / 8.80 | 8.92 / 12.22 h | 1.53–1.59 GiB |
| Packed Metal, 256 SNPs per tile | 4.34 / 4.39 | 6.03 / 6.10 h | 2.34–2.35 GiB |

The CPU prototype cut sweep time by 42–50% against the earlier CPU trial. Metal was 1.5–2.0 times as fast as the parallel CPU prototype across these cases. Peak RSS is the process high-water mark at each fit's end. The older CPU and Metal fits ran in a process that warmed both methods. The parallel decode fit ran in a fresh process with CPU warmups, so process memory includes different warmup allocations. Every packed method uses the same 12.5 GB genotype file. Filesystem cache can increase system RAM usage beyond process RSS.

## Marker comparison

The two full-size comparisons normalize IDs and join by `Marker_ID`. Each file contains all one million expected unique keys. Both joins retain all one million markers without omissions or duplicates. Inspecting `snp1`, `snp500001`, and `snp1000000` confirmed the alignment before computing differences.

| Case | Marker ID | Reference and parallel mean | Reference and parallel SD | Reference and parallel inclusion frequency |
| --- | --- | ---: | ---: | ---: |
| Sparse | snp1 | 0.116377175 | 0.009847488 | 1.0 |
| Sparse | snp500001 | 0.0 | 0.0 | 0.0 |
| Sparse | snp1000000 | 0.0 | 0.0 | 0.0 |
| High inclusion | snp1 | 0.0047373585 | 0.0017301514 | 1.0 |
| High inclusion | snp500001 | -0.0013701761 | 0.00047464212 | 1.0 |
| High inclusion | snp1000000 | -0.0021884618 | 0.0009932002 | 1.0 |

The maximum absolute difference and RMSE are both zero for all three saved fields in both cases. The checked fits each saved the expected three residual variance draws.
