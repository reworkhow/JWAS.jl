# Julia and BLAS thread scaling for ordinary BayesC

The experiment separates Julia worker threads from OpenBLAS threads. All fits use ordinary single-trait BayesC with one visit per SNP per sweep. The dense Float32, packed CPU decoder trial, and packed Metal fits use the same fixture and `runMCMC` entry point. The benchmark runs on an Apple M2 Ultra with Julia 1.11.6, OpenBLAS 0.3.27, and Metal.jl 1.13.0. The packed CPU trial changes reading and decoding. The Metal fit uses 256-SNP tiles and the triangular Gram cache.

The 100,000-SNP pilot uses the same 50,000 individuals as the full one-million-SNP workload, so the per-SNP vectors have the target length. The dense matrix stays resident at pilot scale. The full-size dense matrix needs 200 GB and exceeds the host's RAM. The sparse and high-inclusion cases use fixed exclusion probabilities of 0.99 and 0.10 and seeds 73 and 314. Each case verifies its retained SNP IDs, number of sweeps, and finite estimates. The timed paths enable online summaries and disable per-draw effect files, EBVs, and heritability output.

## Individual vector operations

The median of three timings for 4,096 operations on 50,000-element Float32 vectors is reported per call. The loop rotates through 1,024 contiguous columns. Each operation and thread count was warmed before timing.

| BLAS threads | Dot product | Residual AXPY update |
| ---: | ---: | ---: |
| 1 | 5.22 µs | 6.66 µs |
| 2 | 4.23 µs | 4.64 µs |
| 4 | 3.42 µs | 3.44 µs |
| 8 | 3.23 µs | 3.58 µs |
| 16 | 11.88 µs | 11.86 µs |

The corresponding OpenBLAS ARM64 routines can dispatch to multiple workers at this vector length. The measured benefit depends on the worker count and hardware. [OpenBLAS dot](https://github.com/OpenMathLib/OpenBLAS/blob/v0.3.27/kernel/arm64/dot.c#L73-L105) · [OpenBLAS AXPY](https://github.com/OpenMathLib/OpenBLAS/blob/v0.3.27/interface/axpy.c#L85-L113)

## Production sampler at 100,000 SNPs

Each pilot completed four ordinary sweeps. Values are seconds per sweep averaged over sweeps 3 and 4 after setup. The two values in each cell are the sparse and high-inclusion cases in that order.

| Julia threads | BLAS threads | Dense Float32 | Packed CPU decoder trial | Metal |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 0.7915 / 1.4560 | 1.6150 / 2.2360 | 0.6165 / 0.6330 |
| 1 | 4 | 0.5785 / 0.7920 | 1.4475 / 1.6175 | 0.6395 / 0.6480 |
| 1 | 8 | 0.5645 / 0.8330 | 1.6940 / 2.1150 | 0.6540 / 0.6530 |
| 8 | 1 | 0.7970 / 1.4665 | 1.6055 / 2.2305 | 0.6455 / 0.6300 |
| 8 | 4 | 0.5735 / 0.7910 | 1.4680 / 1.7400 | 0.6410 / 0.6525 |

At one Julia thread, four BLAS threads reduced dense sweep times by 27% and 46% and packed CPU trial times by 10% and 28% in the respective cases. Julia workers alone made little difference to the same-chain sampler. The BLAS workers operate inside the dot products and residual updates, while the next marker still depends on the preceding marker's residual. Metal performs the tile projections and residual updates on the GPU, so host BLAS worker count has little influence here.

Scaling the dense four-BLAS-thread pilot linearly by SNP count gives about 8–11 hours for 5,000 sweeps at one million SNPs. This estimate requires a machine that can keep the 200 GB matrix resident with similar effective bandwidth. It covers sampling after input preparation.

## Full-size packed CPU and Metal reruns

At 50,000 individuals and one million SNPs, both new fits ran with eight Julia threads and four BLAS threads. The one-Julia-thread, one-BLAS-thread reference values come from the [packed CPU decoder trial](2026-12-06-packed-bayesc-cpu-decoder.md) and the [Metal benchmark](2026-12-06-packed-bayesc-metal.md) on the same machine and synthetic fixture. The full-size fits completed three sweeps each. Times average sweeps 2 and 3.

| Method | Inclusion case | 1 Julia / 1 BLAS | 8 Julia / 4 BLAS | Projected 5,000 sweeps with 8 / 4 |
| --- | --- | ---: | ---: | ---: |
| Packed CPU decoder trial | Sparse | 14.37 s | 12.73 s | 17.68 h |
| Packed CPU decoder trial | High inclusion | 20.46 s | 15.14 s | 21.02 h |
| Metal | Sparse | 4.46 s | 4.34 s | 6.03 h |
| Metal | High inclusion | 4.51 s | 4.39 s | 6.10 h |

Four BLAS workers reduced full-size packed CPU times by 11% and 26% across the sparse and high-inclusion cases, respectively. The pilot showed little contribution from Julia workers by themselves. With the higher host-thread setting, the Metal sweeps were 2.9–3.4 times as fast as the packed CPU decoder trial. The full-size timings are from consecutive sweeps after the first on the M2 Ultra, with packed-file preparation outside the timer.
