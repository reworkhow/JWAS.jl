# Metal packed BayesC on Apple M2 Ultra

The benchmark uses the production `get_genotypes(...; storage=:stream)` and `runMCMC(...; packed_compute=:metal)` entry points on the same 50,000-individual, one-million-SNP synthetic fixture as the previous packed CPU measurements. The M2 Ultra used Julia 1.11.6, Metal.jl 1.13.0, one Julia thread, and one BLAS thread. A small packed fit warmed up each fresh process. The sparse and high-inclusion cases use fixed exclusion probabilities of 0.99 and 0.10 and seeds 73 and 314, respectively. Both cases update posterior summaries every sweep and suppress raw marker-effect draws, EBVs, and heritability output.

The GPU processes one packed tile at a time, with one SNP visit per ordinary sweep. The timed steady intervals begin after the first sweep. Setup includes building the within-tile Gram cache. Packed-file creation is a separate one-time operation. The CPU reference timings are the previously measured [original sampler](2026-12-06-packed-bayesc-5000-sweeps.md) and [byte-wise decoder trial](2026-12-06-packed-bayesc-cpu-decoder.md) on the same host, with the same fixture and controls.

## Tile pilot

With 50,000 individuals and 100,000 SNPs, the sparse pilot took 0.729 seconds per sweep with 256-SNP tiles and 0.704 seconds per sweep with 512-SNP tiles. The full-size benchmark uses 256 SNPs per tile for the smaller cache. The final implementation stores only the entries below the diagonal because a SNP's draw updates the projections of later SNPs in the tile. For one million SNPs the 256-SNP cache is 510,097,920 bytes, down from 1,024,196,608 bytes for the full square cache. The packed staging and decoded tile buffers are about 3.2 MB and 51.2 MB respectively.

## Full-size results

Each Metal case completed three full sweeps. The timing uses sweeps 2 and 3, with the projection obtained by multiplying their average time by 5,000.

The [thread-scaling follow-up](2026-12-06-bayesc-thread-scaling.md) repeats the full-size comparison with eight Julia threads and four BLAS workers. The table below records the original one-thread host settings.

| Case | Original packed CPU per sweep | CPU decoder trial per sweep | Metal per sweep | Metal setup | Projected Metal 5,000 sweeps |
| --- | ---: | ---: | ---: | ---: | ---: |
| Sparse | 38.76 s | 14.37 s | 4.46 s | 6.35 s | 6.19 h |
| High inclusion | 45.17 s | 20.46 s | 4.51 s | 6.35 s | 6.27 h |

The triangular cache lowered peak process RSS for the sparse Metal run from 2.81 to 2.31 GiB, with steady time staying around 4.46 seconds per sweep. The high-inclusion run peaked at 2.32 GiB. Sampled Metal allocations peaked at 55.7 MiB. Apple unified-memory statistics can overlap, so these figures are reported separately. The 12.5 GB packed file stays on disk and the OS can use additional memory for its file cache.

## Numerical checks

The small-fixture CPU-versus-GPU tests passed with missing calls, nonzero starting effects, and partial tiles. At full size, both comparisons joined exactly one million unique normalized `Marker_ID` keys and inspected the joined entries for `snp1`, `snp500001`, and `snp1000000`. The sparse and high-inclusion effect RMSE values were 0.000417 and 0.00000198, respectively. Mean inclusion differed at 5,846 and 13 SNPs, respectively, over the three saved draws. The order of operations and Float32 reductions change some seeded decisions over a long marker sweep. The short runs provide timing and numerical checks, with posterior convergence left to production analysis.
