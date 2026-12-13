# BayesC benchmark after the mixed-model fix

This rerun uses commit `fb6a14ca` on the Apple M2 Ultra with 64 GiB of unified memory. It covers 50,000 and one million individuals. The target marker count is one million in both cases. The stock packed CPU and dense Float32 fits use an isolated copy of the commit. The Metal option runs with the local experimental extension, and parallel packed decoding runs with the earlier benchmark prototype. All four methods use the committed mixed-model and training-row code.

The fits use one intercept, a single trait, unit residual weights, Julia 1.11.6, eight Julia threads, and four OpenBLAS threads. The same synthetic calls and phenotype generator are used as in the earlier runs. Exclusion probabilities of 0.99 and 0.10 with seeds 73 and 314 represent sparse and high inclusion. Each fit uses two to four ordinary sweeps and records online summaries. Marker draw files, EBVs, and heritability are suppressed. Packed Metal and parallel CPU use 256-SNP tiles.

Steady sweep times average the intervals after sweep 1. For smaller SNP panels, target sweep time scales by one million divided by the panel width. The 5,000-sweep projections multiply the target sweep time by 5,000 and exclude one-time input preparation and setup. The dense projections assume a host that keeps the matrix resident and sustains comparable memory bandwidth. The SSD projections assume sustained throughput comparable to the internal SSD pilot.

The one-million-individual SSD measurements use fresh APFS clones of the packed fixture, with `F_NOCACHE` enabled on the file descriptors. Disk counters check that the data was read from storage. The target packed file sizes are 12.5 GB for 50,000 individuals and 250 GB for one million. The equivalent Float32 matrices are 200 GB and 4 TB. The internal SSD has insufficient room for the 250 GB fixture, so the one-million-individual runs use smaller SNP panels.

The earlier one-million-individual pilot already bypassed the quadratic mixed-model operations through temporary overrides. This rerun checks whether the committed code recovers the throughput measured in that pilot. The [fix benchmark](2026-12-07-single-trait-mme-scaling.md) records the separate before-and-after measurement of the old mixed-model operation.

## 50,000 individuals

| Method | Measured SNPs | Measured seconds per sweep, sparse / high | Seconds per sweep at one million SNPs | Projected 5,000 sweeps |
| --- | ---: | ---: | ---: | ---: |
| Dense Float32, resident | 100,000 | 0.373 / 0.540 | 3.73 / 5.40 | 5.18 / 7.50 hours |
| Stock packed CPU, cached | 1,000,000 | 36.895 / 39.444 | 36.90 / 39.44 | 51.24 / 54.78 hours |
| Parallel packed CPU, cached | 1,000,000 | 6.111 / 8.793 | 6.11 / 8.79 | 8.49 / 12.21 hours |
| Packed Metal, cached | 1,000,000 | 4.248 / 4.246 | 4.25 / 4.25 | 5.90 / 5.90 hours |

The stock packed CPU fits used two sweeps per case, so they contribute one steady interval per seed. The Metal and parallel packed CPU fits each used three sweeps per case. The dense fits used four sweeps per case. On the same 100,000-SNP resident pilot and thread settings, dense sweep times fell from 0.574 / 0.791 s in the [earlier thread-scaling pilot](2026-12-06-bayesc-thread-scaling.md) to 0.373 / 0.540 s.

## One million individuals

| Method | Measured SNPs | Measured seconds per sweep, sparse / high | Projected seconds per sweep at one million SNPs | Projected 5,000 sweeps |
| --- | ---: | ---: | ---: | ---: |
| Dense Float32, resident | 2,048 | 0.075 / 0.121 | 36.80 / 58.86 | 2.13 / 3.41 days |
| Stock packed CPU, cached | 8,192 | 5.657 / 6.112 | 690.49 / 746.09 | 39.96 / 43.18 days |
| Parallel packed CPU, cached | 32,768 | 2.875 / 4.022 | 87.74 / 122.73 | 5.08 / 7.10 days |
| Parallel packed CPU, SSD-backed | 32,768 | 3.280 / 4.249 | 100.10 / 129.68 | 5.79 / 7.50 days |
| Packed Metal, cached | 32,768 | 2.108 / 2.142 | 64.33 / 65.35 | 3.72 / 3.78 days |
| Packed Metal, SSD-backed | 32,768 | 2.419 / 2.579 | 73.84 / 78.72 | 4.27 / 4.56 days |

Each packed fit used three sweeps. The initial three-sweep dense pilot averaged 0.0665 / 0.123 s per sweep. The dense row uses an independent twelve-sweep repeat of the same 2,048-SNP fits to reduce the effect of short-interval timing fluctuations.

The disk counters recorded 62,606 MiB for the two SSD-backed Metal fits, compared with 62,500 MiB expected for six sweeps plus two Gram setup scans. The SSD-backed parallel CPU fits recorded 46,956 MiB, compared with 46,875 MiB expected for six sweeps.

The packed Metal benchmark process reached 2.37 GiB RSS at the end of the 50,000-individual runs and 2.87 GiB after the one-million-individual runs. The same process reached 4.27 GiB by the end of the parallel CPU fits. These are cumulative process high-water marks and exclude the filesystem cache. Metal allocations can overlap process memory on this unified-memory machine.

## Output checks

The 22 paired comparisons matched all expected normalized marker keys and all three saved summary fields exactly. This includes the 50,000-individual full-width Metal and parallel CPU fits compared with their previous runs, and cached versus SSD-backed fits at one million individuals. Each pair was joined by marker ID, checked for duplicate and missing keys, and sampled at the first, middle, and last fixture markers before comparing values.

The two stock packed 50,000-individual runs each preserved all one million expected unique marker IDs and two saved residual-variance draws. The earlier stock runs used a different number of sweeps, so the verification here checks each run against the fixture.
