# Dense fast blocks with a 100,000 chain-length setting

This benchmark supplies the dense fast-block row for comparison with the [5,000 ordinary-sweep BayesC rerun](2026-12-07-bayesc-after-mme-fix.md). The target genotype matrix contains one million SNPs at either individual count. It uses the single-trait BayesC implementation from commit `fb6a14ca` on an Apple M2 Ultra with Julia 1.11.6, eight Julia threads, and four OpenBLAS threads.

The fitted model has an intercept and unit residual weights. The simulated genotypes, phenotype generator, and fixed exclusion priors match the ordinary-sweep rerun. At each individual count the main pilot includes exclusion probability 0.99 with seed 73 and 0.10 with seed 314. It uses a resident, centered Float32 genotype matrix. Per-draw marker files, EBVs, and heritability calculations are suppressed. The high-inclusion case is repeated with a wider panel to check throughput scaling.

Each pilot runs eight outer passes, averages passes 2–8 for steady sampling, and verifies the expected count of saved draws and the exact set of unique marker IDs for the panel. Every pilot SNP panel is a multiple of its default block width. The code asserts that JWAS uses the supplied dense matrix directly and that Gram-cache size agrees with the block dimensions.

The full-size sampling projection multiplies the measured time per outer pass by the ratio of target to pilot SNP counts, then by the target number of outer passes. It assumes similar active-marker workloads and effective bandwidth on a machine with enough RAM to hold the target matrix and its Gram cache.

| Individuals | Default block width | Outer passes at `chain_length=100_000` | Full dense matrix | Full Gram cache |
| --- | ---: | ---: | ---: | ---: |
| 50,000 | 223 | 448 | 200 GB | 0.892 GB |
| 1 million | 1,000 | 100 | 4 TB | 4 GB |

An outer pass is a traversal of all marker blocks. Each full block repeats its local Gibbs updates once per SNP in that block before moving on. Variance components and posterior summaries are updated at the outer-pass cadence. The fast-block and ordinary timings compare the requested settings and record different global update schedules.

## Timings

| Individuals | Pilot SNPs | Case | Measured seconds per outer pass | Projected hours, one million SNPs |
| --- | ---: | --- | ---: | ---: |
| 50,000 | 22,300 | Sparse | 0.200 | 1.11 |
| 50,000 | 22,300 | High inclusion | 0.473 | 2.64 |
| 50,000 | 66,900 | High inclusion | 1.537 | 2.86 |
| 1 million | 3,000 | Sparse | 0.243 | 2.25 |
| 1 million | 3,000 | High inclusion | 0.561 | 5.19 |
| 1 million | 5,000 | High inclusion | 1.387 | 7.71 |

The comparison uses about **1.1–2.9 hours** and **2.2–7.7 hours** of sampling for the two individual counts. The wider high-inclusion results supply the upper ends. The million-individual wider pilot had more active SNPs proportionally, and measured outer-pass times ranged from 0.95 to 1.99 seconds. Its larger projection reflects that measured spread and workload. These ranges describe benchmark cases and panel widths.

The wider fixtures took 4.475 s and 19.902 s inside `runMCMC` before opening the residual variance sample file. This includes mixed-model and Gram-cache setup. Scaling that whole interval by SNP count gives a rough additional minute at 50,000 individuals and about 1.1 hours at one million. The setup projection treats fixed setup work as if it grew with SNP count. It excludes CSV ingestion and preparing the resident matrix.

Resident sampling uses the matrix and cache in RAM. For hard calls in a plain 0/1/2 CSV, the approximate source payloads are 100 GB and 2 TB. An optional packed staging file occupies 12.5 GB and 250 GB respectively and can be decoded once into the resident matrix.
