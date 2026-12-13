# Dense BayesC projection for 5,000 sweeps

The production `get_genotypes` and `runMCMC` entry points ran ordinary dense Float32 BayesC at 50,000 individuals and 25,000, 75,000, or 150,000 SNPs. Both sampler configurations ran for 10 complete sweeps at each size. The benchmark measures sampling from a prepared resident matrix. The full target matrix is 200 GB and the test Mac has 64 GiB of RAM.

## Matched settings

- The machine, Julia 1.11.6 runtime, and single Julia and BLAS threads match the [packed benchmark](2026-12-06-packed-bayesc-5000-sweeps.md). The synthetic data are prefixes of the same seeded hard-call fixture. The model uses the same phenotype simulation, intercept, unit weights, and starting residual variance.
- Each matrix was filled from the packed fixture outside the timer, then adopted and centered by `get_genotypes` with `copy_genotypes=false` and `quality_control=false`. The benchmark checked five column norms and verified a single retained genotype parent after fitting.
- The fixed exclusion probabilities are 0.99 and 0.10 with seeds 73 and 314, respectively. To match the full-size initial marker variance, the prior used `G_is_marker_variance=true` and `G = 1 / ((1 - Pi) * 364580.204699856)`, with the denominator derived from the 1-million-SNP fixture. The model estimated variance components during sampling.
- Posterior summaries were updated every sweep. Raw marker-effect draws, EBVs, and heritability output were disabled. Each run produced 10 residual-variance draws and finite posterior summaries with all expected unique SNP IDs.

## Results

Steady sweep times average the timing intervals for sweeps 4 through 10. Projections multiply by `1_000_000 / SNPs` to scale to one million SNPs and by 5,000 for the target run length.

| SNPs | Exclusion probability | Mean active SNPs | Measured seconds per sweep | Projected seconds per full sweep | Projected 5,000-sweep hours |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 25,000 | 0.99 | 102 | 0.334 | 13.37 | 18.57 |
| 25,000 | 0.10 | 22,492 | 0.514 | 20.55 | 28.55 |
| 75,000 | 0.99 | 448 | 0.605 | 8.07 | 11.21 |
| 75,000 | 0.10 | 67,471 | 1.139 | 15.19 | 21.10 |
| 150,000 | 0.99 | 1,084 | 1.019 | 6.79 | 9.44 |
| 150,000 | 0.10 | 134,955 | 2.090 | 13.93 | 19.35 |

The 15 GB and 30 GB matrices give the closest calibration to the target and project roughly **9–11 hours** for the sparse case and **19–21 hours** for the high-inclusion case. The 5 GB pilot had a higher per-SNP time, which shows the sensitivity to scaling. The estimates assume a host that can keep the full matrix resident with comparable effective memory bandwidth. Timing starts after genotype input and preparation.
