# Packed BayesC at 50,000 individuals and 1 million SNPs

This benchmark runs the production `get_genotypes(...; storage=:stream)` and `runMCMC` entry points at the target dimensions. One ordinary BayesC iteration traverses all one million markers. The five-thousand-iteration projection uses elapsed sampling time per sweep.

## Fixture and run settings

- The fixture contains 50 billion synthetic hard calls packed directly into a 12,500,000,000-byte marker-major `.jgb2` file. Successive SNPs cycle through allele frequencies of 0.125, 0.25, and 0.50 under Hardy–Weinberg sampling. The generator uses SplitMix64 seeded at `20261206`, with three, two, or one random word ANDed together for the respective frequencies. Adjacent bits represent the two allele draws for one individual. The sidecars contain dosage means, centered sums of squares, allele frequencies, and ordered IDs.
- The quantitative phenotype uses Float32 Gaussian noise from Julia's `MersenneTwister(619)` and alternating effects of +0.18 and −0.18 on the first 16 centered SNPs. Both models use an intercept, unit weights, and initial genetic and residual variances of 1.0.
- The local JWAS 2.4.0 checkout starts from commit `7f61fbb5`. The host is an Apple M2 Ultra with 64 GiB of RAM and local SSD storage. Julia 1.11.6 ran with one Julia thread and one BLAS thread. A 256-individual, 1,024-marker packed run warmed up the production path before the timed runs.
- The timed runs use separate seeds and fixed exclusion probabilities of 0.99 and 0.10. Both retain online posterior summaries and suppress raw marker-effect draws, EBV output, and heritability output. Their burn-in is zero, with posterior summaries updated every sweep. These short chains measure elapsed work. The fixed priors cover two levels of residual-update workload.
- The benchmark verifies genotype dimensions, five decoded columns and their centered norms, the number of completed sweeps, and a finite marker summary with all one million unique SNP IDs in each run. Sampling runs start from the reusable packed fixture. CSV conversion is a separate, one-time step.

## Sampling times

Each model completed three full `runMCMC` sweeps. Sweep intervals use the wall-clock timestamps of Julia's per-iteration messages. The projection multiplies the average of sweeps 2 and 3 by 5,000. This keeps the one-time setup and initial pass from being charged on every sweep.

| Fixed exclusion probability | Seed | Mean active SNPs | Sweep 2 | Sweep 3 | Mean steady sweep | Projected 5,000 sweeps |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.99 | 73 | 8,427 | 38.80 s | 38.72 s | 38.76 s | 53.83 h |
| 0.10 | 314 | 899,372 | 44.97 s | 45.38 s | 45.17 s | 62.74 h |

From the benchmark's call to `runMCMC` to completion of the first sweep, elapsed time was 72.66 s for the sparse run and 45.17 s for the higher-inclusion run. The full three-sweep calls took 150.85 s and 136.27 s respectively, including setup and final summary output. Process peak RSS across warm-up and both runs was 1,191,182,336 bytes, or 1.11 GiB.

Each sweep reads 12.5 GB of packed genotypes logically, so 5,000 sweeps correspond to 62.5 TB of logical reads. The host can cache the file in RAM, and process RSS excludes the filesystem cache. The projection reflects consecutive sweeps on this host with the synthetic genotypes and the output settings above. Storage, CPU, and the number of active SNPs can change elapsed time on another run.
