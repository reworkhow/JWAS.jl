# Single-trait BayesL after the local-scale correction

The corrected sampler at [653f8a29](https://github.com/reworkhow/JWAS.jl/commit/653f8a29a2fc52c7cf9e9903c05d3c0091ecccd9) passed the analytic conditional checks and a one-SNP comparison with numerical integration. On 50,000 individuals × 50,000 SNPs, the lowest correlation between backends for the same seed and schedule was 0.99954 for SNP effects and 0.99955 for held-out scores. These short runs measure implementation agreement. Between-seed variation remains substantial.

## Runtime and peak memory

Each row summarizes two fresh processes, one per seed. Times are medians. Memory is the larger process peak, measured with macOS `/usr/bin/time -l`. The target timer covers `runMCMC`, including setup, cache access and output. Process time also includes Julia startup, a 256 × 512 warmup, genotype import and checks. [All measurements](measurements.csv) · [Run log](scheduler.log)

| Schedule | Backend | Target time (s) | Process time (s) | Peak physical footprint (GiB) | Peak RSS (GiB) |
| --- | --- | ---: | ---: | ---: | ---: |
| Ordinary | Dense Float32 | 5.29 | 30.61 | 10.95 | 11.30 |
| Ordinary | Packed CPU | 31.29 | 52.64 | 0.92 | 1.20 |
| Ordinary | Packed Metal | 4.42 | 39.94 | 1.32 | 1.70 |
| Fast blocks | Dense Float32 | 12.91 | 38.45 | 10.43 | 10.71 |
| Fast blocks | Packed CPU | 15.21 | 36.72 | 1.05 | 1.33 |
| Fast blocks | Packed Metal | 11.12 | 46.77 | 1.38 | 1.74 |

Packed CPU took 16.82 s to fit with a fresh block cache and 13.60 s with a cache hit. Both Metal fast-block fits reused the CPU-built cache. Setup took 3.677 s on the build and 0.260–0.269 s on the three hits. This difference in cache state matters when comparing the two packed medians.

All 12 fits ran serially in 8 min 34 s with zero reported worker swaps. The dense matrix used 10 GB of RAM. All workers read the same 625 MB packed file, and packed fast blocks shared a 44.6 MB file of within-block SNP cross-products. The external holdout matrix used 102.4 MB. Native outputs used 2.84 MB per fit, 34.1 MB total. The monitor sampled at least 131.9 GiB free disk throughout. It enforced the original 28 GiB group RSS and 40 GiB free disk limits.

## Agreement on the simulated panel

The training genotypes and independent 512-individual holdout matched the [original checksums](../2026-12-09-packed-bayesa-bayesb-bayesr/input_checksums.sha256). Phenotypes, truth and IDs matched the previous run byte for byte. The phenotype includes 16 alternating effects of ±0.18 and Gaussian noise. All fits used an intercept, centered Float32 genotypes, unit weights, and prior means of 0.20 for genomic variance and 1 for residual variance. JWAS estimated the global marker variance, local scales and residual variance.

Each backend used seeds 64001 and 64002. Ordinary sweeps used `chain_length=16`. Fast blocks used `chain_length=3568`, which gives 16 outer passes at width 223. Each schedule discarded four passes and retained 12 draws per fit. A fast-block pass revisits markers within each block, so the schedules perform different amounts of work.

Every fit supplied 50,000 distinct normalized marker IDs. The comparator required a complete one-to-one match with the truth file before computing scores. It aligned the 512 scores by individual ID. We inspected markers snp1, snp16, snp25001 and snp50000 in both schedules. All fits recovered all 16 planted signs and returned finite, positive scales and variance samples. [Pairwise results and sample rows](comparisons.json)

| Schedule | Lowest SNP effect r | Lowest held-out score r | Largest score RMSE | Dense between-seed score RMSE |
| --- | ---: | ---: | ---: | ---: |
| Ordinary | 0.999542 | 0.999547 | 0.00753 | 0.21678 |
| Fast blocks | 0.999859 | 0.999837 | 0.00440 | 0.21027 |

The first three metrics cover all three backend pairs for each of the two seeds within a schedule. The final column compares two independent dense fits. For the same backend and seed, ordinary and fast-block score correlations ranged from 0.614 to 0.641. For different seeds with the same backend and schedule they ranged from 0.596 to 0.631. Establishing equivalent posterior estimates across schedules would require longer chains and convergence checks.

The correlations below compare each fitted score vector with the **simulated genetic truth** on the 512 held-out individuals. Ranges cover the six fits per schedule. The [earlier results](../2026-12-09-packed-bayesl-rrblup/comparisons.json) used the same panel and seeds. Several code changes separate the two revisions, so the comparison describes this rerun.

| Schedule | Earlier score vs truth r | Corrected score vs truth r | Corrected mean final local scale | Corrected final model-implied genomic variance |
| --- | ---: | ---: | ---: | ---: |
| Ordinary | 0.155–0.179 | 0.416–0.481 | 7.857–7.863 | 0.208–0.216 |
| Fast blocks | 0.250–0.303 | 0.459–0.461 | 7.901–7.951 | 0.211–0.213 |

The final model-implied genomic variance uses the last marker variance times the sum of each SNP's local scale times $2p(1-p)$ for this independent-SNP simulation.

| Schedule | Keyed SNP effects | Keyed held-out scores |
| --- | --- | --- |
| Ordinary | [CSV.gz](joined_markers_BayesL_ordinary.csv.gz) | [CSV](joined_holdout_BayesL_ordinary.csv) |
| Fast blocks | [CSV.gz](joined_markers_BayesL_fast.csv.gz) | [CSV](joined_holdout_BayesL_fast.csv) |

## Independent statistical checks

For a SNP effect $a$, global marker variance $V$ and local scale $\gamma$, JWAS uses $a \mid V,\gamma \sim N(0,V\gamma)$ and a Gamma prior with shape 1 and scale 8 on $\gamma$. With $Q=a^2/V$, the local-scale conditional density is proportional to

$$
\gamma^{-1/2}\exp\left(-\gamma/8-Q/(2\gamma)\right).
$$

Its mean is $4+2\sqrt Q$. The reciprocal has mean $1/(2\sqrt Q)$ when $Q>0$. The former scalar calculation used $a^2 V$. For $a=2$ and $V=4$, it produced 16 where the one-dimensional matrix calculation gives 1. The corrected scalar calculation uses the same precision as the matrix calculation.

Each row uses the production Metropolis update for 50,500 steps with the effect and variance held fixed. The first 500 steps were discarded. The reciprocal mean diverges when the effect is zero.

| Seed | Effect | Variance | Expected mean scale | Measured | Expected mean reciprocal | Measured |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 186 | 2 | 4 | 6 | 6.035 | 0.50 | 0.498 |
| 187 | −0.5 | 0.25 | 6 | 6.044 | 0.50 | 0.495 |
| 188 | 0.002 | 0.000001 | 8 | 7.980 | 0.25 | 0.250 |
| 189 | 0 | 4 | 4 | 3.952 | ∞ | — |

A separate one-SNP check fits an intercept and centered genotypes from [0, 1, 2] to phenotypes [−1, 1, 2] with residual variance fixed at 1. The marker variance prior mean is 1 with four degrees of freedom. Integrating over the local scale gives a Laplace prior of scale $2\sqrt{V}$. Numerical integration over $V$ and the SNP effect gives the reference below. Halving the grid step changed both moments by less than 0.00001. Each Float64 fit used 55,000 iterations, discarded 5,000, and saved every fifth draw. The one-SNP fit also checks that the sampler applies the local scale when the scale vector has length one.

| Calculation | SNP effect mean | Posterior SD |
| --- | ---: | ---: |
| Numerical integration | 0.78168 | 0.62730 |
| JWAS seed 64001 | 0.78855 | 0.61928 |
| JWAS seed 64002 | 0.77590 | 0.62783 |

## Reproduction

Run [one_marker.jl](one_marker.jl) with the checkout active for the conditional and one-SNP checks. These checks used Julia 1.12.3. The panel benchmark used Julia 1.11.6, Metal.jl 1.13.0, four Julia threads and four BLAS threads on a 64 GiB Apple M2 Ultra.

Follow the [original benchmark instructions](../2026-12-09-packed-bayesl-rrblup/README.md#reproduce-on-macos) through the SHA-256 check, using the corrected checkout in the Julia environment. Set `REPORT` to the original benchmark directory and use a Python environment with NumPy. Run only BayesL with the original worker and comparator.

```sh
python3 -B "$REPORT/reproduce/run.py" "$scratch" "$JULIA" "$JULIA_PROJECT" --family BayesL
PYTHONPATH="$REPORT/reproduce" python3 -B -c 'import compare; compare.FAMILIES = ("BayesL",); raise SystemExit(compare.main())' "$scratch"
```
