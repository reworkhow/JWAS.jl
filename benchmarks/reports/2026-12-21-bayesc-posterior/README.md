# Multi-trait BayesC posterior validation and mixing

[Issue #210](https://github.com/reworkhow/JWAS.jl/issues/210) follows the
[50,000 × 50,000 comparison](../2026-12-09-packed-multitrait-bayesc-long/README.md).
That experiment retained 36 draws per fit and compared different backends.
Here we check a posterior independently on a tiny panel, then measure precision
per hour on a separate, moderate panel. All fits use JWAS v3.3.3, sampler I,
flat trait intercepts and fixed G, R and Pi, without annotations.
The fast blocks use sequential residual updates. All fits retain
every post-burn-in outer pass.

## Exact posterior

The [independent reference](../../../test/reference/bayesc_exact.jl) uses
12 individuals, three SNPs and two traits. Each SNP may affect neither trait,
only the first, only the second, or both. The probabilities in this order are
0.42, 0.18, 0.12 and 0.28. We enumerate all 64 configurations jointly.
G has diagonal (0.30, 0.25) and covariance 0.13. R has diagonal (0.80, 0.95)
and covariance 0.36. G describes the latent marker effects.

We remove the missing entries of the response and the corresponding rows
and columns of the residual covariance before whitening. For each state,
we zero inactive columns of the design A and keep the full latent Gaussian
prior. This preserves the correct marginal variance for a singleton trait.
With whitened data y and prior precision P (zero for intercepts), define
Q = A′A + P and h = A′y. The conditional mean is Q⁻¹h and covariance is
Q⁻¹. The integrated weight is proportional to the state prior times
exp(h′Q⁻¹h / 2) / √det(Q). All states use the same dimension and prior
normalizer. Masking the conditional moments before averaging gives the
posterior for the realized effects.

The complete panel has 24 observations. The partial panel has 18 observations
including six records with one measured trait. The Gaussian check uses those
same 18 observations with both traits active at every marker. Separate unit
tests verify the reference against closed-form inclusion odds and Gaussian
moments. See the [panel and comparison code](../../../test/reference/bayesc_chains.jl).

| Schedule | Chain length | Outer passes | Burn-in | Saved per chain | Chains |
|---|---:|---:|---:|---:|---:|
| Ordinary | 4,608 | 4,608 | 512 | 4,096 | 4 |
| Sequential blocks of 2 and 1 | 9,216 | 4,608 | 512 | 4,096 | 4 |

We check intercept and marker means and second moments, plus each trait’s
marker inclusion probabilities. Each comparison uses a unique trait and
canonical marker ID. The code validates keys and counts before joining the
reference, input marker columns, trace headers and JWAS summaries. It also
reconstructs each reported summary from saved draws. A random quantity must
be within six estimated Monte Carlo standard errors of its exact target,
with effective sample size at least 400 and split R-hat below 1.05.
This conservative regression threshold covers many correlated checks.
Fixed inclusion must be exactly one. Its ESS and R-hat are undefined.
The regular test suite uses the first two seeds with 2,304 passes and
256 burn-in passes to bound test time.

### Comparison against the reference

All [396 comparisons](posterior.csv) passed. Each row below summarizes 22
quantities across six configurations. Estimates pool four independent chains
for 16,384 draws per configuration. The six configurations share seeds, so
the comparison counts do not represent independent experiments.

| Data and prior | Passed | Largest absolute mean error | Largest absolute second moment error | Largest inclusion error | Largest error in MCSE units |
|---|---:|---:|---:|---:|---:|
| Complete, mixture | 132/132 | 0.00436 | 0.00360 | 0.73 percentage points | 1.62 |
| Partial, mixture | 132/132 | 0.00577 | 0.00711 | 1.29 percentage points | 2.77 |
| Partial, all active | 132/132 | 0.00708 | 0.00655 | 0 | 1.63 |

For example, with missing phenotypes, the exact inclusion probability for
trait 1 and `snp10` was 62.66%. The ordinary runs gave 62.48% and the block
runs gave 63.02% on all three backends. The largest difference was for
trait 1 and `snp1` in the partial mixture, where the block estimate of
40.23% was 2.77 MCSE from the exact 41.51%. Among the 360 stochastic
comparisons, the smallest ESS was 4,497 and the largest R-hat was 1.00153.
The other 36 comparisons checked deterministic inclusion.

## Practical panel

The [runner](../../bayesc_posterior.jl) uses all 3,534 individuals and 1,000
SNPs in the bundled simulated_omics genotypes. It generates two new phenotypes
with seed 210, 354 missing values for trait 1 and 353 for trait 2. G has
diagonal (0.025, 0.030) and covariance 0.012. R is as above. The state
probabilities for (00, 10, 01, 11) are (0.94, 0.02, 0.01, 0.03).

Both panels use seeds 42611, 59203, 83743 and 90149 paired across backends.
Each chain starts with independently generated Gaussian intercepts and marker
effects using its seed plus 100,000. JWAS initializes the supported all-active
indicator state. Chains run serially with no thinning.

| Schedule | Chain length | Outer passes | Burn-in | Saved per chain | Chains |
|---|---:|---:|---:|---:|---:|
| Ordinary | 1,000 | 1,000 | 200 | 800 | 4 |
| Sequential blocks of 4 | 4,000 | 1,000 | 200 | 800 | 4 |

Each configuration starts in a fresh process with two Julia threads and
four BLAS threads on an Apple M2 Ultra with Julia 1.13.5 and Metal.jl 1.13.0.
Time sums the four runMCMC calls including burn-in, sampler setup and output.
Genotype import, model construction, the eight-pass compilation warmup and
postprocessing are excluded. Peak process RSS includes warmup, Julia and
test data, including a centered scoring matrix for every backend. Process
RSS cannot isolate GPU memory. Only one chain’s files are kept at a time.

For each trait we track the number of nonzero SNP effects and the genetic
score of animal 584 (the first genotype row). This animal has trait 2
observed. We use the score to measure sampling precision. Prediction accuracy
would require a separate evaluation.
The [diagnostics](../../bayesc_mixing.jl) split each of four chains in half,
pool within- and between-chain variation and truncate paired autocorrelations
with Geyer’s initial monotone sequence. ESS for the mean is capped at 3,200
saved draws. MCSE is the pooled sample standard deviation divided by √ESS,
in the units of the quantity. ESS per hour divides ESS by total fit hours.
The split R-hat uses the original scale. These diagnostics can miss tail
differences and do not establish convergence for every parameter.

### Measured precision and cost

Each row covers four chains and 3,200 retained draws. The table shows the two
trait 1 quantities. The [diagnostics for both traits](mixing.csv) include
all posterior estimates and split R-hats. [Per-chain data](chains.csv) list
the seeds, times, output sizes and draw counts. Width 1 denotes ordinary sweeps.

| Schedule | Backend | Fit seconds | Peak GiB | Active SNPs ESS | MCSE (SNPs) | ESS/hour | Score ESS | MCSE (score) | ESS/hour |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Ordinary | Dense CPU | 9.34 | 1.95 | 1,162 | 0.145 | 447,552 | 947 | 0.00648 | 364,721 |
| Ordinary | Packed CPU | 17.87 | 2.05 | 1,162 | 0.145 | 234,103 | 947 | 0.00648 | 190,776 |
| Ordinary | Packed Metal | 19.18 | 2.25 | 1,162 | 0.145 | 218,053 | 947 | 0.00648 | 177,697 |
| Blocks of 4 | Dense CPU | 21.04 | 1.72 | 1,876 | 0.112 | 320,927 | 796 | 0.00691 | 136,203 |
| Blocks of 4 | Packed CPU | 44.83 | 1.73 | 2,006 | 0.108 | 161,066 | 688 | 0.00749 | 55,271 |
| Blocks of 4 | Packed Metal | 285.64 | 2.05 | 1,876 | 0.112 | 23,639 | 796 | 0.00691 | 10,033 |

Ordinary dense CPU delivered the highest ESS per hour on all four monitored
quantities. On dense CPU, blocks increased trait 1 active-count ESS by 61%
and lowered the score ESS by 16%. These are estimates from one panel.
The four-SNP blocks require 250 GPU projections and synchronizations per
pass compared with eight for ordinary Metal with a tile width of 128.
Timing depends on panel size, hardware and block width. This experiment
cannot rank methods on a million-SNP panel.

All 24 split R-hats were below 1.01. The largest single fit output was
848,075 bytes. All six timed processes reported zero swaps. The table uses
Julia's process high-water RSS measured after the fits and diagnostics.

## Reproduction

Use a Julia environment with JWAS dependencies installed. Make Metal available
on the Julia load path for the GPU runs. From the repository root, choose a
new output directory and run the following commands. For CPU only, omit
`RUN_METAL_TESTS=true` and remove `metal` from the loop.

```sh
out=$(mktemp -d)
RUN_METAL_TESTS=true julia --project=. --startup-file=no --threads=2 \
  benchmarks/bayesc_posterior.jl reference "$out"
for width in 1 4; do
  for backend in dense cpu metal; do
    julia --project=. --startup-file=no --threads=2 \
      benchmarks/bayesc_posterior.jl "$backend" "$width" "$out"
  done
done
for kind in chains mixing; do
  awk 'FNR==1 && NR!=1 {next} {print}' "$out"/"$kind"_*.csv > "$out/$kind.csv"
done
```
