# BayesC posterior agreement across six JWAS methods

All six production methods agreed closely on this controlled analysis of 50,000 individuals and 512 common SNPs. This includes ordinary sweeps and sequential fast blocks in dense Float32, packed CPU, and packed Metal. All 15 method pairs met the descriptive tolerances in each Pi scenario. The widest differences in the resulting genetic scores were about five ten-thousandths of a trait unit.

| Check across all 15 method pairs | Fixed Pi | Estimated Pi |
| --- | ---: | ---: |
| Lowest held-out genetic score correlation | 0.999999485 | 0.999999405 |
| Largest held-out score RMSE between methods | 0.000463 | 0.000491 |
| Largest difference in a causal SNP effect mean | 0.000398 | 0.000419 |
| Largest inclusion-probability difference among all 512 SNPs | 1.57 percentage points | 1.43 percentage points |
| Largest relative residual-variance mean difference | 0.025% | 0.016% |
| Largest relative marker-variance mean difference | 0.95% | 1.04% |
| Largest R-hat for monitored nonconstant quantities | 1.0016 | 1.0016 |
| Lowest bulk effective sample size for monitored quantities | 5,298 | 3,673 |
| Lowest tail effective sample size for monitored quantities | 4,911 | 4,745 |

All 16 planted effects had the correct sign and posterior inclusion probability of 1.0 across methods and scenarios. The largest absolute endpoint of the approximate pairwise 95% Monte Carlo intervals for causal mean differences was 0.000750, below the 0.01 effect tolerance. When estimated, the mean exclusion probability ranged from 0.96010 to 0.96044 across methods. The largest observed process footprint was 1.31 GiB, and both runs recorded zero swaps.

- Fixed Pi outputs. [Posterior diagnostics and pairwise metrics](posterior_comparisons_fixed.json) · [Joined marker summaries](joined_markers_fixed.csv) · [Joined held-out scores](joined_holdout_fixed.csv)
- Estimated Pi outputs. [Posterior diagnostics and pairwise metrics](posterior_comparisons_estimated.json) · [Joined marker summaries](joined_markers_estimated.csv) · [Joined held-out scores](joined_holdout_estimated.csv)

## Design

The training set contains all 50,000 simulated individuals and the first 512 SNPs of the previous one-million-SNP benchmark. The regenerated marker means, norms, frequencies, selected indices, and marker and individual IDs match the original prefix byte for byte. The response uses the original noise seed and 16 planted effects. A separate set of 1,024 simulated individuals supplies held-out genotypes and known genetic scores. Genotypes are centered using the training means.

The production JWAS `get_genotypes` and `runMCMC` entry points ran dense Float32, packed CPU, and packed Metal, each with ordinary sweeps and sequential fast blocks. All methods used a single-trait intercept model and unit residual weights. The marker-variance prior mean was 0.04 per active marker and the residual-variance prior mean was 1. One scenario fixed the exclusion probability at 0.99. The second estimated Pi with the same uniform Beta prior in every fit and starting values of 0.65, 0.80, 0.90, and 0.97. Both variance components were estimated in both scenarios.

Each method and scenario used four independent chain seeds. Each chain ran 2,000 genome-wide sweeps or outer passes, discarded the first 500, and saved the remaining 1,500. At block width 223, `fast_blocks=true` uses a nominal `chain_length=446_000` to obtain those 2,000 outer passes. Each fast-block pass revisits markers within their block. All comparisons use 6,000 retained draws per method and scenario. The equivalent Float32 training matrix is 102.4 MB. The study used Julia 1.11.6, eight Julia threads, four OpenBLAS threads, and Metal.jl 1.13.0 on an M2 Ultra.

Every one of the 48 fits supplied all expected unique normalized marker keys. The analysis reordered marker draw columns by explicit IDs, checked the means and inclusion frequencies against JWAS's online summaries, and inspected joined causal, middle, and final markers before reporting differences. Held-out scores are centered-genotype predictions of the genetic component, indexed by individual ID. The reported R-hat uses the rank-normalized and folded split diagnostic in ArviZ 0.22.0. Bulk and tail effective sample size checks cover sampled scalar quantities and the 16 causal effects. Constant indicator traces and fixed Pi have no meaningful R-hat. [Diagnostic reference](https://doi.org/10.1214/20-BA1221)

The practical point-difference thresholds were 0.01 for causal effects and held-out score RMSE, 0.02 for causal inclusion probabilities, 2% for residual variance, 5% for marker variance, and 0.01 for estimated Pi. The output includes pairwise Monte Carlo standard errors and approximate 95% Monte Carlo intervals for scalar and causal means. These measure simulation uncertainty in the estimated means.

Both packed fast methods used the same CPU-built Gram file in the longer fit comparison. In a separate check on the same panel, Metal independently built its own file. The relative Frobenius difference over 103,814 Gram entries was 9.40 × 10⁻⁶. The largest entry difference after scaling by the corresponding marker norms was 2.93 × 10⁻⁵. [Gram check](gram-check.txt)

## Earlier full-width data

In the earlier 1,000,000-SNP timing runs, each packed method retained four draws. I revisited the joined marker means and computed the expected held-out score differences analytically under the simulation's independent genotype distribution. For sparse fits the CPU–Metal score RMSE was 0.234 for ordinary sweeps and 0.131 for fast blocks, in the same trait units used above. Ordinary versus fast-block differences were larger. This quantifies the differences at four draws. A full-width long-chain comparison remains open. [Full-width score calculations](full-width-analytic-score.json) · [Previous benchmark](../2026-12-07-50k-by-1m-simulation/README.md)

Sequential ordinary sweeps and fast blocks apply the same Bayesian marker conditionals in exact arithmetic with matched data and priors. Fast blocks update the residual projections using cross-products, change the order and number of conditional updates, and can change mixing. CPU and Metal also sum Float32 products in different orders. Thus the posterior summaries are the quantities to compare across methods. [Sequential sampler source](../../../src/1.JWAS/src/markers/BayesianAlphabet/BayesABC.jl)

## Reproduce

Use a Julia 1.11 project with this JWAS checkout developed into it and Metal 1.13 loaded by the scripts. Set `REPORT` to this directory and `JULIA_PROJECT` to that project. Then run the study in a fresh scratch directory.

```sh
scratch=$(mktemp -d -t jwas-posterior-agreement)
clang++ -std=c++17 -O3 -mcpu=native \
  "$REPORT/../2026-12-07-50k-by-1m-simulation/reproduce/make_fixture.cpp" \
  -o "$scratch/make_fixture"
"$scratch/make_fixture" "$scratch/panel" 50000 512 20261207
julia --project="$JULIA_PROJECT" --threads=8 --startup-file=no "$REPORT/reproduce/fit.jl" "$scratch" fixed
julia --project="$JULIA_PROJECT" --threads=8 --startup-file=no "$REPORT/reproduce/fit.jl" "$scratch" estimated
julia --project="$JULIA_PROJECT" --threads=4 --startup-file=no "$REPORT/reproduce/gram_check.jl" "$scratch"
python3 -m venv "$scratch/analysis-env"
"$scratch/analysis-env/bin/python" -m pip install 'arviz==0.22.0'
"$scratch/analysis-env/bin/python" "$REPORT/reproduce/compare.py" "$scratch"
```

To reproduce the full-width arithmetic, run `full-width-analytic-score.py` with the previous benchmark's scratch directory containing the four joined marker tables and training sidecars.
