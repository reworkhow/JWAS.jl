# BayesC posterior comparison on 50,000 individuals × 50,000 SNPs

Dense Float32, packed CPU, and packed Metal gave closely agreeing genetic scores, causal SNP effects, and variance estimates in this single-trait BayesC simulation, with both ordinary sweeps and sequential fast blocks. The balanced comparison used four independent chains per method and all 50,000 SNPs. There were four disagreements among 50,000 SNPs at a 50% inclusion threshold.

## Run settings, speed, and resources

Every chain ran 360 genome-wide passes, discarded the first 100, and saved one draw per remaining pass for 260 draws. The model used fixed Pi = 0.99, an intercept, and unit weights. Residual and active-marker variances were estimated, with prior means of 1 and 0.04, respectively. Fast blocks used 223 SNPs per full block.

| Method | `chain_length` | Chains | Median time per chain | Avg. s per pass | Peak RAM per fit | Saved files across chains |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Dense Float32 ordinary | 360 | 4 | 1m 14s | 0.207 | 11.73 GiB | 13.9 MB |
| Packed CPU ordinary | 360 | 4 | 13m 08s | 2.190 | 0.87 GiB | 13.9 MB |
| Packed Metal ordinary | 360 | 4 | 1m 43s | 0.286 | 1.28 GiB | 13.9 MB |
| Dense Float32 fast blocks | 80,280 | 4 | 3m 06s | 0.517 | 11.86 GiB | 13.9 MB |
| Packed CPU fast blocks | 80,280 | 4 | 7m 53s | 1.315 | 1.04 GiB | 13.9 MB |
| Packed Metal fast blocks | 80,280 | 6 | 3m 25s | 0.568 | 1.35 GiB | 20.9 MB |

Fast-block `chain_length=80_280` resolves to 360 outer passes. Each pass revisits markers within its blocks. Per-pass time is the median `runMCMC` wall time divided by 360. It includes sampler setup and output writing. The timings reflect the scheduled concurrent workload and include both follow-up fits in the Metal fast-block row. Dense used four Julia and four BLAS threads per fit, packed CPU used one of each, and Metal used four Julia threads and one BLAS thread. Peak RAM is the highest macOS process physical footprint recorded among the fits for each method. [Per-chain timing data](posterior_comparisons_fixed_extended.json) · [Memory records](resource_check.json)

Saved file sizes include compressed marker draws, summaries, and scalar traces. Shared disk inputs used 625 MB for packed genotypes and 102.4 MB for held-out genotypes. Packed fast blocks used one shared 44.6 MB Gram file. Each active chain temporarily wrote about 53 MB of marker draws before compression. Dense genotypes stayed in RAM.

## Results

| Balanced comparison | Method pairs | Lowest held-out score correlation | Largest held-out score RMSE | Largest causal effect mean gap |
| --- | ---: | ---: | ---: | ---: |
| Ordinary sweeps | 3 | 0.999904 | 0.00583 | 0.00072 |
| Sequential fast blocks | 3 | 0.999891 | 0.00621 | 0.00124 |
| Ordinary versus fast blocks | 9 | 0.999890 | 0.00624 | 0.00109 |

The scale of each held-out score difference was close to its estimated Monte Carlo noise. The largest observed RMSE-to-noise ratio was 1.09. All 15 method pairs met the practical point tolerances. The largest relative variance differences were 0.0375% for the residual variance and 1.13% for the active-marker variance. All 240 causal-effect contrasts and all 30 variance contrasts had approximate pointwise Monte Carlo intervals within the study margins. Individual-score intervals were wider. Across the eight monitored holdout IDs and 15 pairs, none of those individual intervals fit entirely within ±0.01 trait units.

All six methods recovered the same 16 planted effect directions, with inclusion probability 1.0 for each planted marker. The methods selected the same 17 SNPs at 90% inclusion and the same 16 SNPs at 99%. At 50%, they had 26 SNPs in common and 30 in the union. The largest inclusion-probability gap was 7.98 percentage points at the unplanted `snp24769`, where the dense ordinary estimate was 34.90% and the Metal fast-block estimate was 26.92%. This is the observed maximum over the 50,000 marker keys and 15 method pairs. [Exploratory inclusion review](pip_review.json)

The balanced runs finished in 23 minutes 55 seconds. Sampled combined worker RSS peaked at 18.86 GiB, the largest individual physical footprint was 11.86 GiB for a dense fast-block fit, and sampled free disk stayed at or above 131.8 GiB. No fit reported swaps, and the host swap counters stayed unchanged.

- Balanced comparison and diagnostics. [JSON](posterior_comparisons_fixed.json) · [Joined marker summaries](joined_markers_fixed.csv) · [Joined held-out scores](joined_holdout_fixed.csv)

## Metal fast-block follow-up

The balanced Metal fast-block active-marker count had R-hat 1.0121 and bulk ESS 322. I ran two additional independent Metal fast-block chains of the same length with seeds 64605 and 64606. With six chains and 1,560 saved draws on this route, that diagnostic improved to R-hat 1.0091 and bulk ESS 688. In the extended comparison across all six methods, the largest monitored R-hat was 1.0094, the smallest bulk ESS was 450, and the smallest tail ESS was 588.

| Comparison after the follow-up | Lowest held-out score correlation | Largest held-out score RMSE |
| --- | ---: | ---: |
| Ordinary sweeps | 0.999904 | 0.00583 |
| Sequential fast blocks | 0.999915 | 0.00546 |
| Ordinary versus fast blocks | 0.999898 | 0.00600 |

The largest planted-effect mean difference fell to 0.00094 trait units. All method pairs still met the practical point tolerances. The two remaining inclusions that straddled 50% were `snp248` and `snp28334`. The 90% and 99% lists still agreed across every method. The largest all-marker inclusion-probability gap was 7.12 percentage points at the unplanted `snp48212`. The run supports practical agreement for genetic scores, planted effects, and variance estimates on this simulation. Moderate marker inclusion probabilities have greater Monte Carlo uncertainty.

- Extended comparison and diagnostics. [JSON](posterior_comparisons_fixed_extended.json) · [Joined marker summaries](joined_markers_fixed_extended.csv) · [Joined held-out scores](joined_holdout_fixed_extended.csv) · [Exploratory inclusion review](pip_review_fixed_extended.json)
- Run and resource records. [Scheduler log](scheduler.log) · [Per-fit resources](resource_check.json) · [Input hashes](input_checksums.sha256)

## What held-out score correlation measures

For each of the same 512 simulated individuals held out from training, each method predicted a genetic score by summing their centered SNP dosages multiplied by the fitted SNP effects. Pearson correlation compares how two methods' scores vary across those individuals. The table takes the smallest correlation among the method pairs in each row. For example, 0.999898 was the minimum across the nine ordinary-versus-fast-block pairs. It is close to 1. RMSE gives the size of the score differences in trait units, including any systematic shift in the scores.

## Study design

The training set contains the first 50,000 SNPs from the earlier synthetic one-million-SNP panel and all 50,000 individuals. The regenerated marker means, squared norms, frequencies, selected indices, marker IDs, and individual IDs match the original prefix byte for byte. The generator used seed `20261207`, simulated independent Hardy–Weinberg SNPs, and wrote 2.5 billion hard calls directly to the two-bit format. The training phenotype used the original normal noise seed `619` and alternating +0.18 and −0.18 effects at the first 16 centered SNPs. A separate 512-individual holdout provides centered genotypes and known genetic scores. [Fixture verification](fixture_validation.json)

All six methods used production JWAS `get_genotypes` and `runMCMC` from checkout `f7f04390`, with a single trait, an intercept, unit weights, and Float32 genotype dosages. Pi, the prior exclusion probability, was fixed at 0.99. The prior means for residual variance and active-marker variance were 1 and 0.04, respectively. Both variances were estimated. These priors match the earlier controlled 512-SNP study. The fast branches used exact sequential updates and the default width of 223, with a final partial block. The packed CPU and Metal fast-block fits shared the Metal-built Gram file.

The balanced comparison used four independently seeded chains per method, for 1,040 retained draws per method. The follow-up raised the packed Metal fast-block total to 1,560 draws.

Before comparing results, the analysis checked every draw header and marker summary against 50,000 unique normalized marker IDs, verified the draw counts and distinct seeds, and recomputed the online marker means and frequencies from the saved draws. Genetic scores are posterior means of genotype effects on the held-out individuals. Each pair's score gap is reported alongside an estimate of its sampling noise from 20-draw contiguous batches. The lowest and highest inclusion cutoffs shown in the results are exploratory.

Practical point-difference thresholds were 0.01 trait units for causal effect means and for held-out score RMSE, 0.02 for causal inclusion probabilities, 2% for residual variance, and 5% for active-marker variance. R-hat and bulk and tail effective sample sizes were evaluated for the variance components, the number of active markers, the causal effects, and eight preselected holdout scores. Constant traces have no R-hat. The reference diagnostic levels were 1.01 for R-hat and 400 for bulk and tail ESS. Approximate Monte Carlo intervals in the data files describe uncertainty in the estimated posterior summaries. [Rank-normalized diagnostics reference](https://doi.org/10.1214/20-BA1221)

## Resource safeguards

The packed genotype file was 625 MB and the Gram file was 44.6 MB. Dense fits adopted one 10 GB Float32 matrix in RAM per process using the no-copy input path. All genotype files stayed in packed format on disk. Standard marker draws were gzip-compressed after each fit. The scheduler used at most four low-priority single-threaded packed CPU workers, one Metal worker, and one dense worker at a time. It checked free disk, summed worker RSS, and macOS memory pressure. The fit also used JWAS's marker memory guard. [Run log](scheduler.log)

The host was an M2 Ultra with 64 GiB unified memory, Julia 1.11.6, and Metal.jl 1.13.0. Methods ran concurrently in capped lanes. The per-chain wall times in the output include the fit and sample writing under that concurrent workload.

## Reproduce

Set `REPORT` to this directory and `JULIA_PROJECT` to a Julia 1.11 environment with this JWAS checkout and Metal 1.13. The scheduling and monitoring commands below target macOS.

```sh
scratch=$(mktemp -d -t jwas-50k-by-50k-agreement)
mkdir "$scratch/logs"
cp "$REPORT/reproduce/fit.jl" "$scratch/"
clang++ -std=c++17 -O3 -mcpu=native \
  "$REPORT/../2026-12-07-50k-by-1m-simulation/reproduce/make_fixture.cpp" \
  -o "$scratch/make_fixture"
"$scratch/make_fixture" "$scratch/panel" 50000 50000 20261207
julia --project="$JULIA_PROJECT" --startup-file=no "$scratch/fit.jl" "$scratch" prepare
python3 "$REPORT/reproduce/schedule.py" "$scratch" "$(command -v julia)" "$JULIA_PROJECT" \
  > "$scratch/logs/scheduler.log"
python3 -m venv "$scratch/analysis-env"
"$scratch/analysis-env/bin/python" -m pip install 'arviz==0.22.0'
cp "$REPORT/reproduce/compare.py" "$REPORT/reproduce/pip_review.py" "$scratch/"
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$scratch/analysis-env/bin/python" \
  "$scratch/compare.py" "$scratch" fixed
"$scratch/analysis-env/bin/python" "$scratch/pip_review.py" "$scratch"
```

To reproduce the two diagnostic follow-up chains after the balanced analysis, run the additional chain IDs and select the extended comparison.

```sh
for chain in 5 6; do
  julia --project="$JULIA_PROJECT" --threads=4 --startup-file=no \
    "$scratch/fit.jl" "$scratch" packed-metal-fast "$chain"
  gzip -1 "$scratch/runs/fixed/packed-metal-fast/$chain/MCMC_samples_marker_effects_geno_y.txt"
done
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$scratch/analysis-env/bin/python" \
  "$scratch/compare.py" "$scratch" fixed --extra-metal-fast
"$scratch/analysis-env/bin/python" "$scratch/pip_review.py" "$scratch" --extended
```
