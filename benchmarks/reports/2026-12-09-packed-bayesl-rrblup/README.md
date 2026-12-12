# Production BayesL and RR-BLUP benchmark on 50,000 individuals × 50,000 SNPs

> The BayesL runs here used the incorrect single-trait local-scale update described in [#186](https://github.com/reworkhow/JWAS.jl/issues/186). Use the [corrected BayesL comparisons](../2026-12-12-bayesl-local-scales/README.md) for this panel. RR-BLUP uses a common variance and skips this update.

## Observed runtime and memory

All 24 production fits completed in 17 minutes 39 seconds. Packed fits peaked at 1.34 GiB physical footprint. Dense fits peaked at 11.34 GiB. For ordinary sweeps, packed Metal achieved a 7.0× target speedup over packed CPU for both models. [Per-fit measurements](measurements.csv) · [Scheduler log](scheduler.log)

| Method | Route | Median target runMCMC (s) | Target seconds/pass | Median process wall (s) | Peak physical footprint (GiB) | Peak RSS (GiB) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| BayesL | Dense Float32 ordinary | 5.97 | 0.373 | 40.28 | 11.34 | 11.72 |
| BayesL | Packed CPU ordinary | 32.57 | 2.036 | 54.20 | 0.92 | 1.21 |
| BayesL | Packed Metal ordinary | 4.68 | 0.293 | 48.71 | 1.34 | 1.71 |
| BayesL | Dense Float32 fast blocks | 12.77 | 0.798 | 38.61 | 10.39 | 10.71 |
| BayesL | Packed CPU fast blocks | 15.42 | 0.964 | 37.01 | 1.04 | 1.34 |
| BayesL | Packed Metal fast blocks | 11.11 | 0.694 | 46.92 | 1.34 | 1.72 |
| RR-BLUP | Dense Float32 ordinary | 5.67 | 0.355 | 32.41 | 10.95 | 11.37 |
| RR-BLUP | Packed CPU ordinary | 32.30 | 2.018 | 53.41 | 0.91 | 1.18 |
| RR-BLUP | Packed Metal ordinary | 4.62 | 0.289 | 40.91 | 1.25 | 1.63 |
| RR-BLUP | Dense Float32 fast blocks | 12.18 | 0.761 | 37.67 | 10.34 | 10.63 |
| RR-BLUP | Packed CPU fast blocks | 13.16 | 0.823 | 34.55 | 1.01 | 1.30 |
| RR-BLUP | Packed Metal fast blocks | 10.65 | 0.665 | 46.11 | 1.34 | 1.71 |

Sampled group RSS peaked at 11.71 GiB. Sampled free memory was at least 83%, and sampled free disk was at least 133.8 GiB. The workers recorded zero swaps.

The first packed CPU fast run built the 44,566,597-byte shared cache in the BayesL fit with seed 64001. Its target wall time was 17.09 s, including 3.657 s for workspace setup. The cached BayesL CPU fast fit took 13.75 s. Workspace setup on all seven packed fast cache hits took 0.260–0.271 s.

### Fit output disk use

| Method | Total native fit output (MB) | Marker variance trace (bytes) | Final SNP summary (MB) |
| --- | ---: | ---: | ---: |
| BayesL | 2.849 | 151–156 | 2.070–2.071 |
| RR-BLUP | 2.834–2.836 | 154–158 | 2.056–2.058 |

Ranges span the 12 fits per method. Sizes use decimal MB and exclude the shared inputs, cache, and validation records.

Native fit outputs totaled 68.2 MB. The complete scratch directory occupied about 857 MB after validation, including the inputs and joined summaries. Dense training matrices stayed in RAM.

## Keyed agreement and variance checks

Every fit produced 50,000 unique marker summaries, and the 512 held-out genetic scores used the same individual and marker order. Each row compares the six backend pairs matched by seed and schedule. The dense between-seed score RMSE is a reference for differences across these short chains. [Pairwise checks and inspected marker rows](comparisons.json)

| Method | Schedule | Lowest backend score correlation | Largest backend score RMSE | Dense seed-to-seed score RMSE | Largest planted-effect mean gap | Planted signs per fit |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| BayesL | Ordinary | >0.999999 | 1.69e-05 | 0.12010 | 3.59e-07 | 16 of 16 |
| BayesL | Fast blocks | >0.999999 | 1.18e-06 | 0.12393 | 3.3e-08 | 16 of 16 |
| RR-BLUP | Ordinary | >0.999999 | 1.3e-05 | 0.16903 | 2.6e-07 | 16 of 16 |
| RR-BLUP | Fast blocks | >0.999999 | 2.43e-06 | 0.17315 | 5e-08 | 16 of 16 |

All retained residual and marker variance samples were positive and finite. The BayesL runs each had 50,000 positive finite local scales, and the saved exclusion probability was zero in every fit.

| Method | Mean residual variance | Mean marker variance | Final model-implied genomic variance |
| --- | ---: | ---: | ---: |
| BayesL | 1.1080–1.1128 | 1.31e-06–1.37e-06 | 0.0929–0.0980 |
| RR-BLUP | 1.0007–1.0146 | 1.04e-05–1.11e-05 | 0.1888–0.1998 |

The mean final marker-local scale ranged from 3.9734 to 4.0237 across the BayesL fits. Variance ranges span fits. Model-implied genomic variance uses the final fitted scaling and allele frequencies for the independent SNPs.

## Keyed benchmark data

| Method | Ordinary marker summaries | Fast-block marker summaries | Ordinary held-out scores | Fast-block held-out scores |
| --- | --- | --- | --- | --- |
| BayesL | [CSV.gz](joined_markers_BayesL_ordinary.csv.gz) | [CSV.gz](joined_markers_BayesL_fast.csv.gz) | [CSV](joined_holdout_BayesL_ordinary.csv) | [CSV](joined_holdout_BayesL_fast.csv) |
| RR-BLUP | [CSV.gz](joined_markers_RR-BLUP_ordinary.csv.gz) | [CSV.gz](joined_markers_RR-BLUP_fast.csv.gz) | [CSV](joined_holdout_RR-BLUP_ordinary.csv) | [CSV](joined_holdout_RR-BLUP_fast.csv) |

## Study design

The training and 512-individual holdout panels reproduce the preceding BayesA, BayesB, and BayesR study byte for byte. The genotype generator uses seed `20261207`. The phenotype uses Gaussian noise from seed `619` and 16 planted effects alternating +0.18 and −0.18 on centered genotypes. The held-out genotypes use seed `102610` and training-set centering. Both the training packed file and the held-out design pass the preceding study's SHA-256 checks.

Both methods use one trait, an intercept, unit residual weights, and Float32 genotypes. The genomic and residual variance prior means are 0.20 and 1. The fit estimates the shared marker-variance component and residual variance. BayesL also updates its marker-local shrinkage scales. The common variance prior-scale hyperparameter stays fixed. Both models include every marker by construction, so there are no learned inclusion probabilities.

Each family uses the production `get_genotypes` and `runMCMC` entrypoints at commit `6ea098b3`. The working copy also held local CSV converter and annotated-test changes. The fixture was generated directly in two-bit format. Dense Float32, packed CPU and packed Metal each use ordinary sweeps and sequential fast blocks. The same two independent seeds, 64001 and 64002, are used across routes. Each fit has 16 sweeps or outer passes, including four burn-in passes and 12 draws saved at `output_samples_frequency=1`. The nominal fast-block width is 223, so `chain_length=3568` resolves to 16 outer passes. An ordinary sweep draws each marker once. A fast-block pass revisits each marker according to its block width.

The comparator joins marker means and SDs on 50,000 unique normalized marker IDs. Held-out scores join on 512 unique individual IDs and represent genotype effects on the centered held-out panel. The pairwise comparisons are within the same family and schedule. Matching seed contrasts test numerical agreement across backends. Two short fits per route also give a reference for between-seed variation in these summaries.

## Timing and resources

Each fit uses a fresh Julia 1.11.6 process on an M2 Ultra with 64 GiB unified memory, with four Julia threads and four BLAS threads. Metal fits use Metal.jl 1.13.0. The run begins with a separate 256-individual × 512-SNP warmup on the same route. The target timer covers `runMCMC`, including sampler initialization, Gram build or verification, and writing results. Process wall time additionally includes Julia startup, the warmup, genotype import, and validation. Seconds per pass divide the target time by 16. The reported medians use the two seeds, and process peaks use the larger of the two measurements.

The serial resource wrapper polls every three seconds. It starts at a minimum 43% reported free host memory and requires at least 40 GiB free disk. It stops at a sampled group RSS above 28 GiB or after two consecutive samples below 20% free host memory. Each fit also uses JWAS's marker-memory guard at 40% of system RAM.

The dense routes keep one 10 GB Float32 genotype backing matrix in RAM. The dense fast-block routes use views of that matrix and add the block Gram matrices. Packed fits read the shared 625 MB packed file, and packed fast-block fits share one Gram cache of about 44.6 MB. The first packed fast fit creates it, and the remaining packed fast fits reuse it. OS caching is allowed. The held-out design is a separate 102.4 MB file used for score comparison.

Whole-marker effect traces are disabled. Native output consists of the final per-SNP summaries, one residual and one marker-variance value per retained draw, other scalar metadata, and the training ID files. The validation records BayesL's final local-scale count, range and mean, plus final marker and residual variances and model-implied aggregate genomic variance. The latter uses allele frequencies and the fitted shrinkage scales for the independent synthetic SNPs. It is a final-state model calculation.

## Reproduce on macOS

Set `REPORT` to the absolute path of this directory, `JULIA` to the Julia 1.11 executable, and `JULIA_PROJECT` to a project using this JWAS checkout with Metal installed. The analysis requires Python 3 with NumPy.

```sh
scratch=$(mktemp -d -t jwas-packed-bayesl-rrblup)
previous="$REPORT/../2026-12-09-packed-bayesa-bayesb-bayesr"
clang++ -std=c++17 -O3 -mcpu=native \
  "$REPORT/../2026-12-07-50k-by-1m-simulation/reproduce/make_fixture.cpp" \
  -o "$scratch/make_fixture"
"$scratch/make_fixture" "$scratch/panel" 50000 50000 20261207
"$scratch/make_fixture" "$scratch/warmup" 256 512 20261207
"$JULIA" --project="$JULIA_PROJECT" --startup-file=no --threads=1 \
  "$previous/reproduce/prepare.jl" "$scratch"
(cd "$scratch" && shasum -a 256 -c "$previous/input_checksums.sha256")
PYTHONDONTWRITEBYTECODE=1 python3 "$REPORT/reproduce/run.py" "$scratch" "$JULIA" "$JULIA_PROJECT"
python3 -m venv "$scratch/analysis-env"
"$scratch/analysis-env/bin/python" -m pip install numpy
PYTHONDONTWRITEBYTECODE=1 "$scratch/analysis-env/bin/python" "$REPORT/reproduce/compare.py" "$scratch"
```

The comparison writes keyed marker summaries and held-out scores, per-fit measurements, and pairwise numerical checks.
