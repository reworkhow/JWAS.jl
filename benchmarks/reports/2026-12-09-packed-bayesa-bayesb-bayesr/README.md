# Production BayesA, BayesB, and BayesR benchmark on 50,000 individuals × 50,000 SNPs

## Observed runtime and memory

All 36 production fits completed in 27 minutes 4 seconds. The packed fits peaked at 1.23 GiB physical footprint. Dense fast-block BayesR recorded the highest overall footprint and RSS, at 26.43 GiB and 26.71 GiB. Sampled group RSS peaked at 26.70 GiB. Sampled free host memory was at least 84%, and sampled free disk was at least 133.9 GiB. The workers recorded zero swaps. [Per-fit measurements](measurements.csv) · [Scheduler log](scheduler.log)

| Method | Route | Median target runMCMC (s) | Median target seconds/pass | Median process wall (s) | Peak process footprint (GiB) | Peak RSS (GiB) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| BayesA | Dense Float32 ordinary | 6.34 | 0.396 | 31.43 | 11.54 | 11.82 |
| BayesA | Packed CPU ordinary | 32.30 | 2.019 | 51.18 | 0.86 | 1.10 |
| BayesA | Packed Metal ordinary | 4.94 | 0.309 | 45.67 | 1.17 | 1.55 |
| BayesA | Dense Float32 fast blocks | 23.57 | 1.473 | 48.39 | 20.55 | 21.60 |
| BayesA | Packed CPU fast blocks | 18.54 | 1.159 | 37.23 | 0.97 | 1.21 |
| BayesA | Packed Metal fast blocks | 15.37 | 0.961 | 47.94 | 1.23 | 1.56 |
| BayesB | Dense Float32 ordinary | 4.47 | 0.280 | 28.38 | 11.69 | 11.95 |
| BayesB | Packed CPU ordinary | 30.48 | 1.905 | 48.84 | 0.88 | 1.11 |
| BayesB | Packed Metal ordinary | 4.91 | 0.307 | 37.19 | 1.17 | 1.55 |
| BayesB | Dense Float32 fast blocks | 17.86 | 1.116 | 42.53 | 20.39 | 20.67 |
| BayesB | Packed CPU fast blocks | 11.68 | 0.730 | 30.25 | 0.99 | 1.21 |
| BayesB | Packed Metal fast blocks | 9.92 | 0.620 | 42.51 | 1.21 | 1.58 |
| BayesR | Dense Float32 ordinary | 4.38 | 0.274 | 29.25 | 11.26 | 11.54 |
| BayesR | Packed CPU ordinary | 30.41 | 1.901 | 49.56 | 0.92 | 1.14 |
| BayesR | Packed Metal ordinary | 4.83 | 0.302 | 38.02 | 1.21 | 1.58 |
| BayesR | Dense Float32 fast blocks | 37.79 | 2.362 | 64.23 | 26.43 | 26.71 |
| BayesR | Packed CPU fast blocks | 31.51 | 1.970 | 51.14 | 0.95 | 1.23 |
| BayesR | Packed Metal fast blocks | 29.28 | 1.830 | 63.15 | 1.22 | 1.59 |

Target measurements include sampler initialization and sample writing. Process wall time additionally includes Julia startup, compilation warmup, genotype import, and result validation. Peaks use the higher value across the two seeds. The first packed CPU fast run built the shared Gram file. The other packed fast runs reused it.

### Output disk usage

| Method | Total fit output (MB) | Marker variance trace | Final SNP summary (MB) |
| --- | ---: | ---: | ---: |
| BayesA | 15.626–15.628 | 12.788–12.790 MB | 2.060 |
| BayesB | 15.200–15.201 | 13.195–13.196 MB | 1.226–1.227 |
| BayesR | 3.934–4.196 | 150–156 bytes | 3.154–3.416 |

Each range spans all 12 fits in that family. Each fit saved 12 draws, one per post-burn-in pass. The table uses decimal MB and excludes inputs, the shared cache, and benchmark metadata.

The 36 fit output folders totaled 418.5 MB. The scratch directory occupied 1.31 GB after the joins and fixture verification. Dense training matrices were held in RAM.

## Agreement by marker and held-out ID

Every fit returned 50,000 unique marker IDs, joined against the same training-marker keys. The 512 held-out scores are the sums of centered genotypes times fitted marker effects. Each row summarizes the six same-seed pairs across dense, packed CPU, and packed Metal. The dense seed-to-seed score RMSE provides a reference for finite-chain variation. [Detailed pairwise metrics and inspected marker rows](comparisons.json)

| Method | Schedule | Lowest backend score correlation | Largest backend score RMSE | Dense seed-to-seed score RMSE | Largest whole-panel PIP gap (pp) | Largest planted-effect mean gap | Planted signs recovered per fit |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| BayesA | Ordinary | >0.999999 | 3.72 × 10⁻⁵ | 0.17886 | 0.00 | 3.38 × 10⁻⁶ | 16 of 16 |
| BayesA | Fast blocks | >0.999999 | 2.65 × 10⁻⁶ | 0.19093 | 0.00 | 3.40 × 10⁻⁷ | 16 of 16 |
| BayesB | Ordinary | 0.999802 | 0.00851 | 0.06100 | 16.67 | 0.00011 | 16 of 16 |
| BayesB | Fast blocks | >0.999999 | 1.29 × 10⁻⁷ | 0.05734 | 0.00 | 8.00 × 10⁻⁸ | 16 of 16 |
| BayesR | Ordinary | 0.987946 | 0.06484 | 0.06944 | 58.33 | 0.00599 | 16 of 16 |
| BayesR | Fast blocks | 0.989500 | 0.06068 | 0.06309 | 41.67 | 0.00612 | 16 of 16 |

All planted SNPs had PIP 1.0 across the fits. BayesB ordinary dense and packed CPU also had identical PIPs for all SNPs at both seeds, and all three BayesB fast routes had identical PIPs at each seed. For BayesR, ordinary dense and packed CPU had identical PIPs and class frequencies at both seeds. The largest BayesR whole-panel PIP differences correspond to seven saved draws in ordinary sampling and five in fast blocks. Held-out score correlations against the known genetic signal ranged from 0.9838 to 0.9866 for BayesR across all routes and seeds.

## Keyed benchmark data

| Method | Ordinary marker summaries | Fast-block marker summaries | Ordinary held-out scores | Fast-block held-out scores |
| --- | --- | --- | --- | --- |
| BayesA | [CSV.gz](joined_markers_BayesA_ordinary.csv.gz) | [CSV.gz](joined_markers_BayesA_fast.csv.gz) | [CSV](joined_holdout_BayesA_ordinary.csv) | [CSV](joined_holdout_BayesA_fast.csv) |
| BayesB | [CSV.gz](joined_markers_BayesB_ordinary.csv.gz) | [CSV.gz](joined_markers_BayesB_fast.csv.gz) | [CSV](joined_holdout_BayesB_ordinary.csv) | [CSV](joined_holdout_BayesB_fast.csv) |
| BayesR | [CSV.gz](joined_markers_BayesR_ordinary.csv.gz) | [CSV.gz](joined_markers_BayesR_fast.csv.gz) | [CSV](joined_holdout_BayesR_ordinary.csv) | [CSV](joined_holdout_BayesR_fast.csv) |

## Study design

The benchmark uses the same 50,000 training individuals, 50,000 SNPs, and 512 held-out individuals as the earlier BayesC posterior comparison. The packed fixture was generated from seed `20261207` with independent Hardy–Weinberg SNPs and complete hard calls. The response uses Gaussian noise from seed `619` and 16 planted effects alternating +0.18 and −0.18 on the centered genotypes. The held-out hard calls use seed `102610` and are centered using the training means. Input hashes verify that the packed panel and the held-out design match the prior study.

For each method, dense, packed CPU, and packed Metal ran ordinary sweeps and sequential fast blocks through the production `get_genotypes` and `runMCMC` interfaces at commit `43839ccf`. The working copy also contained local CSV converter changes. The fixture was generated directly in two-bit format. The two seeds, 64001 and 64002, were reused across routes for matched comparisons. Each fit ran 16 genome-wide sweeps or outer passes and discarded the first four. With `output_samples_frequency=1`, every remaining pass contributed to the 12-draw marker summaries. Dense and packed fast blocks have a nominal width of 223. A fast-block `chain_length` of 3,568 yields 16 outer passes. In BayesR fast blocks, each block is visited once per outer pass during burn-in and its width times in each retained pass.

All fits use an intercept, unit residual weights, and Float32 genotypes. The genomic variance prior mean is 0.20, the residual variance prior mean is 1, and variance components are estimated. BayesA includes all markers, with fixed exclusion probability zero. BayesB has fixed exclusion probability 0.99. BayesR estimates its four mixture probabilities, starting at (0.95, 0.03, 0.015, 0.005).

Comparisons are keyed by normalized marker IDs and kept within each prior family and sampler schedule. The scripts also score the held-out genotypes using each fit's mean marker effects and join those results by individual ID. With 12 saved draws and two seeds, these are throughput and functional checks. Differences between finite draws can occur even when samplers apply the same conditional updates. Agreement on convergence or posterior equivalence requires a separate longer study.

## Timing and resource scope

Each fit runs in its own Julia process on the M2 Ultra with four Julia threads and four BLAS threads. A two-pass fit on 256 individuals and 512 SNPs precedes each target as a compilation warmup. Genotype import time and target `runMCMC` wall time are recorded separately. Target wall time includes initialization, workspace setup or Gram-cache verification, sampling, and output writing. Time per pass is this wall time divided by 16, summarized by the median of the two seeds. The operating system reports peak process physical footprint and peak resident set size for the process, including warmup. No timing assumes a cleared operating-system file cache.

The scheduler allows one active worker, checks memory and disk every three seconds, and stops on a group RSS above 28 GiB, less than 40 GiB free disk, or two consecutive samples below 20% reported free host memory. It starts a worker only at or above 43% reported free host memory. Each fit also uses the JWAS marker-memory guard with a threshold of 40% of system RAM.

Dense fits load one 10 GB Float32 input matrix in RAM without copying during import. The existing dense fast-block setup can retain another 10 GB across copied genotype blocks, plus about 44.6 MB for Gram matrices. The packed panel uses 625 MB on disk, and the separate held-out design uses 102.4 MB. Packed fast fits share a single genotype- and layout-keyed Gram file of about 44.6 MB. The first packed fast fit builds it and later fits reuse it. Whole-marker effect draws are disabled. The fit still writes keyed marker summaries, residual and marker variance draws, and mixture probabilities. BayesA and BayesB write a marker variance value for every SNP in each saved draw.

## Reproduce on macOS

Use Julia 1.11 and a Julia project with this JWAS checkout and Metal installed. Set `REPORT` to the absolute path of this directory, `JULIA` to the Julia executable, and `JULIA_PROJECT` to that project. The comparison script requires Python 3 and NumPy.

```sh
scratch=$(mktemp -d -t jwas-packed-abc-r-benchmark)
clang++ -std=c++17 -O3 -mcpu=native \
  "$REPORT/../2026-12-07-50k-by-1m-simulation/reproduce/make_fixture.cpp" \
  -o "$scratch/make_fixture"
"$scratch/make_fixture" "$scratch/panel" 50000 50000 20261207
"$scratch/make_fixture" "$scratch/warmup" 256 512 20261207
"$JULIA" --project="$JULIA_PROJECT" --startup-file=no --threads=1 \
  "$REPORT/reproduce/prepare.jl" "$scratch"
(cd "$scratch" && shasum -a 256 -c "$REPORT/input_checksums.sha256")
PYTHONDONTWRITEBYTECODE=1 python3 "$REPORT/reproduce/run.py" "$scratch" "$JULIA" "$JULIA_PROJECT"
python3 -m venv "$scratch/analysis-env"
"$scratch/analysis-env/bin/python" -m pip install numpy
PYTHONDONTWRITEBYTECODE=1 "$scratch/analysis-env/bin/python" "$REPORT/reproduce/compare.py" "$scratch"
```

The comparator writes per-fit measurements, pairwise metrics, and separate joined marker and holdout tables for each method and schedule.
