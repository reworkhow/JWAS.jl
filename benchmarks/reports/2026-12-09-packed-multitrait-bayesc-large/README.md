# Packed multi-trait BayesC on a 50,000 × 50,000 panel

This benchmark compares six production JWAS BayesC paths for one synthetic
panel of 50,000 individuals and 50,000 SNPs. The model jointly fits two
quantitative traits with marker annotations. The traits share some causal
markers, with other effects specific to each trait. Phenotypes have different
missing rows by trait, with at least one observed trait per individual.

The generator writes hard calls directly to the JWAS 2-bit format. It checks
the packed payload, dimensions, IDs, selected-marker mapping, and centered
marker norms using JWAS's loader and decoder. The same calls and phenotype
rows feed every fit. The dense reference decodes into one 10.00 GB Float32
matrix, centers it in place, and uses shared genotype views. No dense matrix
file is written. The packed payload is 625.0 MB. Packed sidecars and
phenotypes bring the fixture to 628.6 MB.

| Schedule | Chain length | Outer passes | Burn-in passes | Draws saved per seed |
|---|---:|---:|---:|---:|
| Ordinary | 16 | 16 | 4 | 6 |
| Sequential fast blocks, width 32 | 192 | 6 | 1 | 5 |

Each route uses Gibbs sampler I, two Julia threads, four BLAS threads, and the
same two seeds. Ordinary Metal uses 256-marker tiles. Each measured fit runs
in a fresh process after a small warmup. Fit time is wall time inside
`runMCMC`, including sampler workspace setup and written posterior summaries.
Genotype import time is also measured. Peak RSS and peak physical footprint
are process measurements from macOS `/usr/bin/time -l`. Comparisons use the
same seed and schedule. Fast-block passes and ordinary sweeps do different
amounts of work.

The measured run uses a 64 GiB Apple M2 Ultra Mac Studio, macOS 26.7.3,
Julia 1.12.3, and Metal.jl 1.13.0. Fits run serially. The dense matrix
allocation is capped at 10 GB. The benchmark has a 2 GiB scratch cap and
an external watchdog with per-process RSS limits of 20 GiB for dense and
10 GiB for packed. The watchdog also checks available system memory and
disk. Individual marker-effect draw files are disabled.

## Runtime and memory

Ranges show the two seed-matched fits per route. Import starts from the same
prepared genotype file. The measurements exclude preprocessing a raw CSV.

| Schedule | Backend | Genotype import | Fit time | Peak process RSS |
|---|---|---:|---:|---:|
| Ordinary | Dense CPU | 3.55–3.79 s | 8.79–8.86 s | 11.65–11.70 GiB |
| Ordinary | Packed CPU | 0.01–0.02 s | 35.66–35.76 s | 1.59 GiB |
| Ordinary | Packed Metal | 0.01 s | 6.49–6.86 s | 2.00–2.03 GiB |
| Fast blocks | Dense CPU | 3.57 s | 14.61–14.77 s | 11.57–11.61 GiB |
| Fast blocks | Packed CPU | 0.02–0.06 s | 19.65–21.61 s | 1.50–1.58 GiB |
| Fast blocks | Packed Metal | 0.01 s | 18.51–18.63 s | 1.96–2.05 GiB |

Ordinary Metal fit time was 22–27% lower than dense in the seed-matched
comparisons. It used about 83% less peak RSS. The ordinary packed CPU route
used about 86% less peak RSS and took about four times as long as dense.
Dense was fastest on the measured fast-block schedule.

The first packed CPU fast fit built the 6.40 MB shared Gram cache, with
setup taking 3.01 s. The second CPU fit and both Metal fits reused it, with
setup taking 0.15–0.16 s. The table includes setup. Per-process wall time in
the measurements file also includes Julia startup and warmup. With this
protocol, fresh ordinary Metal processes took 51.48–53.66 s and fresh
ordinary dense processes took 39.46–39.73 s.

The watchdog observed all 12 timed children and completed without a safety
stop. The largest measured process RSS was 11.70 GiB, macOS reported zero
swaps for all fits, and scratch use reached 692.7 MB. Available disk stayed
above 133 GiB.

## Marker-effect agreement

Each comparison joins posterior summaries on trait and normalized marker
ID, then checks that all 50,000 markers appear exactly once per trait on
each side. The paired comparisons hold the schedule and seed fixed.

| Schedule | Comparison | Correlation of posterior mean marker effects |
|---|---|---:|
| Ordinary | Packed CPU vs. dense, paired seeds | 0.925–0.940 |
| Ordinary | Packed Metal vs. dense, paired seeds | 0.867–0.884 |
| Ordinary | Dense vs. dense, different seeds | 0.864–0.883 |
| Fast blocks | Packed CPU vs. dense, paired seeds | 0.911–1.000 |
| Fast blocks | Packed Metal vs. dense, paired seeds | >0.999999999998 |
| Fast blocks | Dense vs. dense, different seeds | 0.811–0.846 |

The difference between two dense seeds supplies a reference for Monte Carlo
variation in these short runs. Inclusion frequencies were less stable in
the ordinary schedule. This experiment measures runtime, resource use, and
short-chain agreement. Convergence and prediction accuracy require a separate
analysis with longer chains and independent validation data.

[Timing and RAM](measurements.csv) · [Paired comparisons](comparisons.csv) ·
[Dense seed comparisons](seed_agreement.csv) ·
[Joined marker examples](joined_sample.csv) · [Artifact sizes](artifacts.csv)

## Reproduction

Use a Julia environment with the feature checkout, CSV, DataFrames, and Metal
available. Choose an empty scratch directory and retain the report artifacts
separately.

```sh
julia --project=/path/to/benchmark/environment --startup-file=no --threads=2 \
  benchmarks/reports/2026-12-09-packed-multitrait-bayesc-large/prepare.jl /path/to/scratch
julia --project=/path/to/benchmark/environment --startup-file=no --threads=2 \
  benchmarks/reports/2026-12-09-packed-multitrait-bayesc-large/run.jl /path/to/scratch /path/to/report
```

The runner checks system memory headroom and disk space before each fit and
once per second during each timed process. It stops the timer and benchmark
child together if the sampled RSS exceeds 20 GiB for dense or 10 GiB for
packed, or if a memory or disk headroom check fails. It also checks the
process's reported peak RSS after completion. After an interrupted fit, use a
fresh scratch directory or move aside that route and seed's incomplete fit
and warmup output before retrying.
