# Packed multi-trait annotated BayesC on Mac Studio

The reproducer fits the same synthetic panel of 3,000 individuals and 2,048 SNPs with two traits, two annotation columns, and asymmetric missing phenotypes. It compares the production dense, packed CPU, and packed Apple Metal entry points. All runs use sampler I, two Julia threads, one BLAS thread, and seeds 42611 and 59203.

| Schedule | Chain length | Outer passes | Burn-in passes | Saved draws per seed |
|---|---:|---:|---:|---:|
| Ordinary marker sweeps | 96 | 96 | 24 | 36 |
| Sequential fast blocks | 384 | 24 | 8 | 8 |

The fast-block width is 16. Ordinary Metal uses tiles of 128 markers. The timing comparisons use the same schedule and seed in each pair. Fit times measure `runMCMC` after a tiny warmup and include backend setup and posterior output. Peak RSS and peak physical footprint are whole-process values from macOS `/usr/bin/time -l`. Each process handles one route and two seeds sequentially, so the peak numbers are shared by that route's two rows.

The script saves full posterior summaries in a temporary directory and disables writing individual marker-effect draws. The measured comparisons use an explicit trait and marker ID join. They require every expected key to occur exactly once on each side and in the joined result. Annotation estimates are aligned by step and annotation name.

## Measured results

Mac Studio (Apple M2 Ultra, 64 GiB), macOS 26.7.3, Julia 1.12.3, Metal.jl 1.13.0.

| Route | Fit s, seed 42611 | Fit s, seed 59203 | Peak RSS GiB | Peak footprint GiB | Output KiB per fit |
|---|---:|---:|---:|---:|---:|
| dense | 0.850 | 0.415 | 1.55 | 1.23 | 187–188 |
| packed-cpu | 1.623 | 1.251 | 1.56 | 1.22 | 187–188 |
| packed-metal | 1.789 | 0.852 | 1.97 | 1.57 | 187–188 |
| dense-fast | 1.099 | 0.689 | 1.54 | 1.21 | 175–178 |
| packed-cpu-fast | 1.948 | 1.198 | 1.58 | 1.25 | 175–177 |
| packed-metal-fast | 2.743 | 1.918 | 1.96 | 1.56 | 175–178 |

The first packed CPU fast fit built the Gram cache. Its second fit and both
Metal fast fits reused it. The fit timing includes setup and any cache load.

Across all 16 comparisons, the smallest posterior marker-effect correlation
was 0.9999999999998. The largest marker-effect difference was 2.0e-07.
Marker inclusion-frequency correlations were 1.0, and the joined annotation
coefficient estimates matched for both seeds and schedules.

The dense Float32 genotype matrix occupied 24.58
MB before sampler workspaces. The packed genotype payload and metadata used
1.62 MB on disk. The shared Gram cache used
128.2 KiB. Total scratch files occupied
17.86 MB before cleanup, including
the 12.34 MB raw input CSV, logs, and fit
outputs. On this small fixture, dense fits were fastest and Julia and Metal
runtime memory dominated the whole-process peak.

[Fit measurements](measurements.csv) · [Aligned comparisons](comparisons.csv) ·
[Joined sample](joined_sample.csv) · [Artifact sizes](artifacts.csv)

## Reproduction

Install `JWAS` from the checkout you want to test and ensure the Julia project can load `CSV`, `DataFrames`, and `Metal`. On an Apple silicon Mac, run the following from the repository root. Pass an optional output directory to keep a prior report intact.

```sh
julia --project=/path/to/benchmark/environment --startup-file=no --threads=2 \
  benchmarks/reports/2026-12-09-packed-multitrait-bayesc/reproduce.jl
```

The input guard caps the dense reference at 32 MB before allocation. The raw hard-call CSV is capped at 14 MB. Only the summaries and a small set of joined rows are retained after the script cleans up its temporary data. The fixture provides a bounded implementation benchmark. Its timing and chain lengths do not characterize a million-SNP run.
