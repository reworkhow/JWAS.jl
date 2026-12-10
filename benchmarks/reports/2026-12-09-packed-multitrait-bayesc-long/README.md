# Longer BayesC chains on a 50,000 × 50,000 panel

The benchmark reruns dense CPU, packed CPU, and packed Apple Metal
multi-trait BayesC on the [same synthetic panel](../2026-12-09-packed-multitrait-bayesc-large/README.md)
with two annotated quantitative traits and partially missing phenotypes.
Each backend uses Gibbs sampler I, seeds 42611 and 59203, two Julia threads,
and four BLAS threads.

| Schedule | `chain_length` | Outer passes | Burn-in passes | Sample interval | Saved draws per fit |
|---|---:|---:|---:|---:|---:|
| Ordinary | 192 | 192 | 48 | 4 | 36 |
| Sequential fast blocks, width 32 | 1536 | 48 | 12 | 1 | 36 |

Fast blocks repeat each block according to its own width within each pass.
Ordinary and fast-block comparisons pair the same schedule and seed.

The runner decodes the dense reference to one 10 GB Float32 matrix in RAM.
Packed inputs reuse the same 625 MB hard-call payload, and the fast routes
share one compatible Gram file. Marker-effect draws are kept out of the
output files. Fits are serial, subject to the same RAM and disk limits as
the short benchmark. Time inside `runMCMC` includes sampler setup and final
posterior output. Whole-process timing and peak RSS include warmup.

## Runtime and resources

| Schedule | Backend | Fit time across the two seeds | Peak process RSS |
|---|---|---:|---:|
| Ordinary | Dense CPU | 72.45–73.57 s | 12.01 GiB |
| Ordinary | Packed CPU | 407.03–408.88 s | 1.72 GiB |
| Ordinary | Packed Metal | 59.71–60.84 s | 2.17 GiB |
| Fast blocks | Dense CPU | 94.18–94.38 s | 11.80 GiB |
| Fast blocks | Packed CPU | 139.62–143.59 s | 1.84 GiB |
| Fast blocks | Packed Metal | 138.18–141.93 s | 2.27 GiB |

Ordinary Metal took 16–19% less time inside `runMCMC` than the seed-matched
dense fits. Including warmup, the fresh Metal processes took 105.68–106.69 s
and dense took 102.92–104.29 s. The dense route was fastest for fast blocks.
The first packed CPU fast-block fit built the 6.40 MB cache. The other three
packed fast-block fits reused it.

Scratch files peaked at 688.7 MB. All 12 timed children stayed within the
safety limits and reported zero swaps. Available disk stayed above 133 GiB.
The temporary synthetic data and full fit outputs were removed after validation.

## Agreement with longer chains

The paired comparisons match exactly 50,000 SNPs per trait by explicit marker
ID. Short and long runs use the same seeds and panel. Dense comparisons across
independent seeds show the sampling variability within the reference method.

| Schedule | Comparison | Effect correlation, short | Effect correlation, long | Inclusion-frequency correlation, short | Inclusion-frequency correlation, long |
|---|---|---:|---:|---:|---:|
| Ordinary | Packed CPU vs. dense | 0.9250–0.9395 | 0.9975–0.9983 | 0.6019–0.6589 | 0.9334–0.9500 |
| Ordinary | Packed Metal vs. dense | 0.8667–0.8845 | 0.9970–0.9981 | 0.3030–0.3439 | 0.9294–0.9466 |
| Ordinary | Dense, different seeds | 0.8643–0.8826 | 0.9976–0.9980 | 0.2941–0.3387 | 0.9342–0.9478 |
| Fast blocks | Packed CPU vs. dense | 0.9111–1.0000 | 0.9929–1.0000 | 0.6351–1.0000 | 0.8434–1.0000 |
| Fast blocks | Packed Metal vs. dense | 1.0000 | 0.9959–1.0000 | 1.0000 | 0.9204–1.0000 |
| Fast blocks | Dense, different seeds | 0.8110–0.8457 | 0.9930–0.9951 | 0.2881–0.2928 | 0.8474–0.8481 |

The longer ordinary runs gave much closer agreement for both posterior mean
effects and inclusion frequencies. The long packed-versus-dense ranges are
comparable to the long dense cross-seed results for the same schedule.
Values displayed as 1.0000 are rounded. These are comparisons of posterior
summaries on a synthetic panel. Prediction accuracy and MCMC convergence
would require separate validation.

[Timing and memory](measurements.csv) · [Paired comparisons](comparisons.csv) ·
[Cross-seed comparison](seed_agreement.csv) · [Joined marker sample](joined_sample.csv) ·
[Artifact sizes](artifacts.csv)

## Reproduction

Use a Julia project with the feature checkout, Metal, CSV, and DataFrames
available on Apple silicon. Start with an empty scratch directory. The
shared runner checks memory and disk during each timed process and rejects
existing output for an incomplete fit. See the [runner's safety checks](../2026-12-09-packed-multitrait-bayesc-large/README.md#reproduction).

```sh
julia --project=/path/to/benchmark/environment --startup-file=no --threads=2 \
  benchmarks/reports/2026-12-09-packed-multitrait-bayesc-large/prepare.jl /path/to/scratch
JWAS_MT_BENCH_PROFILE=long julia --project=/path/to/benchmark/environment --startup-file=no --threads=2 \
  benchmarks/reports/2026-12-09-packed-multitrait-bayesc-large/run.jl /path/to/scratch /path/to/report
```
