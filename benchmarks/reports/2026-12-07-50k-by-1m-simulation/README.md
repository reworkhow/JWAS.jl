# JWAS BayesC benchmark on 50,000 individuals × 1 million SNPs

All four packed methods completed full-width fits on the Mac Studio. The two dense methods completed RAM-resident pilots with 50,000 SNPs and all 50,000 people. A full dense Float32 matrix would require 200 GB of RAM, plus 0.892 GB for fast-block Gram matrices and additional working memory. The benchmark created no dense matrix file and recorded zero process swaps across all fits.

| Method | SNPs measured | Measured s per pass, sparse / high | Projected full-width sampling | Peak process RAM | Input and cache disk usage |
| --- | ---: | ---: | ---: | ---: | ---: |
| Packed CPU ordinary | 1,000,000 | 37.23 / 39.77 | 51.71–55.23 h | 1.06 GiB | 12.53 GB |
| Packed Metal ordinary | 1,000,000 | 4.23 / 4.23 | 5.87–5.88 h | 1.98 GiB | 12.53 GB |
| Packed CPU fast blocks | 1,000,000 | 12.17 / 22.60 | 1.51–2.81 h | 1.98 GiB | 13.42 GB |
| Packed Metal fast blocks | 1,000,000 | 10.23 / 22.45 | 1.27–2.79 h | 2.24 GiB | 13.42 GB |
| Dense Float32 ordinary | 50,000 | 0.195 / 0.333 | 5.41–9.25 h, extrapolated | 10.23 GiB on pilot | 12.53 GB shared source |
| Dense Float32 fast blocks | 50,000 | 0.448 / 0.958 | 1.12–2.38 h, extrapolated | 10.25 GiB on pilot | 12.53 GB shared source |

The simulation took 14.52 seconds to write the packed file. The 12.50 GB packed payload and 26 MB of sidecars are shared by every method. A fast-block fit can add one 0.892 GB reusable Gram file. The largest result directory used 43.8 MB. The sampled peak Metal allocator usage was 58.4 MB for ordinary sweeps and 72.1 MB for fast blocks.

Metal built the full-width Gram file in 11.48 seconds, compared with 67.96 seconds on CPU. Metal and CPU loaded the same Metal-built file in 2.86 and 2.89 seconds. The file's identity, size, and modification time were stable through both loads.

## Result checks

Each fit saved the expected number of draws and returned the expected unique SNP IDs. All 16 simulated effects had the correct sign and were included in every saved draw in all 12 fits.

| Packed CPU and Metal comparison | Normalized SNP IDs matched | Correlation of marker-effect means | Identical inclusion frequencies |
| --- | ---: | ---: | ---: |
| Ordinary, sparse | 1,000,000 | 0.895028 | 991,069 |
| Ordinary, high inclusion | 1,000,000 | 0.999993 | 999,961 |
| Fast blocks, sparse | 1,000,000 | 0.966917 | 996,495 |
| Fast blocks, high inclusion with shared Gram file | 1,000,000 | 1.000000 rounded | 1,000,000 |

The comparisons join by normalized `Marker_ID` within the same schedule, prior, and seed. The high-inclusion fast-block pair differed by at most 3.53 × 10⁻⁸ in marker-effect means. The sparse fits show larger short-chain differences. CPU and Metal sum Float32 projections in different orders, which can change individual inclusion draws. Assessing long-run posterior agreement requires longer chains.

[Per-fit measurements](measurements.csv) · [Comparison metrics](comparison_metrics.json) · [Joined marker sample](joined_marker_sample.csv)

## Simulation and benchmark settings

The simulated panel has 50,000 individuals and 1,000,000 independent SNPs. The generator uses a fixed seed of `20261207` and cycles the allele probability through 0.125, 0.25, and 0.50. It samples two alleles per call and writes 0/1/2 genotypes directly to JWAS's marker-major two-bit format. There are no missing calls. The phenotype uses standard normal noise with seed `619` and effects of alternating +0.18 and −0.18 at the first 16 centered SNPs. The [fixture checks](fixture_validation.json) include an independent decode of 79 SNPs and confirm the packed counts, means, and centered column norms.

JWAS `f7f04390` ran single-trait BayesC with an intercept, Float32 genotypes, and unit residual weights. The Apple M2 Ultra had 64 GiB unified RAM. Julia 1.11.6 used eight Julia threads and four OpenBLAS threads. The GPU methods used Metal.jl 1.13.0. Each method ran in its own process with a small warm-up and normal macOS file caching. The sparse case uses fixed exclusion probability `Pi=0.99` and seed `73`. The high-inclusion case uses `Pi=0.10` and seed `314`.

The full-width packed cases each ran four sweeps or outer passes, saving a draw at every pass. The dense pilot cases ran 12 passes on the first 50,000 markers with all 50,000 individuals. Dense genotypes were decoded into a single 10 GB RAM-resident matrix and adopted by JWAS without a copy. The fit suppressed per-draw marker-effect files, EBVs, and heritability output. Final marker summaries and the scalar chains were saved.

Steady timing is the mean of the intervals between completed passes after pass one. `runMCMC` wall time includes workspace setup and final output. Peak RAM is the maximum physical footprint reported by macOS `/usr/bin/time -l` for each process, including warm-up. This excludes any additional reclaimable filesystem cache. The separately reported Metal allocation is sampled unified memory and can overlap the process footprint.

The projected sampling time multiplies the steady rate by 5,000 ordinary sweeps or by 448 fast-block outer passes. With `fast_blocks=true` and 50,000 individuals, the block width is 223, so `chain_length=100_000` resolves to 448 outer passes. Dense rates have an additional 20× scaling factor from the pilot width to one million SNPs and assume comparable sustained memory bandwidth on a machine with enough RAM. These are short throughput and correctness benchmarks. Longer chains are necessary to measure convergence or effective sample size per hour.

## Reproduce

Use a Julia 1.11 environment with JWAS developed from this checkout and Metal.jl 1.13 available. Copy the contents of [reproduce](reproduce/) to a fresh work directory with room for about 15 GB. Run the dense pilots on a 64 GiB or larger Mac with sufficient available memory. The runner checks memory pressure before each dense fit.

```sh
clang++ -std=c++17 -O3 -mcpu=native make_fixture.cpp -o make_fixture
./make_fixture "$PWD/panel" 50000 1000000 20261207
./make_fixture "$PWD/warmup" 256 1024 619
python3 validate_fixture.py panel 50000 1000000 > fixture_validation.json
bash run.sh /path/to/julia /path/to/jwas-environment
python3 measurements.py .
python3 compare_outputs.py . --require-dense --save-full-joins
```
