# Ordinary packed CPU sweeps for two-trait BayesC (#209)

**Recommendation.** Take the 32-SNP reader with immediate residual updates forward for a larger trial. In these fits it reproduced the baseline marker summaries exactly and required no cross-product cache. Both tiling strategies were faster than the original. The small time difference between them varied with the cache condition. There is no change to the JWAS default.

## Results on 16,384 individuals and 1,027 SNPs

Each fit used 192 ordinary sweeps with 32 discarded and 160 retained. These results are from the final serial run on Apple M2 Ultra with two seeds per condition.

| Input | Method | Mean fit (s) | Speedup | Peak process RSS (GiB) | Disk reads per fit (GB) | ESS/hour |
|---|---|---:|---:|---:|---:|---:|
| Cached | Single | 4.047 | 1.00× | 1.84 | 0.000 | 109,323 |
| Cached | Tile | 2.175 | 1.86× | 1.81 | 0.000 | 203,363 |
| Cached | Gram | 2.096 | 1.93× | 1.74 | 0.000 | 211,047 |
| Disk-backed | Single | 8.154 | 1.00× | 2.31 | 6.439 | 54,255 |
| Disk-backed | Tile | 2.786 | 2.93× | 2.09 | 0.808 | 158,787 |
| Disk-backed | Gram | 3.249 | 2.51× | 2.02 | 0.812 | 136,152 |

Fit times are arithmetic means over the two seeds. Speedup divides the baseline mean by the method mean for the same cache condition. Disk reads are the mean bytes read per fit, distinct from the size of the stored file. Peak process RSS is the larger of the two high-water marks. Effective samples per hour divide the sum of both chains’ residual-variance ESS by their combined wall time in hours.

## Interpretation

- **Agreement.** All 1,027 markers per trait matched by ID for both seeds and input conditions. Tile reproduced the baseline estimates, posterior SDs and inclusion frequencies exactly. Gram matched all inclusion frequencies. Its largest absolute differences were 1.54 × 10⁻⁷ for marker means and 3.24 × 10⁻⁸ for SDs, rounded up. The different summation order can change subsequent draws on other data.
- **Where time went.** In a [separate profile](profile.csv), reading and decoding 1,027 markers took a median 12.81 ms per cached sweep and 40.68 ms per disk-backed sweep. These are 80% and 87% of the sum of the four median stage times. Each median uses sweeps 12–18 of two short profiling runs. Per-marker timers add overhead, so these measurements describe the main costs and are excluded from the fit times.
- **Memory.** The two main tile buffers require 2,228,224 bytes for this panel. The Gram variant adds 131,108 bytes for cross-products. At 50,000 individuals and one million SNPs, 32-column buffers would take 6.8 MB and the full within-tile Float32 Gram matrices would add 128 MB. These are calculated workspace sizes only. Neither method writes cross-products to disk in this experiment.
- **Limits.** Both tiles use the existing optimized, threaded block decoder. The speedup reflects changes to both decoding and read size. Cache bypass caused particularly high read amplification for small requests. The panel is much smaller than a million SNPs, and the measured ratios should not be extrapolated directly to large datasets, different drives or other models.

## Methods

This benchmark runs the public `runMCMC` path. The standalone [script](../../packed_cpu_ordered_tiles.jl) adds a more specific sweep dispatch only in its Julia process. Each SNP receives one conditional update in order per sweep. The package default is unchanged.

- **Single** calls the original ordinary packed CPU implementation. It reads and decodes each SNP, computes dot products for each trait and updates residuals immediately.
- **Tile** reads up to 32 adjacent SNPs together using the threaded packed CPU decoder. It uses the same ordered dot products and immediate residual updates.
- **Gram** uses the same decoder and precomputes within-tile cross-products in memory once per fit. It projects both residuals onto the tile, updates projections after every SNP and applies the net residual change to each trait at the end of the tile. It uses one pass through the tile. The sequential fast-block schedule would visit each marker repeatedly.

### Dataset and measurements

The simulated panel has 16,384 individuals, 1,027 SNPs, two quantitative traits, independent 0/1/2 calls and three causal SNPs. The last tile has three columns. The packed payload occupies 4,206,592 bytes. Each sweep uses 1,027 single-marker reads or 33 tile reads. These count calls in JWAS. The operating system may issue different physical reads. Both simulations and the analysis use the same marker order.

- Julia 1.12.3, Apple M2 Ultra, two Julia threads and three BLAS threads. Each method runs in a new process. Within each process the warm-cache runs precede the disk-backed runs, with a six-sweep warm-up for each storage condition.
- Multi-trait BayesC sampler I, fixed marker covariance and inclusion probabilities, estimated residual covariance, ordinary sweeps, no marker traces. The data seed is 732. The two MCMC seeds are 42611 and 59203. Each fit uses 192 sweeps, discards 32 and saves 160 draws at interval 1.
- Fit time includes all of `runMCMC`, including workspace setup, building cross-products where applicable and posterior output. It excludes data generation, packing, opening genotypes, building the model and compiling during warm-up. The separate sweep time excludes workspace setup.
- Peak RSS is a process high-water mark, including compilation, warm-up and any earlier fits in that process. Cumulative allocated bytes count allocations over the whole fit, including objects later freed. Both are reported in [measurements.csv](measurements.csv).
- ESS is estimated for the residual variance of trait 1 using the initial positive sequence of paired autocorrelations, capped at 160. MCSE is its sample SD divided by the square root of ESS. The estimates describe this quantity on this small panel. They cannot establish convergence or effective sample size for each SNP.
- Warm runs use normal macOS filesystem caching. For the disk-backed stress test the script makes a separate temporary copy of the payload, invalidates only that copy’s cached pages, and sets Darwin’s `F_GLOBAL_NOCACHE` on the scratch file. It verifies physical read counts using `proc_pid_rusage` and rejects mislabeled runs. The system can read more bytes than requested for small unbuffered reads. This setup exaggerates some costs compared with a normal partially cached file.

### Validation

The script checks residuals and projections against immediate marker updates for full and partial tiles at both seeds. It normalizes marker IDs and checks expected counts, key sets and uniqueness before a validated one-to-one join within each seed and trait. All comparisons use the corresponding warm single-marker run as the reference. [Comparisons](comparisons.csv) include all three summaries and [sample rows](joined_sample.csv) show matched values. The profile uses separate, instrumented fits to keep instrumentation overhead out of the timing comparisons.

### Reproduction on macOS

This pilot predates the shared CPU decoder. It relies on the old single-marker
dispatch. Run it with the archived source at `18ac94e6` from the repository root.
For the production comparison see the [50,000 × 50,000 benchmark](../2026-12-13-packed-cpu-209/README.md).

```sh
set -e
work=$(mktemp -d)
mkdir "$work/original"
git archive 18ac94e6 Project.toml src ext | tar -x -C "$work/original"
julia --project="$work/original" --startup-file=no -e 'using Pkg; Pkg.instantiate()'
for mode in prepare profile single tile gram compare; do
    OPENBLAS_NUM_THREADS=3 julia --threads=2 --project="$work/original" --startup-file=no \
        benchmarks/packed_cpu_ordered_tiles.jl "$mode" "$work"
done
```
