# Shared packed CPU decoder for ordinary sweeps (#209)

## 50,000 individuals × 50,000 SNPs

**All 16 pairs of fits produced identical results.** The updated CPU path took 162.15 seconds across the 16 measured fits, down from 509.64 seconds for the original (3.14× overall). All 12,000,000 retained marker effects, 3,500,000 marker summary values and 2,400,000 SNP variance draws matched exactly. After the keyed comparisons, a separate byte-level check confirmed that all 190 pairs of files, including 16 extra validation exports, were identical.

| Model | Original fit (s) | Updated fit (s) | Speedup | Updated fit time / sweep (s) | JWAS output per fit (MB) |
|---|---:|---:|---:|---:|---:|
| BayesA | 31.69 | 9.32 | 3.40× | 0.583 | 14.92 |
| BayesB | 29.95 | 7.48 | 4.01× | 0.467 | 11.33 |
| BayesC | 29.80 | 8.94 | 3.33× | 0.559 | 3.27 |
| BayesR | 30.08 | 9.08 | 3.31× | 0.568 | 5.57 |
| BayesL | 31.87 | 10.11 | 3.15× | 0.632 | 7.35 |
| RR-BLUP | 32.02 | 10.11 | 3.17× | 0.632 | 7.35 |
| Annotated two-trait BayesC I | 35.01 | 13.23 | 2.65× | 0.827 | 8.38 |
| Annotated two-trait BayesC II | 34.39 | 12.81 | 2.69× | 0.800 | 9.61 |

Each row averages two fits of 16 ordinary sweeps with four discarded per fit. Speedups divide unrounded means. The per-sweep column divides the full fit time by 16, including setup and output. Output sizes are the same on both versions and exclude the extra validation copy of the marker table.

**Peak RAM and disk.** The original Julia process peaked at 1.65 GiB and the updated process at 1.74 GiB. The difference includes compilation, garbage collection and previous fits. The panel used 628.6 MB including metadata and phenotypes. Each revision produced 135.6 MB of JWAS output across all 16 fits. During the two benchmark processes the largest sampled scratch size was 0.956 GiB, before exporting the joined comparisons. macOS reported at least 88% free memory and 130 GiB available disk space during monitoring.

## What changed

The original CPU sampler reads and unpacks one marker at a time. The new sampler uses the same decoder as CPU fast blocks. It reads up to 32 SNPs together and unpacks independent columns in parallel. The sampler still takes one SNP at a time in file order, computes the dot product against the current residual, draws its effects and immediately updates the residual. Both traits use the same decoded column. Ordinary sweeps need no Gram matrix.

This changes 50,000 JWAS input reads per sweep to 1,563. The last read contains 16 SNPs. Both versions process 625 MB of packed calls per sweep. Physical reads depend on the filesystem cache. At this sample size the new buffers require 400,000 bytes of packed data and 6,400,000 bytes of Float32 data, compared with the original 200,000-byte decoded column plus a 12,500-byte packed buffer. The new workspace is reused for the whole fit.

## Analysis and measurement

- Apple M2 Ultra, 64 GiB unified memory, macOS 26.6, Julia 1.12.3, two Julia threads and four BLAS threads. Both revisions used the same Julia package manifest. The original source was `18ac94e6` and the new implementation was `4c83e8a8`.
- One simulated 2-bit file, with centered 0/1/2 calls and unique IDs. The [panel generator](../2026-12-09-packed-multitrait-bayesc-large/prepare.jl) uses seeds 761465 for genotypes and 925769 for the two traits. The [checksums](inputs.sha256) cover the payload, sidecars and two-trait phenotypes. The path-dependent manifest is excluded.
- All models contain an intercept. For single-trait fits, the first 16 SNPs have alternating effects of ±0.18 plus noise generated with seed 619. Prior genetic and residual variance inputs are 0.20 and 1.0. BayesB and BayesC use a fixed exclusion probability of 0.99. BayesR starts at class probabilities 0.95, 0.03, 0.015 and 0.005 and estimates them.
- The two-trait BayesC fits use samplers I and II, a joint marker covariance, partially missing phenotypes and two annotations (odd SNP indicator and linear trend). Both sample annotation coefficients. See [fit.jl](fit.jl) for covariance matrices and all settings.
- Each revision ran in a separate process. Within each process, each model ran three warm-up sweeps on 320 × 128, then two measured fits on 50,000 × 50,000 with seeds 42611 and 59203. Each fit ran 16 ordinary sweeps, discarded the first four, then saved every remaining marker draw in binary Float32. EBV and heritability output were off.
- Times include the entire public `runMCMC` call, including workspace creation and JWAS output. They exclude input preparation, model construction, warm-up and extra validation exports. The original ran first. The two benchmark processes ran separately with normal macOS filesystem caching. Some original fits overlapped with lower-priority test work. Timings are machine-specific and include normal variation.
- [Per-fit measurements](measurements.csv) include cumulative allocations and the process high-water mark from `Sys.maxrss()`. The latter includes warm-up and earlier fits in that process. It cannot isolate each model's standalone peak. The [macOS runner](run.py) monitors free memory and disk, scratch size and process RSS every two seconds. It stops for RSS above 8 GiB, scratch above 3 GiB, free disk below 10 GiB or free memory below 25%.

## Exact comparison

[compare.jl](compare.jl) pairs model, seed and trait, normalizes marker IDs and checks both key sets, uniqueness and row counts before and after each join. It separately maps the trace columns by the IDs in each file and checks iteration labels 5–16. It checks the returned marker statistics against the saved summaries and compares both revisions with zero numerical tolerance. The summary fields include estimates, SDs, model frequencies and all additional BayesR class frequencies. For BayesA and BayesB the headerless variance samples use the marker mapping from the corresponding trace. Other output files, including annotation coefficients, are compared byte for byte. The next random UInt64 after each fit is checked separately.

See the [counts per model, seed and trait](comparisons.csv) and [sample of aligned marker values](joined_sample.csv). The short paired chains test whether the update and random draw sequence changed. They do not establish posterior convergence.

## Additional two-trait cache check

We also ran both production samplers on the [pilot panel](../2026-12-13-packed-cpu-ordered-tiles/README.md) with 16,384 individuals and 1,027 SNPs. These are separate measurements. Two-trait BayesC sampler I used two Julia threads, three BLAS threads, no annotations, fixed marker covariance and inclusion probabilities, estimated residual covariance and no marker traces. Each seed ran 192 ordinary sweeps, discarded 32 and saved 160. For each seed the 1,027 marker summaries per trait matched exactly across versions and cache settings. All saved residual covariance samples were byte-identical.

| Input | Sampler | Mean fit (s) | Speedup | Peak process RSS (GiB) | Disk reads per fit (GB) | Effective samples/hour |
|---|---|---:|---:|---:|---:|---:|
| Cached | Original | 4.01 | 1.00× | 1.81 | 0.000 | 110,284 |
| Cached | Updated | 2.49 | 1.61× | 1.80 | 0.000 | 177,788 |
| Cache bypass | Original | 8.24 | 1.00× | 2.37 | 6.439 | 53,698 |
| Cache bypass | Updated | 3.70 | 2.23× | 2.28 | 0.808 | 119,706 |

The [cache script](../../packed_cpu_ordered_tiles.jl) instruments the first sweep to select the reader and invokes each revision's production sampler. Cached fits read a warm file. Bypass fits disable macOS caching on a private scratch copy to stress disk access. The script verifies physical bytes read in each condition. Smaller unbuffered reads can consume substantially more physical I/O than the logical payload. Disk reads in the table measure traffic over 192 sweeps. The packed file occupies only 4.2 MB. The same process runs cached fits before bypass fits for each version, so peak RSS can include earlier fits.

Effective samples per hour uses the sum of the two chains' estimated effective sample sizes for the first trait's residual variance divided by the total fit time in hours. The estimator uses the initial positive sequence of paired autocorrelations, capped at 160 per chain. Its values agree for each seed because the sampled trajectories match. This diagnostic applies to that parameter only.

See the [cache timings](cache/measurements.csv), [keyed comparisons](cache/comparisons.csv) and [joined examples](cache/joined_sample.csv).

## Reproduce on macOS

From the updated checkout, instantiate the Julia 1.12 project and use its resolved manifest for both versions. The commands leave the scratch directory in place for inspection.

```sh
set -e
work=$(mktemp -d)
mkdir "$work/baseline"
report=benchmarks/reports/2026-12-13-packed-cpu-209
git archive 18ac94e6 Project.toml src ext | tar -x -C "$work/baseline"
julia --project=. --startup-file=no -e 'using Pkg; Pkg.instantiate()'
cp "$(julia --project=. --startup-file=no -e 'using Pkg; print(Pkg.Types.Context().env.manifest_file)')" "$work/baseline/Manifest-v1.12.toml"
julia --project="$work/baseline" --startup-file=no \
    benchmarks/reports/2026-12-09-packed-multitrait-bayesc-large/prepare.jl "$work"
python3 "$report/run.py" "$work" "$work/baseline" original
python3 "$report/run.py" "$work" "$PWD" optimized
julia --project=. --startup-file=no "$report/compare.jl" "$work"
for original in "$work/original/"*-{42611,59203}/*; do
    cmp "$original" "$work/optimized/${original#"$work/original/"}"
done
```

Run the supplementary cache check with the same two projects in a separate directory.

```sh
mkdir "$work/cache"
for mode in prepare single optimized compare_production; do
    project=$PWD
    if [ "$mode" = single ] || [ "$mode" = prepare ]; then project="$work/baseline"; fi
    OPENBLAS_NUM_THREADS=3 julia --threads=2 --project="$project" --startup-file=no \
        benchmarks/packed_cpu_ordered_tiles.jl "$mode" "$work/cache"
done
```
