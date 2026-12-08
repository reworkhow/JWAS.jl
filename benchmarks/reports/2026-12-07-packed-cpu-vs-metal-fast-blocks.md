# Packed CPU and Metal fast-block benchmarks

Both backends run production single-trait packed BayesC with the same
sequential fast-block schedule, unit weights, Float32 dosages, and reusable
within-block Gram format. The benchmark runs on an Apple M2 Ultra with
64 GiB unified RAM, Julia 1.11.6, eight Julia threads, and four OpenBLAS
threads. The fixed exclusion priors are 0.99 with seed 73 and 0.10 with
seed 314. Both runs use the same packed synthetic genotypes and phenotype
generator with one intercept and 16 simulated signal markers.

The target panels each contain one million SNPs. The 50,000-person panel
uses 223-SNP blocks and reads a 12.5 GB packed file on the internal SSD
with macOS file caching enabled. The million-person panel uses 1,000-SNP
blocks and reads a 250 GB packed file from the external USB SSD with file
caching disabled on the descriptor. The 100,000 chain-length setting gives
448 and 100 outer passes respectively. An outer pass traverses all SNPs
and repeats the marker visits inside each block.

CPU sampling loads the original Metal-built Gram caches to hold the Gram
values constant across the measured CPU and GPU sampling. The CPU
benchmark times its own Gram construction independently of the full-width
sampling comparison. [Metal benchmark](2026-12-07-packed-metal-fast-blocks.md)

Sampling projections multiply the observed pass times by the target pass
counts. At 50,000 individuals the rate is the average of passes two and
three from each of the two seeds. At one million individuals the rate is
the first complete pass after workspace setup, including sampler
initialization. Timing excludes packed-file preparation and per-draw
marker files, EBVs, and heritability calculations.

## Full-width sampling

| Individuals | Backend | Sparse pass | High-inclusion pass | Projected sampling, sparse to high inclusion | Peak process physical footprint |
| ---: | --- | ---: | ---: | ---: | ---: |
| 50,000 | Packed CPU | 12.12 s | 22.34 s | 1.51–2.78 h | 2.00 GiB |
| 50,000 | Packed Metal | 10.21 s | 23.15 s | 1.27–2.88 h | 2.36 GiB |
| 1,000,000 | Packed CPU | 398.35 s | 522.33 s | 11.07–14.51 h | 9.56 GiB |
| 1,000,000 | Packed Metal | 349.54 s | 459.46 s | 9.71–12.76 h | 9.46 GiB |

Physical footprint is the peak memory macOS charged to the process across
the warm-up and both fits. The operating system can also retain packed-file
pages in its file cache. Disk sizes use decimal GB. At 50,000 individuals,
the calculated CPU workspace is 0.939 GB and the Metal workspace is 0.955 GB.
Both backends use the same 12.5 GB packed file and 0.892 GB saved Gram file.
At one million individuals the calculated workspaces are 8.250 GB for CPU
and 8.291 GB for Metal. Both use the same 250 GB packed file and 4.00 GB
saved Gram file. During each CPU fit the external SSD transferred about
250 GB. CPU sampling took about 14% longer per pass than Metal in both
million-person fits.

## Gram setup

| Individuals | CPU cold setup | Metal cold setup | CPU shared-cache reload | Metal reload |
| ---: | ---: | ---: | ---: | ---: |
| 50,000 | 68.42 s, measured | 11.82 s, measured | 2.83–2.87 s | 2.74 s |
| 1,000,000 | About 50 min, pilot projection | 7m 50s, measured | 12.28–12.30 s | 12.19 s |

The million-person CPU cold pilot measured 24.11 s for 8,000 SNPs in
eight blocks. The projection scales setup by block count. The full panel
also incurs sustained SSD reads, while much of the pilot fit used the
system file cache. The full-width 50,000-person CPU run built its own
0.892 GB Gram file and verified that the second fit reused it.

## Paired marker checks

Each CPU and Metal pair matched all one million expected unique marker
IDs after normalization. A sample of the joined rows was inspected across
the panel. Marker-effect correlations were at least 0.999987 for the four
size and inclusion combinations. The inclusion-frequency summaries
matched for all 50,000-person markers and differed at one SNP per fit at
one million people. These comparisons describe the measured short fits.

## Reproducing the measurement

The [benchmark driver](../packed_metal_fast_blocks.jl) accepts `--cpu` to
select the CPU path and `--reuse-gram` to require an existing compatible
cache. Its default mode selects Metal and expects a fresh cache path.
Pass the packed fixture and warm-up prefixes, output directory, Gram path,
and measured outer-pass count. On macOS the optional device argument
enables uncached reads and records physical-drive transfers.

```sh
julia --project=/path/to/jwas-environment --threads=8 --startup-file=no \
  benchmarks/packed_metal_fast_blocks.jl PACKED_PREFIX WARMUP_PREFIX \
  OUTPUT_DIR GRAM_CACHE OUTER_PASSES [SSD_DEVICE] --cpu --reuse-gram
```
