# Streaming Genotype Backend

The opt-in streaming backend runs Bayesian marker models on large packed
genotype files in JWAS.

## Status and Design

- Dense loading remains the default and primary path.
  - `get_genotypes(...; storage=:dense)` (default)
  - Existing dense workflows are unchanged.
- Streaming loading is additive and opt-in.
  - `get_genotypes(...; storage=:stream)`
  - The optional Metal backend is experimental.

## Supported Scope

- Single-trait `BayesA`, `BayesB`, `BayesC`, `BayesR`, `BayesL`, and `RR-BLUP`
- Multi-trait `BayesC` with `constraint=false`. Marker annotations are supported
  for exactly two traits.
- Ordinary sweeps on CPU or Metal
- Sequential fast blocks on CPU or Metal
- Unit residual weights only
- `double_precision=false` only
- Complete genomic data only (no single-step)
- Exact genotype/phenotype ID match and order required
- `outputEBV` and `output_heritability` are disabled in streaming mode

In BayesA and BayesB, each saved draw writes a variance value for every SNP.
`output_marker_effect_samples=false` suppresses the marker-effect trace.

## Public API

### `prepare_streaming_genotypes(...)`

One-time converter from text genotype file to packed marker-major 2-bit files.

```julia
prefix = prepare_streaming_genotypes(
    "genotypes.csv";
    output_prefix = "genotypes_stream",
    separator = ',',
    header = true,
    missing_value = 9.0,
    quality_control = true,
    MAF = 0.01,
    center = true,
    conversion_mode = :lowmem,   # :lowmem | :dense | :auto
    auto_dense_max_bytes = 2^30, # used only when conversion_mode=:auto
    tmpdir = nothing,          # optional temp workspace for conversion spool
    cleanup_temp = true,       # remove temporary conversion files after success
    disk_guard_ratio = 0.9,    # fail fast if required bytes exceed ratio * free bytes
)
```

Pass the returned `prefix` to `get_genotypes`. Both conversion modes first
write a complete dataset into a unique sibling directory named
`prefix.jwas-…`. A single rename publishes `prefix.meta`, the manifest
pointing to that directory. The manifest records absolute paths, so keep the
files at their original locations. The directory contains the following files.

- `packed.jgb2` holds four two-bit genotype calls per byte in marker order.
- `packed.obsid.txt` and `packed.markerid.txt` identify rows and retained markers.
- `packed.selected.i32` maps retained markers to input columns.
- `packed.mean.f32`, `packed.xpRinvx.f32` and `packed.afreq.f32` store marker
  means, squared column norms for unit weights, and allele frequencies.
- `packed.meta` is a copy of the published manifest.

JWAS checks SHA-256 digests of the manifest, payload and sidecars when loading
a new dataset. This adds one sequential read of the payload with up to 1 MiB
of scratch space. Legacy datasets are readable with their original size and
dimension checks. Repack them to gain checksum protection.

Allow space for both generations during replacement. After publication JWAS
retires the previous managed generation. Files from the older flat layout
remain on disk. If a conversion process is killed, an unpublished directory
or a `prefix.meta.lock` directory may remain. Before removing a stale lock,
verify that no writer is active. Keep the directory named by `prefix.meta`.

Conversion notes:

- `conversion_mode=:lowmem` keeps conversion out-of-core (default).
- `conversion_mode=:dense` uses an in-memory dense conversion path (faster for small files, not RAM-safe for large files).
- `conversion_mode=:auto` chooses `:dense` when estimated dense bytes (`N*P*4`) fit under `auto_dense_max_bytes`; otherwise uses `:lowmem`.
- In low-memory mode, conversion performs a staged write path with temporary row-major spool + transpose.
- Temporary disk can approach one extra packed payload in low-memory mode; for very large `N, P`, place `tmpdir` on a high-capacity filesystem.

For a CSV of hard calls that has already passed QC, use `quality_control=false`
with `conversion_mode=:lowmem`. The converter counts rows for the disk check,
then packs the calls and computes marker means and sums of squares in a single
parse. All SNPs stay in their original order. Keep `center=true` if the input
contains raw 0/1/2 calls and the analysis calls for centered genotypes.

For 50,000 individuals and 1 million SNPs, the `.jgb2` payload is **12.5 GB**
and the temporary spool is another **12.5 GB**. Allow space for both, the
metadata sidecars, and the original CSV if it is on the same filesystem.

### How to use `conversion_mode`

Use one of these patterns:

```julia
# 1) Large files (safest): always low-memory conversion
prefix = prepare_streaming_genotypes("genotypes.csv";
                                     conversion_mode=:lowmem,
                                     tmpdir="/scratch/jwas_tmp")

# 2) Small files (fast path): force dense in-memory conversion
prefix = prepare_streaming_genotypes("genotypes.csv";
                                     conversion_mode=:dense)

# 3) Hybrid default: auto-select dense for small jobs, lowmem otherwise
prefix = prepare_streaming_genotypes("genotypes.csv";
                                     conversion_mode=:auto,
                                     auto_dense_max_bytes=2^30) # 1 GiB threshold
```

Practical rule: start with `conversion_mode=:auto`; use `:lowmem` explicitly for very large jobs or constrained RAM environments.

### `get_genotypes(...; storage=:stream)`

Load packed genotype backend without materializing dense `N x P` genotype matrix.

```julia
geno = get_genotypes(
    prefix,            # prefix or .meta/.jgb2 path
    1.0;
    method = "BayesC",
    estimatePi = true,
    storage = :stream,
)
```

Dense behavior is unchanged:

```julia
geno = get_genotypes("genotypes.csv", 1.0; method="BayesC")  # storage=:dense default
```

## End-to-End Example

```julia
using JWAS, CSV, DataFrames

phenotypes = CSV.read("phenotypes.csv", DataFrame)

# one-time conversion
prefix = prepare_streaming_genotypes("genotypes.csv";
                                     separator=',',
                                     header=true,
                                     quality_control=true,
                                     center=true)

# streaming load
global geno = get_genotypes(prefix, 1.0;
                            method="BayesC",
                            estimatePi=true,
                            storage=:stream)

model = build_model("trait1 = intercept + geno", 1.0)

out = runMCMC(model, phenotypes;
              chain_length=500,
              burnin=100,
              output_samples_frequency=50,
              output_folder="results_stream",
              outputEBV=false,
              output_heritability=false,
              seed=314,
              memory_guard=:off)
```

## Ordinary packed CPU sweeps

With `storage=:stream`, `packed_compute=:cpu` and `fast_blocks=false`, JWAS
reads up to 32 adjacent SNPs together and decodes them into a reusable
Float32 matrix. The same decoder serves single-trait BayesA, BayesB, BayesC,
BayesR, BayesL and RR-BLUP, and multi-trait BayesC. On Julia 1.10 and later
with multiple Julia threads, independent columns can decode in parallel.

The sampler visits each marker once in file order. It updates the residual
before sampling the next marker. Multi-trait BayesC reuses the same
column across traits. Ordinary CPU sweeps need no Gram cache. The
`packed_block_size` option applies only to ordinary Metal sweeps.

At 50,000 individuals, a full group uses 400,000 bytes for packed calls and
6,400,000 bytes for decoded calls, independent of the total number of markers.
The marker memory guard includes both buffers. Each sweep still processes
the entire packed payload.

## Metal compute for packed genotypes

With Metal.jl 1.13 installed on an Apple silicon Mac, load `Metal` to make the
optional packed GPU backend available. Use a model with `storage=:stream` and
the settings described above.

```julia
using JWAS, Metal

# Use the packed model and aligned phenotypes from the previous example.
out = runMCMC(model, phenotypes;
              packed_compute=:metal, packed_block_size=256,
              chain_length=500, burnin=100, output_samples_frequency=50,
              output_folder="results_metal", outputEBV=false,
              output_heritability=false, output_marker_effect_samples=false,
              seed=314)
```

Metal projects and updates the residual one SNP block at a time. JWAS visits
each SNP once per sweep and draws marker effects in order on the CPU. Within-block
Gram matrices are computed during setup. Only the entries connecting a SNP to
later SNPs in its block go in the cache. At 50,000 individuals and one million
SNPs, a 256-SNP block uses about 51 MB of decoded tile space and the Gram cache
uses about 510 MB of host RAM. Float32 reductions can
change seeded draws through rounding. Compare posterior summaries and time per
full sweep for your workload.

Multi-trait BayesC shares the same packed file, decoded tile, and cross-products
across traits. Metal computes the trait-specific residual projections and
updates on the GPU. JWAS draws the joint marker effects on the CPU. Extra
residual, projection, and effect buffers grow with the number of traits.

The marker memory guard includes the packed workspace, per-trait marker
state and residual vectors, and the retained annotation model. It runs after
loading the packed metadata and setting up the model. Model equations,
working allocations, and output add to the process footprint. The number
of joint inclusion states can grow exponentially with the number of traits.

## Fast blocks with a reusable Gram cache

Use a fresh packed model for each fit and set `fast_blocks=true` to use
the dense fast-block schedule. A numeric width or explicit vector of block
starts works as it does for dense genotypes.

```julia
using JWAS

out = runMCMC(model, phenotypes;
              packed_compute=:cpu, fast_blocks=true,
              packed_gram_cache="genotypes.fast-blocks.gram",
              chain_length=100_000, output_samples_frequency=1,
              output_folder="results_packed_fast_blocks",
              output_marker_effect_samples=false, seed=314)
```

The CPU backend reads one packed block and decodes it to a reusable Float32
tile. On Julia 1.10 and later it can decode independent columns on multiple
Julia threads. BLAS computes the Gram products and residual projections.
To use the GPU backend on Apple silicon, load `Metal` and select
`packed_compute=:metal`. Metal decodes the tile, projects the residual, and
applies the final residual update on the GPU. Both backends draw marker
effects in order on the CPU and use the within-block Gram matrix in RAM.

`fast_blocks=true` picks a width from the individual count. For this or a
numeric width, JWAS divides `chain_length` by the width and rounds down to
get the number of outer passes. With explicit block starts, `chain_length`
gives the number of outer passes directly. Burn-in and sample frequency
count outer passes. Set the sample frequency to at most the number of
passes after burn-in to save a posterior draw. BayesR makes one within-block
sweep per outer pass during burn-in, then repeats each block according to its
width. BayesA, BayesB, BayesC, BayesL, and RR-BLUP repeat according to block
width throughout.

`packed_gram_cache` saves the Float32 cross-products on the first fit and
loads them on later fits with the same packed file, centering data, marker
norms and block boundaries. JWAS checks each diagonal against the stored
squared column norm. Older Gram caches lack the norm digest. Choose a fresh
`packed_gram_cache` path for a one-time rebuild in format 4.
CPU and Metal can share the same file across methods, fits, seeds,
and phenotypes with aligned IDs. Independent Float32 calculations can differ
through rounding. An incompatible or damaged cache raises an error and remains
available on disk. The default `nothing` builds the cache in memory for the
fit. At one million SNPs and 1,000-SNP blocks, the cache occupies about 4 GB
in memory and on disk. The packed genotype file is separate.

## Benchmark Snapshot

All numbers below were measured on:

- Julia `1.11.7`
- Apple M1 (8 CPU threads available)
- macOS arm64

### 1) Correctness: `simulated_omics` dense vs stream

Dataset:

- `/src/4.Datasets/data/simulated_omics`
- 3534 individuals
- 1000 SNPs (927 markers after QC)

Same seed/settings, single-trait BayesC:

| Metric | Value |
| --- | ---: |
| Marker effects correlation | `0.999999999978` |
| Marker max abs diff | `1.10e-6` |
| Marker mean abs diff | `1.65e-7` |
| Residual variance abs diff | `4.29e-7` |

Interpretation:

- Streaming and dense are numerically equivalent up to floating-point noise.

### 2) Large synthetic benchmark (`N=10,000`, `P=5,000`)

Synthetic CSV genotype file size: `~100 MB`.

`runMCMC` benchmark (`chain_length=25`, `burnin=5`):

| Mode | Real Time | Max RSS | Peak footprint |
| --- | ---: | ---: | ---: |
| Dense (load + run) | `24.19s` | `1.396 GB` | `1.352 GB` |
| Stream run (after prepare) | `20.70s` | `0.931 GB` | `0.727 GB` |
| Stream prepare (one-time) | `11.99s` | `1.367 GB` | `1.144 GB` |

Interpretation:

- Streaming reduced run-time memory significantly in this benchmark.
- Conversion has one-time cost and memory use.
- Absolute times are hardware- and IO-dependent.

### 2b) Conversion-phase benchmark (`N=10,000`, `P=5,000`)

Measured with `/usr/bin/time -l`:

| Step | Real Time | Max RSS |
| --- | ---: | ---: |
| `prepare_streaming_genotypes` | `~11.8s` | `~1.14 GB` |

Backend sizes:

| Artifact | Size |
| --- | ---: |
| packed payload (`.jgb2`) | `~12.5 MB` |
| temporary row-major spool (during conversion) | `~12.5 MB` |

Interpretation:

- Converter RAM stays bounded for this size and no dense matrix is materialized.
- Conversion needs temporary disk in addition to final payload.

### 3) Target-scale feasibility estimator (`N=500,000`, `P=2,000,000`)

Using `estimate_marker_memory(...)`:

| Path | Estimated marker-path memory |
| --- | ---: |
| Dense (`storage=:dense`, Float32) | `3.64 TiB` |
| Stream (`storage=:stream`, Float32) | `17.29 MiB` |

Interpretation:

- Dense original BayesC is generally infeasible at this scale on normal nodes.
- Streaming is designed to keep marker working memory near `O(N+P)`.

## Notes

- The streaming samplers require unit residual weights.
- For algorithmic memory/speed derivations, see
  [Handling Large Genotype Data Without Loading the Full Matrix into Memory](large_genotype_data_streaming.md).
