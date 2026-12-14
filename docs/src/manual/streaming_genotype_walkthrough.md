# Streaming Genotype Workflow: A Conceptual Walkthrough

This page walks through the streaming genotype backend from start to finish, without code execution.
For API details and constraints, see [Streaming Genotype Backend](streaming_genotype_backend.md)
and [Handling Large Genotype Data](large_genotype_data_streaming.md).

## 1. The Problem

At very large scale (e.g., N=500,000 individuals × P=2,000,000 markers), a dense genotype matrix
in memory requires terabytes of RAM (~4 TB for Float32). The streaming backend avoids ever materializing
that matrix by keeping genotypes on disk in a compact format and decoding a
small group of adjacent markers at a time.

## 2. Input: Text Genotype File

You start with a text genotype file (e.g., CSV):

- **First column**: individual IDs
- **Remaining columns**: marker genotypes (0, 1, 2)
- **Missing values**: coded as 9.0 (or your chosen value)

Example format:

```
ID,m1,m2,m3,...,m100
ind_001,0,1,2,...,1
ind_002,1,9,0,...,2   ← 9 = missing
...
```

Both conversion modes accept CSV quoting. For example, `"cow,2"` is one ID
and `"rs""7"` names the marker `rs"7`. Keep each record on one line. To
preserve leading zeros such as `001`, also read the phenotype ID column as
a string. If an older conversion kept extra quotation marks in the IDs,
convert the original CSV again to rebuild the packed files.

## 3. One-Time Conversion: `prepare_streaming_genotypes`

This step reads the text file and writes a packed backend. It runs once, before any MCMC.

**What it does:**

1. **Choose conversion path** via `conversion_mode`:
   - `:lowmem` (default): out-of-core conversion
   - `:dense`: in-memory conversion for smaller files
   - `:auto`: chooses dense when estimated `N*P*4 <= auto_dense_max_bytes`, else lowmem
2. **Scan/process** genotypes and compute marker statistics.
3. **Quality control**: replace missing with column means; drop fixed loci and markers below the MAF threshold.
4. **Center** each marker column (optional).
5. **Precompute** per-marker x′x for unit-weight analyses.
6. **Pack output**:
   - in low-memory mode: write temporary row-major spool, then transpose to marker-major
   - in dense mode: pack directly from in-memory matrix

For large data, prefer `:lowmem`/`:auto` with appropriate `tmpdir`.

For 0/1/2 hard calls that have already passed QC, set
`conversion_mode=:lowmem, quality_control=false`. JWAS keeps every SNP and
computes the statistics it needs for centering while it packs the calls.

Both conversion modes write the data and metadata together in a new directory.
The last step publishes `prefix.meta` in one atomic rename. Use the returned
`prefix` to open the current dataset. Its directory contains the packed calls
(`packed.jgb2`), individual and marker IDs, selected columns, precomputed
statistics and a copy of the manifest.

After QC, markers are stored in column order. For 50 individuals, each marker occupies 13 bytes
(two bits per individual, rounded up to a whole byte).

## 4. Loading: `get_genotypes(prefix; storage=:stream)`

Instead of loading a dense N×P matrix, this step:

1. **Reads** `prefix.meta` and checks the dimensions and file sizes.
2. **Verifies** the SHA-256 checksums for new datasets and keeps the validated `.jgb2` file open.
3. **Loads** metadata into memory: means, xpRinvx, allele frequencies, IDs.
4. **Creates** a `Genotypes` struct with:
   - `genotypes` = empty matrix (no dense X)
   - `stream_backend` = handle to the packed file and metadata
   - `storage_mode` = `:stream`

## 5. Ordinary CPU sweeps

Each sweep starts at the beginning of the packed file. JWAS reads up to
32 consecutive markers in one call and reuses two buffers across sweeps.

1. **Decode the group.** Each marker becomes one Float32 column. Missing
   calls receive the marker mean. If `center=true`, subtract the mean.
   On Julia 1.10 or later, multiple Julia threads can decode columns in parallel.
2. **Sample in marker order.** For each column `x`, compute `dot(x, yCorr)`
   and use the stored `xpRinvx[j]` for the marker sum of squares. Draw the
   marker effect and any inclusion indicator or BayesR class. Update
   `yCorr` by adding `(old_α - new_α) * x` before the next marker.
   In multi-trait BayesC, each trait has its own residual and shares the same
   decoded column.
3. **Reuse the buffers** for the next group. The final group may be shorter.

Every SNP receives one visit per sweep. Ordinary CPU sweeps require no
within-block cross-products.

## 6. Initial yCorr

The full computation `yCorr = y - X*sol - X*α` is done **once, before the MCMC loop** (using starting values for sol and α). After that, yCorr is maintained by incremental updates: each iteration adds/subtracts X*sol for fixed-effect updates, and each marker update applies `yCorr += (old_α - new_α) * x_j` in place.

Code: `src/1.JWAS/src/MCMC/MCMC_BayesianAlphabet.jl`, lines 108–124 (inside `MCMC_BayesianAlphabet`, before the iteration loop).

**Dense:** `yCorr = y - X*sol - X*α` (matrix multiply).

**Streaming:** `streaming_mul_alpha!` replaces `X*α`:
- Loop over markers j.
- For each j with α[j] ≠ 0: decode marker j into a buffer, add `α[j] * buffer` into the output vector.
- No dense X is ever formed.

## 7. Supported Scope

- Single-trait BayesA, BayesB, BayesC, BayesR, BayesL and RR-BLUP
- Multi-trait BayesC with a joint marker covariance (`constraint=false`)
- Ordinary sweeps on CPU or Metal
- Sequential fast blocks on CPU or Metal, with optional saved Gram matrices. See [Fast blocks with a reusable Gram cache](streaming_genotype_backend.md#Fast-blocks-with-a-reusable-Gram-cache).
- Unit residual weights only
- Float32 only (`double_precision=false`)
- Complete genomic data only (no single-step)
- Phenotype IDs must match genotype IDs exactly and in the same order (no alignment)
- `outputEBV` and `output_heritability` are disabled

## 8. End-to-End Flow

```
Text CSV → prepare_streaming_genotypes() → .jgb2 + metadata
                    ↓
        get_genotypes(prefix; storage=:stream)
                    ↓
        Genotypes struct (no dense X)
                    ↓
        runMCMC()
                    ↓
Per ordinary CPU sweep:
  Read and decode up to 32 SNPs together
    For each SNP in order, sample effects and update residuals
  Repeat until every SNP has been visited
```

## 9. Memory Comparison

For an ordinary Float32 CPU sweep, let `W = min(32, P)`. The following
table covers genotype storage and decoding in RAM. Model state, residuals,
IDs, output and other allocations also contribute to peak memory.

| Component        | Dense (N×P) | Streaming |
|-----------------|-------------|-----------|
| Genotype matrix  | N×P×4 bytes | 0         |
| Packed group | 0 | W × ceil(N/4) bytes |
| Decoded group | 0 | W × N × 4 bytes |
| xpRinvx         | P×4 bytes  | P×4 bytes |
| **Scaling**       | O(N × P)     | O(N + P) |

With 50,000 individuals and one million markers, the two group buffers
occupy 6.8 MB in total. An ordinary sweep makes 31,250 group reads.
