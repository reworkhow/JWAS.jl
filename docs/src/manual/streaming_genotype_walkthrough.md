# How JWAS reads packed genotypes

The same packed file can supply a CPU or an Apple GPU fit. This example
follows four individuals through conversion, loading and one ordinary
marker sweep. For a complete analysis, see
[Genotype storage and computation](genotype_storage.md).

## One byte per four calls

Suppose `genotypes.csv` contains three SNPs. The code `9` denotes a
missing call.

```text
ID,m1,m2,m3
A,0,1,2
B,1,0,0
C,2,2,1
D,9,1,1
```

```julia
using JWAS
prepare_packed_genotypes("genotypes.csv"; output_prefix="panel")
```

JWAS computes statistics and applies marker QC. For each retained
marker it writes calls in individual order. Each byte holds four calls,
starting at the least significant pair of bits.

| Individual | Call for m1 | Stored code | Decoded call | Centered call |
| --- | ---: | --- | ---: | ---: |
| A | 0 | `00` | 0 | −1 |
| B | 1 | `01` | 1 | 0 |
| C | 2 | `10` | 2 | 1 |
| D | 9 (missing) | `11` | 1 | 0 |

The three observed calls for m1 have a mean of 1. JWAS saves the mean
separately and keeps the missing code in the packed file. When decoding
it fills in the mean and, with the default `center=true`, subtracts the
mean from every call. A centered missing call is therefore zero.

Each marker starts at a byte boundary. For 50 individuals each marker
would occupy 13 bytes, with two unused slots in the last byte.

## Opening a panel

```julia
geno = get_genotypes("panel", 1.0; method="BayesC", storage=:packed)
```

JWAS reads `panel.meta`, checks the files and keeps the validated
`.jgb2` file open. The IDs, marker means, allele frequencies, sums of
squares and original marker indices stay in memory. The file check reads
all calls sequentially using a small buffer. The full genotype matrix
never needs to be expanded in RAM during a packed fit.

You can inspect the opened panel in Julia.

```julia
geno.nObs, geno.nMarkers                 # (4, 3)
geno.stream_backend.data_path            # location of packed.jgb2
filesize(geno.stream_backend.data_path)  # 3 bytes of calls, excluding metadata
size(geno.genotypes)                     # (4, 0), no dense columns
close(geno)                              # Done inspecting the file
```

The internal field `geno.storage_mode` still reads `:stream` for both
spellings of packed storage. It gives no information about how much of
the file the operating system currently caches.

## Starting the sampler

JWAS forms the initial residual by removing the fitted contributions
of the model terms from the phenotype. For any nonzero starting marker
effects, it decodes the corresponding columns one at a time and accumulates
their contributions. During sampling it updates the residual incrementally.

## Ordinary packed CPU sweeps

Each sweep starts at the beginning of the file. JWAS reads up to 32
adjacent SNPs at a time into a reusable buffer and decodes them into
Float32 columns. With Julia 1.10 or later, multiple Julia threads can
decode different columns in parallel.

The sampler then visits each marker once, in file order. For each
column `x`, it computes `dot(x, yCorr)` and uses the stored sum of
squares. After drawing the marker effect it adds
`(old_α - new_α) * x` to the residual `yCorr` before the next marker.
Multi-trait BayesC shares the decoded column across traits, each with
its own residual. After the group is complete, the next read reuses
the same buffers.

## Metal compute for packed genotypes

With `compute=:metal` the GPU decodes a group of markers and calculates
each marker's dot product with the current residual. The CPU draws effects
in order, using precomputed cross-products to correct later dot products
after each draw. The GPU then applies the group's combined change to the
residual. Multi-trait BayesC shares the decoded data and cross-products
across traits. Float32 rounding can cause CPU and GPU chains to differ
even with the same seed.

The OS may serve either device's reads from its file cache. See
[Memory and I/O for large genotype panels](large_genotype_data_streaming.md)
for the difference between file size, working memory and physical disk reads.
See the [packed genotype reference](streaming_genotype_backend.md) for
supported models and file options.
