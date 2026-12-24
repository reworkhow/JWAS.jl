# Packed genotype reference

For the three standard workflows, see [Genotype storage and computation](genotype_storage.md).
This reference describes the input, conversion settings and files shared by
packed CPU and Apple GPU analyses.

## Supported Scope

| Requirement | Packed genotypes |
| --- | --- |
| Genotypes | Hard calls 0, 1, 2 and a numeric missing code (default 9) |
| Single trait | BayesA, BayesB, BayesC, BayesR, BayesL and RR-BLUP |
| Multiple traits | BayesC with `constraint=false` |
| Marker annotations | Single-trait BayesC and BayesR, or two-trait BayesC |
| Observations | One genotype term and one record per individual. Phenotype IDs after filtering must match genotype IDs exactly, including order. |
| Precision and weights | `double_precision=false` and unit residual weights |
| Device | CPU by default, or experimental Metal on Apple silicon |
| Outputs | JWAS disables `outputEBV` and `output_heritability` for packed fits. |

Use dense storage for continuous dosages, GBLUP, single-step analysis,
random regression, multi-trait BayesR or built-in EBV and heritability output.
In BayesA and BayesB, each saved draw writes one variance per SNP.
`output_marker_effect_samples=false` suppresses the marker-effect trace only.

## Public API

### Prepare the files once

The first column of the input file holds individual IDs. Each remaining
column holds the raw calls for one marker. Keep each record on a single
line. CSV quoting works for IDs and marker names. If IDs have leading
zeros, read them as strings in the phenotype file too.

```julia
using JWAS

prepare_packed_genotypes("genotypes.csv"; output_prefix="cattle")
```

The command creates `cattle.meta` and a directory containing the packed
data. Use the prefix `"cattle"` from the same working directory in later
sessions, or supply its absolute path. The function also returns the
absolute prefix for use in scripts. Omitting `output_prefix` keeps the
historical default, `"genotypes_stream"` for this file.

| Conversion option | Default | Effect |
| --- | --- | --- |
| `separator`, `header` | `','`, `true` | Set the field delimiter and whether the first row names markers. |
| `missing_value` | `9.0` | Identify missing calls. JWAS uses the marker mean when decoding them. |
| `quality_control`, `MAF` | `true`, `0.01` | Retain variable markers whose minor allele frequency exceeds the threshold. |
| `center` | `true` | Subtract each marker's mean when decoding the calls. |
| `tmpdir` | `nothing` | By default, write temporary files alongside the output. |
| `cleanup_temp` | `true` | Remove temporary conversion files after success. |
| `disk_guard_ratio` | `0.9` | Check estimated space requirements against this fraction of available disk space. |

For a panel that has already passed QC, `quality_control=false` keeps all
markers in input order. In low-memory mode JWAS counts rows to check disk
space, then computes the statistics and packs the calls in a single parse.
A marker with no observed calls has no mean and will cause an error.

### How to use `conversion_mode`

This option controls how JWAS **converts the input file**. All modes produce
the same two-bit file format. During fitting, JWAS reads groups of markers
from that file regardless of the conversion mode.

- `:lowmem` (default) writes temporary packed rows and transposes them
  into marker order. For large files, use `tmpdir` to place the temporary
  data on a drive with enough free space.
- `:dense` reads the text data into RAM before packing. Use this only for
  files that fit comfortably in memory.
- `:auto` selects `:dense` when `4 * nIndividuals * nInputMarkers` is at most
  `auto_dense_max_bytes` (default `2^30` bytes, or 1 GiB), and `:lowmem`
  otherwise. This threshold estimates one matrix. Parsing and conversion
  require additional working memory.

### Reopen the prepared panel

```julia
using JWAS

geno = get_genotypes("cattle", 1.0; method="BayesC", storage=:packed)
```

Here `1.0` is an illustrative genetic variance. Supply the prefix, its
`.meta` path or the managed `.jgb2` path with its accompanying metadata.
To change QC, marker selection or centering, prepare a new panel. Loading
uses the settings saved at conversion. For marker annotations, supply one
row per **original** marker. JWAS uses the saved column mapping to select
rows after QC.

Use `compute=:cpu` (default) or `compute=:metal` in `runMCMC`. For the
experimental GPU option, install Metal.jl 1.13 or a compatible version
on Apple silicon with Julia 1.10 or later and load it with `import Metal`.
Build a fresh model for each fit. Each model has its own file reader.
Call `close(model)` after fitting and `close(geno)` when finished with the
original genotype object.

### Existing scripts

`prepare_streaming_genotypes`, `storage=:stream` and `packed_compute`
remain supported. Previously prepared files work with either spelling.
Use one compute keyword per call. If both appear, their values must agree.

## Files and integrity checks

JWAS writes a complete dataset into a unique directory such as
`cattle.jwas-…`, then publishes `cattle.meta` with one atomic rename.
The manifest contains absolute paths. Keep the files in their original
locations.

| File inside the directory | Contents |
| --- | --- |
| `packed.jgb2` | Marker columns, four two-bit calls per byte |
| `packed.obsid.txt` and `packed.markerid.txt` | Individual IDs and retained marker IDs |
| `packed.selected.i32` | Original input column indices for the retained markers |
| `packed.mean.f32`, `packed.xpRinvx.f32` and `packed.afreq.f32` | Means, unit-weight sums of squares and allele frequencies |
| `packed.meta` | Copy of the published manifest |

Opening a current dataset verifies SHA-256 checksums on the manifest,
calls and accompanying files. This adds one sequential read of the calls
with up to 1 MiB of scratch space. Older datasets retain their original
size and dimension checks. Repack them to add checksum protection.

When replacing a panel, allow space for both versions and any temporary
files. After publishing, JWAS removes the previous managed version. Files
from the older flat layout remain on disk. An interrupted conversion can
leave an unpublished directory or a `cattle.meta.lock` directory. Before
removing a stale lock, verify that no writer is active. Keep the directory
named by `cattle.meta`.

## [Related topics](@id Fast-blocks-with-a-reusable-Gram-cache)

- [How JWAS reads packed genotypes](streaming_genotype_walkthrough.md)
- [Memory and I/O for large genotype panels](large_genotype_data_streaming.md)
- [Fast-block Gibbs sampling and reusing block cross-products](block_bayesc.md#Reusing-packed-block-cross-products)
- [Historical conversion and fit measurements](large_genotype_data_streaming.md#Benchmark-Snapshot)
- [JWAS performance guide](https://jwas-performance-guide.miniridge2.chatgpt.site/) with timings and hardware-specific memory measurements
