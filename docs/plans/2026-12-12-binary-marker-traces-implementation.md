# Binary marker trace implementation

## Saving and reading draws

`runMCMC(...; marker_trace_format=:binary)` creates one `.jwas` file
per genotype term and trait, or per random-regression coefficient.
The default `:text` keeps existing scripts compatible. File selection
does not change scheduling, the random number generator, marker sampling
or posterior summaries. The MCMC metadata records the chosen format and
a conservative upper bound on file size. That bound includes the full
dense payload, header and checksums. The noninteractive 1 GiB warning
and default 80% available-space hard limit remain in effect. Per-marker
variance and inclusion-probability samples are separate text outputs.

The version 1 header stores the signature `JWASMRK\0`, header length,
version, byte order, precision, marker and draw counts, burn-in, sampling
interval, term, trait, marker IDs and a CRC32c. Strings are length-prefixed
UTF-8. The reader rejects an unsupported version or byte order.

For `p` markers, `k` stored effects and an original width of `w` bytes,
each draw uses 20 fixed bytes for its iteration, encoding, stored count
and CRC32c. The writer chooses the smallest payload each time.

| Code | Payload | Bytes |
|---:|---|---:|
| 0 | All effects in marker order | `p*w` |
| 1 | Increasing UInt32 indices followed by the effects | `k*(4+w)` |
| 2 | One bit per column followed by the effects in marker order | `ceil(p/8) + k*w` |

Only positive zeros may be omitted. Negative zeros, subnormal values and
all nonzero effects retain their original precision. Bitmap positions
start with the least significant bit of the first byte. Marker indices
start at one. One reusable buffer holds a record for writing.

`marker_trace_info` reads the header. `each_marker_draw` yields independent
vectors and checks each record. Its do-block form closes the stream even
on an early return. `read_marker_effects` reads a matrix or selected rows
and columns, preserving the requested order and repetitions. Subset reads
scan the stream through the final requested draw. `export_marker_effects`
writes the historical comma-separated text to a new file and publishes
it only after validation. Full matrix reads and SEM post-processing can
use substantially more RAM than a compressed file.

## GWAS compatibility

`GWAS(file)` accumulates per-marker inclusion counts. Window GWAS reads
binary draws sequentially or in pairs and checks the sampling iterations
when both inputs are binary. Text files contain no iteration metadata, so
pairing with a text file can only check counts. Window statistics and
optional local breeding values still require separate result arrays. The
packed path decodes marker vectors without constructing a dense genotype
matrix. Window arithmetic uses the exact Float64 numbers produced by
parsing JWAS text, including for Float32 draws. Direct binary reads return
the original Float32 or Float64 values.

A map can contain extra SNPs removed by quality control. It must cover
each retained marker once. Genotype and trace columns are aligned by ID.
A raw genotype matrix has no IDs, so its columns must be in the first
trace's marker order.

### Change from v3.2.1

In a two-chromosome test with 57 and 50 SNPs at 107,021 bp intervals and
a 1 Mb sliding window, v3.2.1 advanced the column index by 48 windows
on chromosome 1. Its first window on chromosome 2 consequently used SNPs
49–58. Direct calculation over SNPs 58–67 agreed exactly with both new
readers for 40 draws at each of two seeds and both precisions. The original
nonoverlapping results and chromosome 1 sliding results matched on this
fixture. The new walk resets at every chromosome, keeps co-located SNPs
together and includes a terminal SNP exactly on the next window boundary.
The regression fixture isolates a nonzero effect on the final chromosome.

## Verification

- All 4,515 default checks passed, including the 445 focused checks below.
  The optional simulated-omics integration suite was disabled. The manual
  built locally with Documenter.
- The 445 focused tests cover encoding choices, checksums, partial files,
  selections, export, seeded two-trait BayesC fits, direct and derived SEM
  summaries and random-regression coefficients. Dense and packed CPU runs
  exercise ordinary and fast-block sampling. Paired fits compare marker
  summaries by ID and require identical text exports, window statistics,
  local breeding values and genetic correlations.
- The optional Metal test uses two seeds, ordinary and fast-block sampling
  and six single-trait priors. All 72 checks passed on an Apple M2 Ultra.
- See the [measurements and reproduction scripts](../../benchmarks/reports/2026-12-12-binary-marker-traces/README.md)
  for the million-SNP file tests and actual BayesC fits.

The checkout pins a Julia 1.11.7 manifest. On this Julia 1.12.3 machine,
automatic precompilation of the pinned HTTP dependency failed on its old
MbedTLS_jll version. The focused tests passed against the checked-in
environment with `JULIA_PKG_PRECOMPILE_AUTO=0`. The full suite and CPU
benchmarks used the same source and Project.toml with a separate Julia
1.12.3 manifest. No global Julia dependencies were changed.
