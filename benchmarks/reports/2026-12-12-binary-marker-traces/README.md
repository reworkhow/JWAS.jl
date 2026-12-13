# Lossless binary marker effects in JWAS

Measured on an Apple M2 Ultra with 64 GiB of unified memory, Julia 1.12.3,
one Julia computation thread and one BLAS thread. Each cell is the median
of three paired runs using seeds 1201, 1202 and 1203. Timings are wall
seconds after a warm-up. File sizes are decimal MB and include the marker
IDs and all trace metadata for one trait. Other MCMC outputs are excluded.

## End-to-end BayesC fits

| Individuals × SNPs | Iterations / burn-in / draws | Format | Trace MB | runMCMC (s) | GWAS(file) (s) |
|---|---|---|---:|---:|---:|
| 1,024 × 50,000 | 250 / 50 / 200 | Text | 44.420 | 2.693 | 1.03882 |
| 1,024 × 50,000 | 250 / 50 / 200 | Binary | 3.622 | 2.232 | 0.01077 |
| 128 × 8,192 | 75 / 15 / 60 | Text | 2.215 | 0.0680 | 0.05139 |
| 128 × 8,192 | 75 / 15 / 60 | Binary | 0.225 | 0.0489 | 0.00138 |

The larger fit used **91.8% less marker-trace disk space** and **17.1% less
time in runMCMC**. Model-frequency GWAS was about 96× as fast, with
binary measurements ranging from 8.5 to 16.4 ms. These are separate
measurements. The GWAS column covers the public one-file model-frequency
calculation. Window-based GWAS also multiplies genotypes by effects and was
tested separately for correctness.

Both fits used single-trait BayesC, a fixed prior exclusion probability
of 0.95, fixed variances, dense Float32 genotypes, ordinary sweeps and
one saved draw per post-burn-in pass. The fit column includes all output
inside `runMCMC`. Data simulation, `get_genotypes` and `build_model` were
outside the timer. The order of text and binary alternated by seed.

## One million SNPs, simulated marker draws

| Draws | Nonzero | Binary encoding | Text MB | Binary MB | Write s, text / binary | Read s, text / binary |
|---:|---:|---|---:|---:|---:|---:|
| 400 | 1% | Indices | 1,646.77 | 45.01 | 21.404 / 0.240 | 7.658 / 0.250 |
| 8 | 1% | Indices | 42.74 | 13.64 | 0.463 / 0.028 | 0.189 / 0.031 |
| 8 | 5% | Bitmap | 45.68 | 15.60 | 0.445 / 0.030 | 0.212 / 0.034 |
| 8 | 10% | Bitmap | 49.35 | 17.20 | 0.469 / 0.034 | 0.232 / 0.036 |
| 8 | 100% | Dense | 115.54 | 45.00 | 0.670 / 0.048 | 0.462 / 0.037 |

The long trace used **97.27% less disk space**. The measured write and
read speedups were **89.3× and 30.6×**. At 1% nonzero, a million-SNP
Float32 draw occupies 80,020 bytes including its record header and checksum.
The one-time 13,000,069-byte header accounts for most of the eight-draw
binary file. A single trace at this marker count depends on the number of
retained draws, effect precision, names and sparsity. The number of
individuals affects the cost of fitting the model.

These are file benchmarks using independent simulated effects. No million-SNP
genotype matrix was created. They measure the JWAS trace writer
(`output_marker_trace!`), including the file header, disk checks and
close. The reader uses `each_marker_draw` for binary and a simple streaming
Float32 parser specialized for the generated text with unquoted IDs and
a shortcut for `0.0`. The 400-draw run processes one row at a time. The
eight-draw run keeps the eight vectors for comparison. Generation and
keyed validation are outside the timers. Files were read after writing
with the operating system's file cache available. There was no forced
disk flush or cache eviction. The timings include CPU encoding and
decoding and should not be interpreted as sustained device throughput
or whole-chain speedups. Other tests could run concurrently.

## Equality checks

Each paired fit used identical data and seeds. Key normalization removed
quoting, converted numeric labels to integer indices and expanded the
generated `rsNNNNNNN` names to those same indices. Both sides must
independently contain each key in `1:p` exactly once. The scripts construct
one-to-one joins by index, check both lengths and coverage, then compare
every estimate, SD, model frequency and one-file GWAS probability for
exact equality. Exporting the binary samples recreated the original text
trace byte for byte. The 400-draw benchmark compared all 1.2 billion
binary values across the three seeds to the original Float32 draws. There
were zero mismatches. The sample CSVs retain explicit marker keys and
paired values.

The unit tests cover fixed and sliding windows, per-draw variance
proportions, local breeding values and two-trait correlations. The text and
binary results agree exactly. The implementation also fixes an older sliding-window
indexing error at chromosome boundaries. See the
[implementation notes](../../../docs/plans/2026-12-12-binary-marker-traces-implementation.md).

## Reproduction

Use a Julia environment resolved for the running Julia version with this
checkout of JWAS and the project dependencies. From the repository root
run the following commands.

```sh
dir=benchmarks/reports/2026-12-12-binary-marker-traces
julia --project=. --startup-file=no --threads=1 "$dir/reproduce.jl"
julia --project=. --startup-file=no --threads=1 "$dir/larger_fit.jl"
julia --project=. --startup-file=no --threads=1 "$dir/long_trace.jl"
```

Each script accepts a destination directory as an optional last argument.
By default it saves the CSVs here. `measurements.csv` covers the smaller
fits and the eight-draw traces, `fit_measurements.csv` the larger fits
and `long_measurements.csv` the 400-draw traces. For fit rows, `pct` is
the prior inclusion percentage, `elapsed_write` is the whole fit and
`elapsed_read` is `GWAS(file)`. For trace rows, those columns are the
nonzero percentage and write and read times. Temporary files are removed
between runs. The long run checks for 16 GiB of free space before starting
and writes one trace at a time. Its largest individual file was 1.65 GB.
