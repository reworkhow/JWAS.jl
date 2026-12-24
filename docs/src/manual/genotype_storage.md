# Genotype storage and computation

Choose how JWAS stores the calls in `get_genotypes` and which device runs
the genotype calculations in `runMCMC`. Dense CPU is the default.

| Workflow | `get_genotypes` | `runMCMC` | When to use it |
| --- | --- | --- | --- |
| Dense CPU | `storage=:dense` | `compute=:cpu` | The matrix fits in memory, or you need dosages or built-in breeding values |
| Packed CPU | `storage=:packed` | `compute=:cpu` | The dense matrix is too large and you have 0/1/2 calls |
| Packed GPU | `storage=:packed` | `compute=:metal` | You want to try Apple GPU acceleration on the same packed file |

**Check before packing.** Use one genotype term with hard calls (0, 1, 2
or a missing code), Float32 precision and unit residual weights. After
filtering, phenotype IDs must match the genotype IDs in the same order,
with one record per individual. JWAS disables built-in EBV and heritability
output for packed fits. Check the [supported models and outputs](streaming_genotype_backend.md#Supported-Scope)
before converting a large panel.

## Try the three workflows

These examples use the same 400 individuals and 964 markers included with
JWAS. Start in a writable directory. The short default chain demonstrates
the interface. Choose a chain length and burn-in for your own analysis.

```julia
using JWAS, JWAS.Datasets, CSV, DataFrames

calls = dataset("genotypes.csv"; dataset_name="simulated_annotations")
traits = dataset("phenotypes.csv"; dataset_name="simulated_annotations")
phenotypes = CSV.read(traits, DataFrame; types=Dict(:ID => String))
G, R = 1.0, 1.0  # Illustrative genetic and residual variances
```

### Dense CPU

Read the original file directly. JWAS keeps the genotype matrix in RAM.

```julia
geno = get_genotypes(calls, G; method="BayesC")
model = build_model("y1 = intercept + geno", R)
out = runMCMC(model, phenotypes; output_folder="dense_cpu")
```

If you already have a dense Julia matrix, pass it directly in place of
`calls`. The default `copy_genotypes=true` preserves your original matrix.
During a fit, `shared_genotypes=:auto` lets eligible dense BayesC models
reuse rows for training and prediction. See [BayesC shared genotype memory](bayesc_shared_memory.md)
for memory costs, cross-validation and in-place import.

### Prepare once for either packed workflow

```julia
prepare_packed_genotypes(calls; output_prefix="demo_panel")
```

The first column of the input file contains individual IDs. Each remaining
column holds one SNP. For your own panel, replace `calls` with a filename
such as `"genotypes.csv"` and choose a new prefix.

Keep `demo_panel.meta` and its data directory in place. In later sessions,
load the phenotypes and set `G` and `R` as above, then open `"demo_panel"`
from the same directory. You can also give its absolute path. There is
no need to convert the CSV again or save the return value.

### Packed CPU

```julia
geno = get_genotypes("demo_panel", G; method="BayesC", storage=:packed)
model = build_model("y1 = intercept + geno", R)
out = runMCMC(model, phenotypes; output_folder="packed_cpu",
              outputEBV=false, output_heritability=false)
close(model)
close(geno)
```

### Packed GPU

On Apple silicon, install Metal.jl in your Julia environment and load it
before fitting. This experimental option uses the same files as packed CPU.
The GPU decodes calls and performs matrix calculations while the CPU draws
marker effects. Build a fresh model for each fit.

```julia
import Metal

geno = get_genotypes("demo_panel", G; method="BayesC", storage=:packed)
model = build_model("y1 = intercept + geno", R)
out = runMCMC(model, phenotypes; compute=:metal, output_folder="packed_gpu",
              outputEBV=false, output_heritability=false)
close(model)
close(geno)
```

These examples close both packed readers once the results are available.
If a follow-up analysis needs the model's genotypes, keep the model open
until you finish that analysis.

## Where do the genotypes live?

For 50,000 individuals and one million SNPs, one dense Float32 matrix
occupies **200 GB of RAM**. The same calls occupy **12.5 GB on disk** in
two-bit form. Both figures exclude metadata, workspace and results.

When you open a panel, JWAS prints `storage=:packed`. At the start of
a fit, it also reports `compute=:cpu` or `compute=:metal`. JWAS keeps
the file open, holds IDs and marker statistics in memory, and decodes
a group of SNPs at a time. The operating
system can cache part or all of the file in available RAM. Later passes
may read from that cache. If memory is needed elsewhere, the system can
release cached data and read from disk again. This works the same way on
CPU and GPU. The amount cached can change during a run.

The `conversion_mode` option controls memory use **during preparation only**.
For details, see [How JWAS reads packed genotypes](streaming_genotype_walkthrough.md)
and [Memory and I/O for large genotype panels](large_genotype_data_streaming.md).

## Existing scripts and files

| Preferred spelling | Still supported |
| --- | --- |
| `prepare_packed_genotypes(...)` | `prepare_streaming_genotypes(...)` |
| `storage=:packed` | `storage=:stream` |
| `compute=:cpu` or `compute=:metal` | `packed_compute=:cpu` or `packed_compute=:metal` |

You can switch names without repacking the files. If you supply both
device keywords, they must agree. For scripts, the preparation function
still returns the absolute prefix. Without an explicit `output_prefix`,
`"genotypes.csv"` still produces the prefix `"genotypes_stream"`.
