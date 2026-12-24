# Saving marker effects in binary

Add **`marker_trace_format=:binary`** to [`runMCMC`](@ref) to save
posterior draws of SNP effects in a lossless `.jwas` file. You can pass
the file directly to `GWAS`. Text remains the default.

For **one million SNPs and 400 saved draws** with 1% nonzero effects,
the file shrank from **1.65 GB to 45 MB**. Savings depend on how many
effects are zero in each draw.

## Save a trace

This example uses the seven-animal dataset included with JWAS. Run the
examples in order from a writable directory.

```julia
using JWAS, JWAS.Datasets, CSV, DataFrames

demo(name) = dataset(name; dataset_name="demo_7animals")
phenotypes = CSV.read(demo("phenotypes.txt"), DataFrame; missingstring="NA")
geno = get_genotypes(demo("genotypes.txt"), 1.0; method="BayesC")
model = build_model("y1 = intercept + geno", 1.0)

out = runMCMC(model, phenotypes;
    chain_length=5_000, burnin=1_000, output_samples_frequency=10,
    marker_trace_format=:binary, output_folder="binary_fit", seed=123)

folder = model.MCMCinfo.output_folder
file = joinpath(folder, "MCMC_samples_marker_effects_geno_y1.jwas")
```

JWAS writes one file per genotype term and trait. Here, `geno` and `y1`
identify the file. The first saved draw is at pass 1,010 and the last at
5,000, for 400 draws. Set `marker_trace_frequency` separately to save
effects less often while keeping the same posterior summaries. With fast
blocks, both intervals count [outer passes](workflow.md#Posterior-draws-and-marker-traces).

## Read draws or run GWAS

```julia
info = marker_trace_info(file)
info.draws, info.precision, info.iterations
subset = read_marker_effects(file; draws=1:10, markers=["m1", "m3"])
size(subset)  # (10, 2)

frequencies = GWAS(file)
windows = GWAS(model, demo("map.txt"), file; window_size="1 Mb")
```

`GWAS(file)` reports the fraction of saved draws with a nonzero effect
for each SNP. Window GWAS also needs the genotypes and a map sorted by
chromosome and position. Include every retained marker ID exactly once.
For packed genotypes, keep the model's packed genotype reader open.

For large files, process one draw at a time. This example counts nonzero
effects in each draw and then shows how to create a text copy.

```julia
active = each_marker_draw(file) do draws
    [count(!iszero, effects) for effects in draws]
end
export_marker_effects(file, joinpath(folder, "effects.csv"))
```

`read_marker_effects(file)` loads the full draws-by-markers matrix.
For 400 draws of one million `Float32` effects, that matrix alone takes
**1.6 GB of RAM**, even when the file occupies 45 MB. Both GWAS calls
stream binary draws. Window statistics require additional memory.

## How JWAS chooses the format

JWAS stores the marker IDs once and picks the smallest encoding for each
draw. It preserves the original `Float32` or `Float64` values.

| Encoding | What the file stores | When it helps |
|:---|:---|:---|
| Sparse | Marker indices and their effects | Very few nonzero effects |
| Bitmap | One bit per marker plus the stored effects | Many zero effects |
| Dense | Every effect in marker order | Nearly all effects are nonzero |

The [disk check](workflow.md#Disk-checks) budgets for dense draws. An
estimate of 1 GiB or more produces a warning without prompting. Exceeding
80% of available disk space stops the fit by default. Separate variance
and inclusion-probability samples remain in text format.

## Benchmarks

Medians of three paired runs on an Apple M2 Ultra with 64 GiB RAM,
Julia 1.12.3, one Julia computation thread and one BLAS thread. File sizes
include the marker IDs and metadata for one trait. MB and GB are decimal.

### BayesC analysis with 1,024 individuals and 50,000 SNPs

The fit used dense `Float32` genotypes, ordinary sweeps, a fixed exclusion
probability of 0.95 and 250 iterations with 50 burn-in and 200 saved draws.

| Measurement | Text | Binary | Change |
|:---|---:|---:|---:|
| Marker-effect file | 44.42 MB | 3.62 MB | 91.8% smaller |
| Complete `runMCMC` call | 2.693 s | 2.232 s | 17.1% less time |
| `GWAS(file)` model frequencies | 1.039 s | 0.0108 s | 96× faster |

Marker estimates, posterior SDs and model frequencies matched exactly.
Separate tests found identical window statistics for both formats.
The GWAS timing covers model frequencies only.

### File operations with one million SNPs

These timings cover 400 simulated `Float32` draws with 1% nonzero effects.
They measure writing and reading saved effects independently of model
fitting. Reads used the operating system's file cache.

| Measurement | Text | Binary | Change |
|:---|---:|---:|---:|
| Marker-effect file | 1,646.77 MB | 45.01 MB | 97.3% smaller |
| Write all draws | 21.404 s | 0.240 s | 89.3× faster |
| Read all draws | 7.658 s | 0.250 s | 30.6× faster |

All 1.2 billion binary values across three runs matched the original draws
exactly. See the [benchmark report and scripts](https://github.com/reworkhow/JWAS.jl/tree/v3.3.0/benchmarks/reports/2026-12-12-binary-marker-traces)
for additional sample sizes, sparsity levels and reproduction instructions.
