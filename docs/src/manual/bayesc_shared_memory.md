# BayesC shared genotype memory

JWAS makes two separate decisions about dense genotype memory. Most analyses
can use the defaults for both.

| Stage | Default | What it protects or reuses |
| --- | --- | --- |
| Import with `get_genotypes` | `copy_genotypes=true` | Keeps your raw matrix unchanged during imputation and centering |
| Fit with `runMCMC` | `shared_genotypes=:auto` | Reuses JWAS's dense BayesC matrix for training and prediction whenever possible |

These settings are independent. JWAS can preserve your input and still
share the matrix it prepared. See [Genotype storage and computation](genotype_storage.md)
for packed files, which have their own reader and row-order requirements.

## Importing a matrix

All methods, including BayesC, copy a directly supplied matrix by default.
This also protects writable memory-mapped matrices and their files. JWAS
converts supported input types such as `Int64` and `Float64` to the requested
precision, which defaults to `Float32`. You can reuse the original calls
for a second analysis. The option has no effect on text files, DataFrames
or packed files.

```julia
using JWAS, DataFrames

X = Float32[0 1 2
            1 0 2
            2 1 0
            0 2 1
            1 2 0
            2 0 1]

geno = get_genotypes(X, 0.4; method="BayesC")
@assert X[1, :] == [0, 1, 2]
```

If you can give JWAS exclusive use of the matrix and want to avoid the
initial copy, pass `copy_genotypes=false`. A previous BayesC script that
relied on in-place preprocessing needs this explicit setting. The element
type must match the requested precision. Use `Matrix{Float32}` by default
or `Matrix{Float64}` with `double_precision=true`.

!!! warning "In-place preprocessing"
    With `copy_genotypes=false`, imputation and centering can change the
    original matrix, including a writable memory-mapped file. Reimporting
    centered values as raw calls can cause QC to discard valid SNPs.
    Filtering out SNPs or constructing a relationship matrix can still
    allocate replacement storage.

Keep `quality_control=true` unless missing calls and marker filtering
have already been handled. Setting it to `false` skips imputation and
marker QC. It does not turn off centering.

## Sharing training and prediction rows

The default `shared_genotypes=:auto` checks training and prediction IDs
separately. For example, with genotype rows in order from 1 through 6,
JWAS can copy the training rows 1, 5, 6 and use a view for prediction
rows 2, 3, 4 in the same fit.

| Requested rows | Automatic alignment in eligible dense BayesC fits |
| --- | --- |
| All rows in genotype order | Reuse the whole matrix |
| A consecutive range, such as 2, 3, 4 | Use a view into the matrix |
| A subset with gaps, such as 1, 3, 5 | Copy the selected rows |
| Reordered or repeated records | Copy rows in the required order, including repeats |

For example, use the `geno` above for a cross-validation split. Matrix
inputs receive row IDs `"1"`, `"2"`, and so on. The training and validation
animals can be interleaved in the genotype matrix.

```julia
phenotypes = DataFrame(ID=["1", "3", "5"], y=Float32[0.2, 1.3, -0.7])
model = build_model("y = intercept + geno", 1.0)
outputEBV(model, ["2", "4", "6"])
out = runMCMC(model, phenotypes; output_heritability=false,
              seed=73, output_folder="interleaved")
report = JWAS.genotype_storage_report(only(model.M))
```

In this split, both row selections have gaps. The fitted model retains
two matrices (`report.backing_matrix_count == 2`), each with three rows.
Both `report.training_is_view` and `report.output_shares_training_parent`
are `false`.

The two explicit settings remain available.

- `shared_genotypes=true` requires sharing. JWAS reports an error if
  the model cannot share storage or either row selection would need a copy.
- `shared_genotypes=false` uses conventional ID alignment. A selection
  that already matches the entire matrix can still reuse that matrix.

For the greatest memory savings, store training animals together and
prediction animals together, keeping IDs in the same order as the rows
of each group. If both selections are consecutive ranges, they can share
one underlying matrix and `report.backing_matrix_count` will be 1.

Automatic sharing applies to one dense BayesC marker term with unique
genotype IDs, matching precision and the default homogeneous residuals.
It supports single- and multi-trait models, both multi-trait
samplers, ordinary sweeps, sequential blocks and independent blocks.
Single-step and random regression analyses and other methods retain
their usual alignment. Different traits can have missing phenotypes
within the common training rows.

## Precision and conversion

`get_genotypes` uses `double_precision=false` by default. When you omit
`double_precision` in `runMCMC`, the fit inherits the stored precision.
For a Float64 fit, set `double_precision=true` at import. Models with
mixed Float32 and Float64 genotype terms require an explicit run precision.
Models without genotype terms default to Float32. Packed genotypes use
Float32.

Explicitly requesting Float64 for an imported Float32 matrix disables
automatic sharing and uses the guarded conversion path. An explicit
`shared_genotypes=true` request rejects a precision mismatch before
conversion.

With a Float32 import and the inferred run setting, genotype storage,
marker effects and the main residual buffer use Float32. Inclusion
probabilities, annotation state and some multi-trait workspaces use
Float64. Multi-trait mixed-model equations can also use Float64.
JWAS casts sampled BayesC marker and residual variances back to Float32
when the resolved run setting is `false`.

## Residual updates

BayesC blocks update residuals in place using BLAS multipliers of the
genotype block's element type. This applies to single- and multi-trait
sequential and independent blocks. Multi-trait sequential updates copy
only the current effect block and need no product workspace. The
residual buffer keeps its existing element type. Floating-point rounding
can affect seeded trajectories.

## Memory accounting and limits

A view keeps its entire underlying matrix alive. The storage report
counts distinct dense matrices retained by the fitted genotype term
and reports the block Gram matrices separately. It excludes other
objects you keep alive, such as your original input array. The memory
guard considers the retained matrix behind a view after alignment.
The report and guard cover selected allocations and cannot predict
peak process memory.

For example, a 50,000 × 1,000,000 Float32 matrix needs 200 GB in decimal
units. Keeping your raw matrix and a separate Float32 import takes
400 GB for those two arrays alone. If you instead ask JWAS to convert
a prepared Float32 matrix to Float64 at fit time, that conversion needs
200 GB for the source and 400 GB for the destination. Importing at the
desired precision avoids that extra conversion.

Before converting a prepared matrix to Float64, JWAS separately checks
the retained matrices and the new destination against
`memory_guard_ratio`. The default `memory_guard=:error` stops when the
estimate exceeds the threshold. `:warn` reports the estimate and continues,
and `:off` skips enforcement. These checks happen after import. Allow room
for input parsing, imputation, marker filtering, row alignment and model
state when choosing a dense workflow.
