# Workflow

A step by step workflow for how to run JWAS is shown in this section. The workflow below
is used to demonstrate a three-trait Bayesian linear mixed model fitting fixed effects (x1, x3),
random effects (x2), direct genetic effects (ID), maternal genetic effects (dam) and
genomic information.

```@contents
Pages = [
  "workflow.md"
]
Depth = 2
```

## Method-Specific Guides

For method-specific workflows beyond the general setup in this page, see:

- [Genotype storage and computation](genotype_storage.md)
- [BayesC and BayesR Comparison](bayesc_bayesr_comparison.md)
- [Annotated BayesC](annotated_bayesc.md)
- [Multi-Trait Annotated BayesC](multitrait_annotated_bayesc.md)
- [Annotated BayesR](annotated_bayesr.md)
- [Fast-block Gibbs sampling](block_bayesc.md)


## Available Models

Given the data and model equations, several different types of models are available in JWAS as shown below. In the table below, "X"
denotes the type of available data, and "Y<=A" denotes that Y individuals is a subset of A individuals.  


| Linear Mixed Models (LMM) | phenotypes (Y)| pedigree (A)| genotypes (G)| notes     |
| :-----------------------: |:-------------:|:-----------:|:------------:|:---------:|
| Conventional LMM          |              X|             |              |           |
| Pedigree-based LMM        |              X|         X   |              | Y<=A      |
| Complete Genomic LMM      |              X|     optional|             X| Y<=G      |
| Incomplete Genomic LMM    |              X|         X   |             X| Y<=A,G<=A |


!!! note

    - **Incomplete Genomic LMM** is also called "single-step" methods in animal breeding.

    - Pedigree information may be used in **Complete Genomic LMM** for extra polygenic effects to account for genetic variance not explained by the genomic data (e.g., SNPs).

    - **Pedigree-based LMM** (none of the individuals in the pedigree are genotyped) and **Complete Genomic LMM** (all individuals in the pedigree are genotyped) are
      special cases of **Incomplete Genomic LMM** (part of the individuals in the pedigree are genotyped).


## Get Data Ready

By default, input data files are comma-separated values (CSV) files, where each line of the file consists of one or more fields, separated by **commas**. Other field separators such as space (' ') or tab ('\t') can be used if you supply the keyword argument, e.g, `CSV.read(...,delim='\t')` or `add_genotypes(...,separator='\t')`

Click on the buttons inside the tabbed menu to see the data:


```@raw html
<head>
<meta name="viewport" content="width=device-width, initial-scale=1">
<style>
body {font-family: Arial;}

/* Style the tab */
.tab {
    overflow: hidden;
    border: 1px solid #ccc;
    background-color: #f1f1f1;
}

/* Style the buttons inside the tab */
.tab button {
    background-color: inherit;
    float: left;
    border: none;
    outline: none;
    cursor: pointer;
    padding: 14px 16px;
    transition: 0.3s;
    font-size: 17px;
}

/* Change background color of buttons on hover */
.tab button:hover {
    background-color: #ddd;
}

/* Create an active/current tablink class */
.tab button.active {
    background-color: #ccc;
}

/* Style the tab content */
.tabcontent {
    display: none;
    padding: 6px 12px;
    border: 1px solid #ccc;
    border-top: none;
}
</style>
</head>
<body>

<div class="tab">
  <button class="tablinks" onclick="openCity(event, 'phenotypes')">phenotypes.txt</button>
  <button class="tablinks" onclick="openCity(event, 'pedigree')">pedigree.txt</button>
  <button class="tablinks" onclick="openCity(event, 'genotypes')">genotypes.txt</button>
  <button class="tablinks" onclick="openCity(event, 'map file')">map.txt</button>
</div>

<div id="phenotypes" class="tabcontent">
<p>ID,y1,y2,y3,x1,x2,x3,dam</p>
<p>a1,-0.06,3.58,-1.18,0.9,2,m,NA</p>
<p>a2,-0.6,4.9,0.88,0.3,1,f,NA</p>
<p>a3,-2.07,3.19,0.73,0.7,2,f,NA</p>
<p>a4,-2.63,6.97,-0.83,0.6,1,m,a2</p>
<p>a5,2.31,3.5,-1.52,0.4,2,m,a2</p>
<p>a6,0.93,4.87,-0.01,05,2,f,a3</p>
<p>a7,-0.69,3.1,-1.47,0.5,2,f,a3</p>
<p>a8,-4.69,7.31,-1.09,0.3,2,m,a6</p>
<p>a9,-2.81,7.18,0.76,0.4,2,m,a6</p>
<p>a10,1.92,1.78,-0.88,0.2,1,m,a7</p>
</div>

<div id="pedigree" class="tabcontent">
<p>ID,Sire,Dam</p>
<p>a1,0,0</p>
<p>a2,0,0</p>
<p>a3,0,0</p>
<p>a4,a1,a2</p>
<p>a5,a1,a2</p>
<p>a6,a1,a3</p>
<p>a7,a1,a3</p>
<p>a8,a4,a6</p>
<p>a9,a4,a6</p>
<p>a10,a5,a7</p>
</div>

<div id="genotypes" class="tabcontent">
<p>ID,m1,m2,m3,m4,m5</p>
<p>a1,1,2,1,1,0</p>
<p>a2,2,1,1,1,1</p>
<p>a3,1,1,0,1,1</p>
<p>a4,2,2,0,1,0</p>
<p>a5,1,1,2,1,1</p>
<p>a6,2,1,0,0,0</p>
<p>a7,0,2,1,2,1</p>
<p>a8,2,2,0,0,0</p>
<p>a9,2,1,0,1,0</p>
<p>a10,0,2,2,2,1</p>
</div>

<div id="map file" class="tabcontent">
<p>markerID,chromosome,position</p>
<p>m1,1,16977</p>
<p>m2,1,434311</p>
<p>m3,1,1025513</p>
<p>m4,2,70350</p>
<p>m5,2,101135</p>
</div>


<script>
function openCity(evt, cityName) {
    var i, tabcontent, tablinks;
    tabcontent = document.getElementsByClassName("tabcontent");
    for (i = 0; i < tabcontent.length; i++) {
        tabcontent[i].style.display = "none";
    }
    tablinks = document.getElementsByClassName("tablinks");
    for (i = 0; i < tablinks.length; i++) {
        tablinks[i].className = tablinks[i].className.replace(" active", "");
    }
    document.getElementById(cityName).style.display = "block";
    evt.currentTarget.className += " active";
}
</script>
</body>
```

## Step 1: Load Packages

```julia
using JWAS,CSV,DataFrames
```
---
The `JWAS` package is loaded, as well as the `CSV` and `DataFrame` packages for reading text files.

## Step 2: Read Data

#### Read Phenotypic Data
```julia
phenotypes = CSV.read("phenotypes.txt",DataFrame,delim = ',',header=true,missingstring=["NA"])
first(phenotypes)
```

output:
```julia
6×8 DataFrames.DataFrame
│ Row │ ID │ y1    │ y2   │ y3    │ x1  │ x2 │ x3 │ dam       │
├─────┼────┼───────┼──────┼───────┼─────┼────┼────┼───────────┤
│ 1   │ a1 │ -0.06 │ 3.58 │ -1.18 │ 0.9 │ 2  │ m  │ missing   │
│ 2   │ a2 │ -0.6  │ 4.9  │ 0.88  │ 0.3 │ 1  │ f  │ missing   │
│ 3   │ a3 │ -2.07 │ 3.19 │ 0.73  │ 0.7 │ 2  │ f  │ missing   │
│ 4   │ a4 │ -2.63 │ 6.97 │ -0.83 │ 0.6 │ 1  │ m  │ a2        │
│ 5   │ a5 │ 2.31  │ 3.5  │ -1.52 │ 0.4 │ 2  │ m  │ a2        │
│ 6   │ a6 │ 0.93  │ 4.87 │ -0.01 │ 5.0 │ 2  │ f  │ a3        │
```

---
The **phenotypic data** is read on line 1. On line 2, the first several rows of the phenotypic data are shown.

#### Read Pedigree Data

```julia
pedigree   = get_pedigree("pedigree.txt",separator=",",header=true)
```

- link to documentation for [`get_pedigree`](@ref)

---
The **pedigree data** is read on line 1.

#### Read Genomic Data

This example uses the default dense CPU workflow. The optional `G` is the
prior mean of the genomic covariance matrix, here a 3 × 3 matrix for three
traits. If you omit it, JWAS derives a value from the phenotypes.

```julia
genotypes = get_genotypes("genotypes.txt", G; method="BayesC", separator=',', header=true)
```

For a large panel of 0/1/2 genotypes, you can prepare a packed file once.
This optional example uses a separate variable so the rest of the
three-trait tutorial can continue with the dense matrix.

```julia
prepare_packed_genotypes("genotypes.txt"; output_prefix="panel")
packed_genotypes = get_genotypes("panel", G; method="BayesC", storage=:packed)
close(packed_genotypes)  # Reopen "panel" whenever you need it.
```

Packed storage requires one phenotype record per individual in genotype
order, unit residual weights and Float32 precision. For complete examples
on CPU and Apple GPU, see [Genotype storage and computation](genotype_storage.md).

Pass `annotations=...` to [`get_genotypes`](@ref) to model BayesC prior
inclusion probabilities with marker annotations. JWAS adds the intercept
after filtering. See [Annotated BayesC](annotated_bayesc.md) and
[Multi-Trait Annotated BayesC](multitrait_annotated_bayesc.md) for the
single-trait and two-trait methods.

## Step 3: Build Model Equations

```julia
model_equation = "y1 = intercept + x1 + x3 + ID + dam + genotypes
                  y2 = intercept + x1 + x2 + x3 + ID + genotypes
                  y3 = intercept + x1 + x1*x3 + x2 + ID + genotypes"
model=build_model(model_equation,R) #R is optional
```

- link to documentation for [`build_model`](@ref)

### Reusing genotypes for independent chains

Load the panel once and build a distinct model for each chain. Apply the same
covariates and random-effect specifications to each model. Use separate output
folders and seeds.

```julia
geno = get_genotypes("genotypes.csv", 1.0, method="BayesC", Pi=0.95)
m1 = build_model("y = intercept + geno", 1.0)
m2 = build_model("y = intercept + geno", 1.0)
out1 = runMCMC(m1, phenotypes, seed=41, output_folder="chain_1")
out2 = runMCMC(m2, phenotypes, seed=72, output_folder="chain_2")
```

The loaded `geno` retains its input settings. Read posterior summaries from
`out1["marker effects geno"]` or `out2["marker effects geno"]`. For the final
sampled effects of the first chain, inspect `only(m1.M).α`. Code that previously
inspected `geno.α` after fitting should use the fitted model.

Each model owns its priors, marker effects, annotation coefficients, training
row selections and summaries. Treat the shared genotype matrix and annotation
design as read-only after loading. When you supply a Julia matrix directly,
`get_genotypes` protects the original with `copy_genotypes=true`. At fit
time, `shared_genotypes=:auto` lets eligible dense BayesC analyses reuse
the prepared rows. Irregular selections or precision conversion can still
require a copy. See [BayesC shared genotype memory](bayesc_shared_memory.md).

Packed models open independent readers on the same data file. You can call
`close(m1)`, `close(m2)` and `close(geno)` as each is no longer needed.
Closing a packed model leaves the other readers open.

For custom starts, see [Starting values for two traits](@ref).

---
The model equation for a 3-trait analysis is defined on the first 3 lines.
* The effects fitted in the model for trait `y1` are the intercept, `x1`, `x3`, direct genetic effects (`ID`), maternal genetic effects (`dam`), and molecular marker effects (`genotypes`).
* The effects fitted in the model for trait `y2` are the intercept, `x1`, `x2`, `x3`, direct genetic effects (`ID`), and molecular marker effects (`genotypes`).
* The effects fitted in the model for trait `y3` are the intercept, `x1`, the interaction between `x1` and `x3`, `x2`, direct genetic effects (`ID`), and , and molecular marker effects (`genotypes`).

Include each genotype term in every trait equation of a multi-trait model.
Fixed and random non-marker terms can differ across traits.

On the last line, the model is built given the model equation and residual variance `R` (a 3x3 matrix). In Bayesian analysis, `R` is the mean for the prior assigned for the residual variance with degree of freedom `df`, defaulting to 4.0. If `R` is not provided, a value is calculated from responses (phenotypes).
By default, all effects are treated as fixed and classed as factors (categorical variables) rather than covariates (quantitative variables).

## Step 4: Set Factors or Covariate
```julia
set_covariate(model,"x1")
```

- link to documentation for [`set_covariate`](@ref)

---
On line 1, the effect `x1` is defined to be a covariate (a quantitative variable) rather than a factor (a categorical variable).

## Step 5: Set Random or Fixed Effects
```julia
set_random(model,"x2",G1) #G1 is optional
set_random(model,"ID dam",pedigree,G2) #G2 is optional
```
- link to documentation for [`set_random`](@ref)

---
On line 1, the `x2` class effect is defined as random with variance `G1`(a 2x2 matrix). On line 2, direct genetic effects and
maternal genetic effects are fitted as `ID` and `dam` with `G2` (a 4x4 matrix) and the inverse of the numerator relationship matrix defined from pedigree. In Bayesian analysis, `G1` and `G2` are the means for the priors assigned for the variances with degree of freedom `df`, defaulting to 4.0. If `G1` or `G2` is not provided, a value is calculated from responses (phenotypes).

### Variance priors and fixed values

When JWAS estimates a variance component, the input specifies its prior mean.
The default `df=4.0` works for all of the following priors. The bounds apply to
the finite `df` you supply, before JWAS adds any covariance dimensions.

| Estimated component | Required `df` |
| --- | --- |
| Single-trait residual or marker variance | Greater than 2 |
| Independent trait variances with `constraint=true` | Greater than 2 |
| Joint residual, marker, or random regression coefficient covariance | Greater than 1 |
| Random effects added with `set_random`, including a single term | Greater than 1 |

For example, `model = build_model("y = intercept + herd", 1.0; estimate_variance=false)`
fixes the residual variance at 1. You can still estimate the herd variance with
`set_random(model, "herd", 0.5)`. Each component has its own estimation setting.
The prior-mean bounds on `df` apply only to components being estimated.

Supply positive scalar variances or finite, symmetric, positive definite
covariance matrices. Omit the argument to request a phenotype-based default.
An explicit zero is invalid. If rounding makes a covariance singular in
`Float32`, JWAS stops before sampling. For dense data, a matrix that remains
positive definite in `Float64` can be used with `double_precision=true`.

## Step 6: Run Bayesian Analysis
```julia
outputMCMCsamples(model,"dam")
out=runMCMC(model,phenotypes)
```

- link to documentation for [`outputMCMCsamples`](@ref)
- link to documentation for [`runMCMC`](@ref)

---
On line 1, MCMC samples from `runMCMC` for `x2` is saved to a file, where each row represents one sample from the MCMC.
On line 2, a multi-trait BayesC analysis is performed with `model` and `phenotypes` as had been defined in step 1-6.

Keep `update_priors_frequency=0` (the default). JWAS rejects nonzero values
before fitting. The sampler can still estimate variance components under
the priors specified for the model.

### Partially observed traits

If an individual has a record for one trait but lacks another, keep
`missing_phenotypes=true` (the default) for multi-trait marker models.
JWAS samples the missing values conditionally on the observed traits.
With imputation disabled, marker models require complete training records.
Individuals missing all modeled traits stay outside the training set.
Structural equation models always disable imputation.

With dense genotypes and `heterogeneous_residuals=true`, the phenotype
column `weights` scales the residual covariance for each individual.
For example, a weight of 4 doubles the conditional standard deviation
of an imputed residual. Its conditional mean stays the same. Packed
genotypes require unit weights.

### Starting values for two traits

Pass marker effects to `get_genotypes` and other location parameters to
`runMCMC`. In this example, quality control removes `fixed` because every
individual has the same genotype there. Four SNPs remain. Each column of
`marker_starts` gives one trait's effects in retained marker order.
`vec(marker_starts)` puts all four effects for `y` first, then all four for
`z`. The model has two other parameters, one intercept per trait.

```julia
using JWAS, DataFrames

calls = DataFrame(ID=string.(1:6), snp9=[0, 1, 2, 0, 1, 2], fixed=zeros(6),
                  snp2=[1, 0, 2, 2, 1, 0], snp7=[0, 2, 1, 2, 1, 0],
                  snp3=[2, 0, 1, 0, 1, 2])
traits = DataFrame(ID=calls.ID, y=[0.3, 0.8, 1.5, 0.2, 0.6, 1.4],
                   z=[0.2, 0.1, 0.5, 0.4, 1.0, 0.6])

marker_starts = [0.01  -0.05   # snp9
                 0.02  -0.06   # snp2
                 0.03  -0.07   # snp7
                 0.04  -0.08]  # snp3
example_snps = get_genotypes(calls; method="BayesC", quality_control=true,
                             starting_value=vec(marker_starts))
@assert example_snps.markerID == ["snp9", "snp2", "snp7", "snp3"]
fit = build_model("y = intercept + example_snps; z = intercept + example_snps")
results = runMCMC(fit, traits; starting_value=[0.8, 0.5],  # y and z intercepts
                  chain_length=8, seed=52, output_folder="starting_values")
```

The short chain demonstrates initialization only. With additional non-marker
effects, supply a start for each location parameter in the order given by
`JWAS.getNames(fit)` after the equations are initialized. All starts must
remain finite at sampler precision. A nonzero marker start requires an
initial inclusion pattern with positive probability that allows that effect.

### Posterior draws and marker traces

The first retained draw is at `burnin + output_samples_frequency`. JWAS
rejects schedules that retain no draws before creating the output folder.
For an ordinary fit, `chain_length` is the number of passes. Numeric and
automatic fast blocks divide it by the block width and round down. Explicit
block starts already count outer passes. Burn-in and both intervals below
refer to these passes. Check the [fast-block schedule](block_bayesc.md#Chain-length-and-saved-draws)
printed before sampling to see how many draws the fit will retain.

The default `output_samples_frequency` is `max(1, div(passes - burnin, 1000))`
for fast blocks. Ordinary and random-regression fits continue to use
`max(1, div(chain_length, 1000))`. To limit disk use while retaining more
draws for posterior summaries, set a longer interval for marker effects.

```julia
out = runMCMC(model, phenotypes;
              chain_length=100_000, fast_blocks=true, burnin=48,
              marker_trace_frequency=20,
              disk_guard_ratio=0.80)
out["MCMC metadata"]
```

For 50,000 individuals, the automatic width is 223. This example runs 448
outer passes, uses 400 draws for posterior summaries and writes 20 draws
of marker effects per trait. The metadata and `MCMC_metadata.txt` report
both counts and the estimated trace sizes in bytes.
`marker_trace_frequency` defaults to `output_samples_frequency`.
Set `output_marker_effect_samples=false` to skip marker-effect traces and
keep the same posterior summaries. SEM requires paired marker and structural
coefficient draws, so it requires marker traces with matching intervals.

### Binary marker-effect samples

See [Saving marker effects in binary](binary_marker_effects.md) for a
runnable BayesC example and measured file sizes, fit times and GWAS times.

Text remains the default. To save complete draws in binary, set
`marker_trace_format=:binary`. For a model with the genotype term `geno`
and trait `y`, the following example saves 400 draws after burn-in.

```julia
out = runMCMC(model, phenotypes;
              chain_length=500, burnin=100, output_samples_frequency=1,
              marker_trace_format=:binary, output_folder="binary_fit")
file = joinpath("binary_fit", "MCMC_samples_marker_effects_geno_y.jwas")
info = marker_trace_info(file)
info.marker_ids
info.iterations
subset = read_marker_effects(file; draws=1:10, markers=1:5)
frequencies = GWAS(file)
windows = GWAS(model, "map.csv", file; window_size="1 Mb")
```

Use the actual output folder reported by the fit. JWAS creates one file per
genotype term and trait. For two traits, use
`GWAS(model, "map.csv", first_file, second_file; genetic_correlation=true)`.
The model and sorted map must identify every retained marker exactly once.
Additional map rows removed during QC are ignored. For packed genotypes,
keep the model's packed genotype reader open for the window analysis.

`read_marker_effects(file)` returns the full draws-by-markers matrix, which
can be much larger than the file. Draw and column numbers are one-based.
You can also select marker IDs with `markers=["rs2", "rs7"]`. For an analysis
that needs one draw at a time, use the iterator.

```julia
each_marker_draw(file) do draws
    for (pass, effects) in zip(info.iterations, draws)
        println(pass, " ", count(!iszero, effects))
    end
end
```

JWAS stores marker IDs and the sampling schedule once. It picks the smallest
payload for each draw using the actual number of effects to store. A sparse
draw stores column indices and values. A bitmap stores one bit per marker
and a list of values. A dense draw stores all values. Each preserves the
original Float32 or Float64 precision, including signed zeros. The reader
checks the file version, byte order and checksums. Use
`export_marker_effects(file, "effects.csv")` to create a text copy.

Binary GWAS reads one draw at a time. Window calculations match the numeric
values that the existing text reader would parse. The window statistics and
optional local breeding values still require their own working memory.
Window boundaries include the start and exclude the end. A marker at the
end belongs to the next window. Sliding windows restart at the first marker
of each chromosome. This can change results from older versions that
carried a column index across chromosome boundaries.

SEM reads the complete direct traces into memory during post-processing
and keeps its derived indirect and overall samples in text format.
Variance and inclusion-probability samples also remain in text format.

### Disk checks

When estimated marker-effect traces reach 1 GiB, JWAS logs a warning and
continues without prompting or changing the sampling schedule. In a Slurm
batch job, look for the warning in `slurm-<jobid>.out` or the file selected
with `#SBATCH --error` if you redirect standard error.

For text, JWAS budgets 16 bytes per Float32 value or 26 per Float64 value
including separators, plus marker headers. For binary files the budget uses
the dense upper bound, including headers and checksums. Actual
file size varies. JWAS checks free space before creating the output folder,
again after workspace setup and periodically while writing. If estimated
remaining marker traces exceed `disk_guard_ratio` of available space on the
output disk (default 80%), JWAS stops with an error. A failed runtime check
can leave partial sample files.

BayesA and BayesB also write per-marker variances. Single-trait BayesC with
annotations writes per-marker probabilities. These samples follow
`output_samples_frequency` even if marker-effect traces are off. The disk
check includes them, and metadata reports their estimated size separately
as `estimated_marker_parameter_bytes`. Allow additional space for other
outputs such as breeding values and summaries. Packed fast-block fits
also [cache block cross-products](block_bayesc.md#Reusing-packed-block-cross-products)
on disk by default.

For large marker panels, `runMCMC(...; fast_blocks=...)` enables the generalized BayesR3 strategy for supported model paths. `fast_blocks` can be `true`, a numeric block size, or explicit block starts such as `[1, 501, 975]`. The default block mode is the exact sequential sweep. Set `independent_blocks=true` only when you intentionally want the approximate independent-block mode for block-level thread parallelism. See [Fast-block Gibbs sampling](block_bayesc.md) for algorithm details and speed/memory tradeoffs.
For large panels, see [Memory and I/O for large genotype panels](large_genotype_data_streaming.md)
and the [packed genotype reference](streaming_genotype_backend.md).
For complete SEM usage, reference behavior, and implementation notes, see [SEM: Beginner to Advanced](sem.md).

---
Several steps above can be skipped if no related information is available, e.g., step 4 is skipped if all effects are classed as factors. Several detailed examples are available in the examples section. Here is the link to documentation for all [Public functions](@ref).

## check results

Posterior means (estimate) and standard deviations (SD) of location parameters, most variance components, and marker effects are saved as the variable `out` and in text files.
They can be listed and obtained as
```julia
keys(out)

# output:
#
# Base.KeyIterator for a Dict{Any,Any} with 7 entries. Keys:
#   "polygenic effects covariance matrix"
#   "Model frequency"
#   "residual covariance matrix"
#   "marker effects"
#   "marker effects variance"
#   "location parameters"
#   "Pi"

out["residual variance"]

# output:
#
#Covariance	Estimate	SD
#y1_y1	1.65265	0.29405
#y1_y2	-0.0290279	0.02347
#y1_y3	-0.252009	0.048289
#y2_y1	-0.0290279	0.02347
#y2_y2	0.977405	0.009732
#y2_y3	0.0451994	0.095828
#y3_y1	-0.252009	0.048289
#y3_y2	0.0451994	0.095828
#y3_y3	0.363878	0.049278

```

In addition, MCMC samples from posterior distributions of marker effects, all variance components, and location parameters specified in step 7, are saved to text
files in your working directory. Users can compute the posterior distributions of parameters of interest using these MCMC samples files. A list of output files are shown below.

### Output files:

Below is a list of files containing estimates and standard deviations for variables of interest. 

| file name      | description |
| -----------    | ----------- |
| EBV_y1.txt     | estimated breeding values for trait named "y1"       |
| EBV_y2.txt     | estimated breeding values for trait named "y2"       |
| EBV_y3.txt     | estimated breeding values for trait named "y3"       |
|genetic_variance.txt                   | estimated genetic variance-covariance for all traits |
|heritability.txt                       | estimated heritability                               |
|location_parameters.txt                | estimated non-genetic effects                        |
|pi_genotypes.txt                       | estimated pi                                         |
|polygenic_effects_covariance_matrix.txt| estimated variance-covariance between polygenic effects (y1_ID, y2_ID, y3_ID, y1_dam)|
|marker_effects_genotypes.txt           | estimated marker effects for all traits              |
|residual_variance.txt                  | estimated residual variance-covariance for all traits| 

Below is a list of files containing MCMC samples for variables of interest. 

| file name      | description |
| -----------    | ----------- |
| MCMC_samples_EBV_y1.txt     | MCMC samples from the posterior distribution of breeding values for trait named "y1"       |
| MCMC_samples_EBV_y2.txt     | MCMC samples from the posterior distribution of breeding values for trait named "y2"       |
| MCMC_samples_EBV_y3.txt     | MCMC samples from the posterior distribution of breeding values for trait named "y3"       |
|MCMC_samples_genetic_variance.txt                   | MCMC samples from the posterior distribution of genetic variance-covariance for all traits   |
|MCMC_samples_heritability.txt                       | MCMC samples from the posterior distribution of heritability                                 | 
|MCMC_samples_marker_effects_genotypes_y1            |MCMC samples from the posterior distribution of marker effects for trait named "y1"           |
|MCMC_samples_marker_effects_genotypes_y2            |MCMC samples from the posterior distribution of marker effects for trait named "y2"           |
|MCMC_samples_marker_effects_genotypes_y3            |MCMC samples from the posterior distribution of marker effects for trait named "y3"           |
|MCMC_samples_marker_effects_variances_genotypes.txt | MCMC samples from the posterior distribution of marker effect variance for all traits        |
|MCMC_samples_pi_genotypes.txt                       | MCMC samples from the posterior distribution of pi                                           |
|MCMC_samples_polygenic_effects_variance.txt         |  MCMC samples from the posterior distribution of variance-covariance between y1_ID, y2_ID, y3_ID, y1_dam|
|MCMC_samples_residual_variance.txt                  |  MCMC samples from the posterior distribution of residual variance-covariance for all traits |
|MCMC_samples_y1.dam.txt                             | MCMC samples from the posterior distribution of dam effect for y1|
|MCMC_samples_y1.ID_y2.ID_y3.ID_y1.dam_variances.txt | MCMC samples from the posterior distribution of variance-covariance between y1_ID, y2_ID, y3_ID, y1_dam|
|MCMC_samples_y2.x2_y3.x2_variances.txt              | MCMC samples from the posterior distribution of variance-covariance between y2_x2 and y3_x2|
