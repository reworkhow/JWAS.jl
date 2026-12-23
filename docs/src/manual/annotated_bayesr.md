# Annotated BayesR

Annotated BayesR lets marker annotations change the full four-class mixture prior for each marker.
It is the individual-level JWAS analogue of the `sbayesrc.R` summary-statistics sampler.
Single-trait `method="BayesR"` works with dense or packed storage. With packed
storage, CPU and Metal both support ordinary sweeps and sequential fast blocks.
For two traits, use dense genotypes with an unconstrained marker covariance.
See [Two-trait fast blocks](#Two-trait-fast-blocks) for the two block schedules.

## Method Overview

For a single trait, standard BayesR uses one shared class-probability vector:

```math
\pi = (\pi_1, \pi_2, \pi_3, \pi_4)
```

where:

- `pi_1` is the zero-effect class
- `pi_2`, `pi_3`, and `pi_4` are the nonzero mixture classes

Annotated BayesR replaces that shared prior with marker-specific class probabilities `pi_j`.
JWAS does this with three conditional probit models:

```math
p_{1j} = \Pr(\delta_j > 1 \mid a_j, \alpha_1) = \Phi(a_j^\top \alpha_1)
```

```math
p_{2j} = \Pr(\delta_j > 2 \mid \delta_j > 1, a_j, \alpha_2) = \Phi(a_j^\top \alpha_2)
```

```math
p_{3j} = \Pr(\delta_j > 3 \mid \delta_j > 2, a_j, \alpha_3) = \Phi(a_j^\top \alpha_3)
```

with:

- `a_j` as the annotation row for marker `j`
- `alpha_1`, `alpha_2`, `alpha_3` as step-specific annotation coefficients
- `Phi` as the standard normal CDF

JWAS then reconstructs the four-class prior for each marker:

```math
\pi_{j1} = 1 - p_{1j}
```

```math
\pi_{j2} = p_{1j}(1 - p_{2j})
```

```math
\pi_{j3} = p_{1j}p_{2j}(1 - p_{3j})
```

```math
\pi_{j4} = p_{1j}p_{2j}p_{3j}
```

The BayesR marker update still samples `delta_j` in one four-way draw.
The sequential structure is in the annotation model that generates `pi_j`, not in a chained marker-state sampler.

## Initialization

### Single trait

Single-trait BayesR uses the same default class probabilities with or without
annotations. In order of increasing effect variance, these are

```math
\pi = (0.95, 0.03, 0.015, 0.005)
```

With annotations, JWAS copies the starting class probabilities to each row
of `snp_pi`. It converts the default or supplied `Pi` to conditional
probabilities and sets each intercept to the corresponding standard normal
quantile. All annotation slopes start at zero, so each marker's initial
linear predictor equals the intercept at that step.

| Step | Conditional probability at the default | Intercept |
| --- | ---: | ---: |
| Nonzero | 0.05 | −1.6449 |
| Medium or large given nonzero | 0.02 / 0.05 = 0.40 | −0.2533 |
| Large given medium or large | 0.005 / 0.02 = 0.25 | −0.6745 |

The first marker sweep uses `snp_pi` directly. The first annotation update
follows that sweep.

### Two traits

Without annotations, [two-trait BayesR](bayesc_bayesr_comparison.md#Two-trait-BayesR)
uses one joint probability vector across markers. For an annotated fit,
pass `annotations`. If you omit `Pi`, both fits start from the same
probabilities for the 16 class pairs.

Each trait has the same four marginal probabilities as in the single-trait
default. The first three probits use the starting probabilities from
[two-trait BayesC](multitrait_annotated_bayesc.md#Startup-Behavior). A marker
has a 5% chance of inclusion for each trait and a 3.75% chance of inclusion
for both. This gives 75% sharing conditional on inclusion for one specified
trait.

Given inclusion, each trait has probabilities `(0.60, 0.30, 0.10)` for the
small, medium and large classes. For markers included in both traits, JWAS
multiplies the two magnitude probabilities by the shared probability. For
example, the starting probability of a small effect for trait 1 and a large
effect for trait 2 is `0.0375 × 0.60 × 0.10 = 0.00225`.

The seven conditional probabilities are
`(0.0625, 0.60, 0.50, 0.40, 0.25, 0.40, 0.25)`. Their probit intercepts
are approximately `(-1.5341, 0.2533, 0, -0.2533, -0.6745, -0.2533, -0.6745)`.
The last four steps use the two magnitude splits from the table above
for trait 1, then trait 2.

### Custom two-trait probabilities

Supply 16 finite, nonnegative probabilities that sum to one in
[JWAS class-pair order](bayesc_bayesr_comparison.md#Two-trait-BayesR).
JWAS checks the sum in `Float64` with an absolute tolerance of `1e-8`.
If rounding in a `Float32` vector causes this check to fail, convert it
with `Pi0 = Float64.(Pi0)` and normalize it with `Pi0 ./= sum(Pi0)`.

For backward compatibility, supplying a valid four-entry single-trait
`Pi` in an annotated two-trait fit triggers a warning and JWAS uses
the default joint probabilities.
A single-trait fit rejects a 16-entry vector.

In this example, `A` contains one row per marker. The starting probabilities
are 90% for neither trait, 2% for trait 1 only, 3% for trait 2 only and
5% for both.

```julia
Pi0 = [
    0.900,                # (1,1)
    0.012, 0.006, 0.002,  # (2,1), (3,1), (4,1)
    0.018, 0.009, 0.003,  # (1,2), (1,3), (1,4)
    0.020, 0.006, 0.002,  # (2,2), (2,3), (2,4)
    0.005, 0.009, 0.001,  # (3,2), (3,3), (3,4)
    0.002, 0.001, 0.004,  # (4,2), (4,3), (4,4)
]
geno = get_genotypes("genotypes.csv"; method="BayesR", annotations=A, Pi=Pi0)
model = build_model("y1 = intercept + geno; y2 = intercept + geno")
```

JWAS uses the supplied vector directly for the first marker sweep and
when [deriving marker covariance](bayesc_bayesr_comparison.md#Marker-covariance).
The first three probits start from the four inclusion totals. Here the
conditional probabilities are `(0.10, 0.50, 0.40)`. For the two magnitude
splits per trait, JWAS sums over all classes of the other trait. A split
with a zero denominator uses its default conditional probability. JWAS
bounds the probabilities used to calculate intercepts so they stay finite.

Seven probits cannot represent every 16-state distribution. After the
first sweep, JWAS updates the annotation model and rebuilds marker-specific
probabilities. For a shared marker, the model multiplies the two traits'
magnitude probabilities conditional on its annotations and inclusion.
Custom dependence between the two magnitudes need not persist.

## Sampler Order

Each single-trait MCMC iteration proceeds in this order.

1. update location parameters and `yCorr`
2. sample BayesR marker classes and marker effects using the current marker-specific `pi_j`
3. build the step-up indicators:
   - `z1_j = 1(delta_j > 1)`
   - `z2_j = 1(delta_j > 2)`
   - `z3_j = 1(delta_j > 3)`
4. update the three conditional annotation models:
   - step 1 on all markers
   - step 2 on markers with `z1_j = 1`
   - step 3 on markers with `z2_j = 1`
5. rebuild all marker-specific class probabilities `pi_j`
6. sample the shared BayesR marker variance `sigmaSq`
7. sample the residual variance

This follows the same high-level Gibbs ordering as `sbayesrc.R`, but uses JWAS individual-level marker updates instead of summary-statistics equations.

## Annotation Update In Detail

The BayesR class label for marker `j`

```math
\delta_j \in \{1,2,3,4\}
```

is still sampled in one four-way draw during the marker sweep.
The annotation model does not sample `\delta_j` sequentially.
Instead, it re-parameterizes the four class probabilities with three nested binary indicators:

```math
z_{1j} = 1(\delta_j > 1)
```

```math
z_{2j} = 1(\delta_j > 2)
```

```math
z_{3j} = 1(\delta_j > 3)
```

These indicators define three binary probit regressions:

- `z1` is fit on all markers
- `z2` is fit only on markers with `\delta_j > 1`
- `z3` is fit only on markers with `\delta_j > 2`

If `A_1`, `A_2`, and `A_3` denote those three marker sets, then:

```math
A_1 = \{1,\ldots,m\}
```

```math
A_2 = \{j : \delta_j > 1\}
```

```math
A_3 = \{j : \delta_j > 2\}
```

For each conditional model `s \in \{1,2,3\}`, JWAS uses the annotation design matrix restricted to the active marker set:

```math
X_s = A[A_s, :]
```

where `A` is the full annotation design matrix after JWAS has added the intercept column.

## Latent Probit Form

For each conditional model `s`, JWAS introduces a latent liability:

```math
l_{sj} = x_j^\top \alpha_s + \varepsilon_{sj}
```

with:

- `x_j` as the annotation row for marker `j`, including the intercept term
- `\alpha_s` as the coefficient vector for conditional model `s`
- `\varepsilon_{sj} \sim N(0,1)`

The observed binary indicator is recovered by thresholding at zero:

```math
z_{sj} = 1(l_{sj} > 0)
```

So after the current marker classes `\delta_j` are sampled, JWAS updates each conditional model by:

1. sampling latent liabilities from a truncated normal distribution
2. sampling the intercept and annotation effects by Gibbs
3. sampling the annotation-effect variance for the slope terms

## Liability Update

For active marker `j` in conditional model `s`, let

```math
\mu_{sj} = x_j^\top \alpha_s
```

Then the liability update is:

- if `z_{sj} = 0`, sample `l_{sj} \sim N(\mu_{sj}, 1)` truncated to `(-\infty, 0]`
- if `z_{sj} = 1`, sample `l_{sj} \sim N(\mu_{sj}, 1)` truncated to `[0, \infty)`

The latent error variance is fixed to `1` for identifiability.

## Coefficient Update

For one conditional model, write:

```math
l = X \alpha + \varepsilon
```

After liabilities are sampled, JWAS works with the residual

```math
r = l - X\alpha
```

and updates the coefficient vector `\alpha` one element at a time.

The first coefficient is the intercept. Its prior is flat, so if `n = |A_s|` is the number of active markers in the current conditional model, then:

```math
\alpha_0 \mid \cdot \sim N(\hat{\alpha}_0, 1/n)
```

with:

```math
\hat{\alpha}_0 = \frac{\sum_i r_i + n \alpha_0^{old}}{n}
```

The remaining coefficients are annotation effects. Each annotation effect uses a normal prior:

```math
\alpha_k \sim N(0, \sigma^2_{\alpha,s})
```

For annotation column `x_k`, the Gibbs update is:

```math
\alpha_k \mid \cdot \sim N(\hat{\alpha}_k, v_k)
```

where:

```math
v_k = \frac{1}{x_k^\top x_k + 1/\sigma^2_{\alpha,s}}
```

```math
\hat{\alpha}_k = v_k \left(x_k^\top r + (x_k^\top x_k)\alpha_k^{old}\right)
```

So the intercept is updated from the active marker count, while the annotation effects are updated from the active-subset annotation crossproducts plus the step-specific shrinkage variance.

## Annotation-Effect Variance Update

Each conditional model has its own slope-variance parameter `\sigma^2_{\alpha,s}`.
After the slope coefficients are updated, JWAS samples that variance with the same scaled inverse-chi-square form used in the reference implementation:

```math
\sigma^2_{\alpha,s} = \frac{\sum_{k>1}\alpha_{k,s}^2 + 2}{\chi^2_{p+1}}
```

where `p` is the total number of coefficients in that conditional model, including the intercept.

The intercept is not shrunk by this variance update.

## Prior Reconstruction

After all three conditional models are updated, JWAS evaluates:

```math
p_{1j} = \Phi(x_j^\top \alpha_1)
```

```math
p_{2j} = \Phi(x_j^\top \alpha_2)
```

```math
p_{3j} = \Phi(x_j^\top \alpha_3)
```

for every marker `j`, and then reconstructs the per-marker four-class prior matrix:

```math
\pi_{j1} = 1 - p_{1j}
```

```math
\pi_{j2} = p_{1j}(1 - p_{2j})
```

```math
\pi_{j3} = p_{1j}p_{2j}(1 - p_{3j})
```

```math
\pi_{j4} = p_{1j}p_{2j}p_{3j}
```

These `\pi_{jk}` values are the class priors used in the next BayesR marker sweep.

## Pseudocode

The annotation part of one MCMC iteration is:

```text
given current marker classes delta_j:
    z1_j = 1(delta_j > 1)
    z2_j = 1(delta_j > 2)
    z3_j = 1(delta_j > 3)

    A1 = all markers
    A2 = markers with delta_j > 1
    A3 = markers with delta_j > 2

    for s in {1, 2, 3}:
        X_s = annotation design on active set A_s
        z_s = binary response on active set A_s

        sample latent liabilities l_s from truncated normals
        sample intercept with flat prior using n_s = number of active markers
        sample annotation slopes with N(0, sigmaSqAlpha_s) priors
        sample sigmaSqAlpha_s from the updated slopes

    for every marker j:
        p1_j = Phi(x_j' alpha_1)
        p2_j = Phi(x_j' alpha_2)
        p3_j = Phi(x_j' alpha_3)

        pi_j1 = 1 - p1_j
        pi_j2 = p1_j * (1 - p2_j)
        pi_j3 = p1_j * p2_j * (1 - p3_j)
        pi_j4 = p1_j * p2_j * p3_j
```

## Input Requirements

Both single-trait and two-trait BayesR support
[annotation storage and sampling order](annotated_bayesc.md#Annotation-storage-and-sampling-order).
The default is `annotation_storage=:auto` with `shuffle_annotations=false`.
Enabling shuffling draws a new slope order in each nonempty regression of
the three-step or seven-step tree.

- Current support is:
  - single-trait dense `method="BayesR"`
  - single-trait dense `method="BayesR"` with `fast_blocks != false` and `independent_blocks=false`
  - single-trait dense `method="BayesR"` with `fast_blocks != false` and `independent_blocks=true`
  - single-trait packed `method="BayesR"` with ordinary sweeps or sequential fast blocks
  - dense two-trait annotated BayesR with `constraint=false`, using ordinary sweeps, sequential blocks or independent blocks
- Pass annotations through `get_genotypes(...; annotations=...)`.
- `annotations` must be a numeric matrix with one row per marker in the raw genotype input.
- JWAS applies the same marker QC/filtering mask to `annotations` as it applies to genotypes.
- JWAS prepends an intercept column automatically after filtering. Users should not include an intercept column.
- Annotation columns must be non-constant and not perfectly collinear after JWAS adds the intercept.

Current v1 exclusions:

- packed storage for multi-trait models
- independent blocks for packed storage
- random regression models (`RRM`)

## Two-trait fast blocks

The same block schedules apply with and without annotations. Within each SNP
update, JWAS draws the class and latent effect for trait one, then conditions
trait two on those draws. Only the realized effects change the residuals.
With annotations, seven steps update the SNP-specific probabilities once per
outer pass.

Choose a schedule with `runMCMC`.

- **Ordinary sweeps** (`fast_blocks=false`, the default) visit each marker once
  per pass.
- **Sequential blocks** (`fast_blocks=8`, for example) update both trait
  residuals before starting the next block. This preserves the Gibbs target.
- **Independent blocks** (add `independent_blocks=true`) process blocks on Julia
  threads using the same two residual vectors at the start of the sweep. JWAS
  merges their changes in block order. This is an approximation when weighted
  genotype cross-products between blocks are nonzero. Check sensitivity to block
  boundaries if nearby SNPs are correlated.

As in multi-trait BayesC, a block of `s` SNPs receives `s` passes over those
SNPs, including during burn-in. This also applies to a shorter last block.
Single-trait BayesR uses just one visit per SNP during burn-in.

For example, with at least nine markers after QC and two phenotype columns named
`y1` and `y2`, fit sequential blocks of eight SNPs as follows. Supply one row
of `annotations` per raw marker.

```julia
geno = get_genotypes("genotypes.txt", [0.3 0.07; 0.07 0.3];
                     method="BayesR", separator=',', annotations=annotations)
model = build_model("y1 = intercept + geno\ny2 = intercept + geno",
                    [1.0 0.3; 0.3 1.0])
output = runMCMC(model, phenotypes; fast_blocks=8, independent_blocks=false,
                 chain_length=4096, burnin=128, output_samples_frequency=1)
```

This gives 512 outer passes and 384 retained draws. Numeric widths and
`fast_blocks=true` divide `chain_length` by the chosen width, rounding down.
Explicit starts such as `fast_blocks=[1, 4, 9]` take `chain_length` directly as
the number of outer passes. Both `burnin` and `output_samples_frequency` count
outer passes.

With multiple genotype terms, JWAS uses the same block starts for every term.
For automatic or numeric widths, each panel must yield the same number of blocks.
If the panels differ in size, you can supply explicit starts that are valid for
all panels. See [BayesR3 Block Strategy](block_bayesc.md) for details.

## Dense Example

```julia
using JWAS, CSV, DataFrames

phenotypes = CSV.read("phenotypes.txt", DataFrame, delim=',', missingstring=["NA"])

annotations = [
    0.0 1.0
    1.0 0.0
    1.0 1.0
    0.0 0.0
    0.5 0.5
]

genotypes = get_genotypes(
    "genotypes.txt", 1.0;
    method="BayesR",
    separator=',',
    quality_control=false,
    annotations=annotations,
)

model = build_model("y1 = intercept + genotypes", 1.0)

output = runMCMC(
    model,
    phenotypes;
    chain_length=2000,
    burnin=500,
    output_samples_frequency=10,
    outputEBV=false,
    output_heritability=false,
)
```

## Dense Block Example

The single-trait model above can also use sequential blocks of two SNPs.

```julia
model = build_model("y1 = intercept + genotypes", 1.0)
output = runMCMC(
    model,
    phenotypes;
    chain_length=2000,
    burnin=100,
    output_samples_frequency=10,
    fast_blocks=2,
    outputEBV=false,
    output_heritability=false,
)
```

## Output

Annotated BayesR keeps the standard BayesR outputs, including:

- marker effects
- posterior `Model_Frequency`
- posterior shared marker variance
- posterior residual variance

It also keeps the `pi_<genotype name>` table, but the meaning is slightly different from ordinary BayesR.
For annotated BayesR, that table reports posterior means of the current annotation-induced class probabilities averaged across markers.

It also adds a step-specific annotation-coefficient table:

```julia
output["annotation coefficients genotypes"]
```

with columns:

- `Annotation`
- `Step`
- `Estimate`
- `SD`

For two traits, the seven steps describe activity, sharing, which trait is
active in a singleton, and two magnitude decisions per trait. The `pi_` table
contains 16 joint class probabilities.

The single-trait `Step` labels are:

- `step1_zero_vs_nonzero`
- `step2_small_vs_larger`
- `step3_medium_vs_large`

These are the sampled annotation-model parameters.
They describe how annotations change the current conditional prior class probabilities, not the final posterior class probabilities.

## Practical Notes

- Without `annotations`, BayesR uses one shared vector of four probabilities
  for one trait or 16 probabilities for two traits.
- Single-trait annotated BayesR starts from the supplied four-class `Pi` vector, then learns marker-specific class probabilities from the data and annotations. Its starting `Pi` must make all three conditional probit splits nondegenerate.
- Annotation rows are defined on the raw marker order, not the post-QC marker order.
- If QC drops markers, JWAS drops the corresponding annotation rows before adding the intercept column.
- Posterior PIP is still read from the marker-effects output as `Model_Frequency = Pr(delta_j > 1 | data)`.
