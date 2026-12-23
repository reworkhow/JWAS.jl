# Multi-Trait Annotated BayesC

Two-trait annotated BayesC lets marker annotations change a marker's joint
inclusion prior over the four joint states:

- `00`: excluded from both traits
- `10`: included for trait 1 only
- `01`: included for trait 2 only
- `11`: included for both traits

JWAS supports a marker-specific four-state prior for dense and packed
two-trait BayesC, with ordinary sweeps or sequential fast blocks. The
single-trait method is described in [Annotated BayesC](annotated_bayesc.md).

## Support Boundaries

Annotated multi-trait BayesC requires exactly two traits and `constraint=false`.
Use `storage=:dense` for dense inputs or `storage=:stream` for packed inputs.
Both support ordinary sweeps and sequential fast blocks. Dense inputs also
support the optional approximate independent-block sweep.

## Method Overview

For each marker `j`, JWAS builds a marker-specific joint prior over the four
states above. The annotation submodel uses a 3-step binary probit tree:

- `p1_j = Pr(delta_j != 00)`
- `p2_j = Pr(delta_j = 11 | delta_j != 00)`
- `p3_j = Pr(delta_j = 10 | delta_j in {10, 01})`

The full per-marker joint prior is reconstructed as:

- `Pi_j(00) = 1 - p1_j`
- `Pi_j(11) = p1_j * p2_j`
- `Pi_j(10) = p1_j * (1 - p2_j) * p3_j`
- `Pi_j(01) = p1_j * (1 - p2_j) * (1 - p3_j)`

This keeps the annotation update Gibbs-friendly while still giving a coherent
joint prior over the four marker states.

During MCMC, JWAS alternates between:

1. sampling the multi-trait BayesC marker states and marker effects using the current marker-level joint prior
2. constructing the three binary tree responses from the current joint marker states
3. sampling latent liabilities and annotation coefficients for the three probit steps
4. rebuilding each marker's four joint probabilities for the next sweep

JWAS uses the standard probit identification convention for these annotation
submodels:

- latent annotation error variance is fixed to `1`
- the annotation variance parameters control coefficient shrinkage, not the
  latent probit noise scale

## Input Requirements

The same [annotation storage and sampling order](annotated_bayesc.md#Annotation-storage-and-sampling-order)
options apply to both traits. The default is `annotation_storage=:auto` with
`shuffle_annotations=false`. If enabled, shuffling occurs separately in each
nonempty regression of the three-step tree.

- Use two traits with `method="BayesC"`.
- Pass annotations through `get_genotypes(...; annotations=...)`.
- `annotations` must be a numeric matrix with one row per marker in the raw genotype input.
- JWAS applies the same marker QC/filtering mask to `annotations` as it applies to genotypes.
- JWAS prepends an intercept column automatically after filtering. Users should not include an intercept column.
- Annotation columns must be non-constant and not perfectly collinear after JWAS adds the intercept.

For packed fits, prepare the file with `prepare_streaming_genotypes` and pass its
prefix to `get_genotypes(prefix, G; storage=:stream, method="BayesC", annotations)`.
Use unit observation weights and one phenotype row per genotype in the same
order. Each row needs a phenotype for at least one fitted trait. The joint
missing-phenotype sampler handles missing values for the other trait. See
the [streaming guide](streaming_genotype_backend.md) for CPU and Metal options
and memory use.

## Startup Behavior

Omit `Pi` to start every marker with the same joint probabilities as
unannotated two-trait BayesC.

| State | Probability |
| --- | ---: |
| Neither trait (`00`) | 93.75% |
| Trait 1 only (`10`) | 1.25% |
| Trait 2 only (`01`) | 1.25% |
| Both traits (`11`) | 3.75% |

Each trait has 5% inclusion. Among markers included for trait 1, the share
included for both traits is 3.75 / 5 = 75%. Among markers included for
**either** trait, that share is 3.75 / 6.25 = 60%. The latter probability
enters the second probit. The three branch probabilities are therefore
`(0.0625, 0.60, 0.50)`, giving intercepts of about `(-1.5341, 0.2533, 0)`.

Set `Pi=0.0` explicitly to start with all markers included in both traits.
JWAS bounds probabilities away from zero and one to keep the intercepts
finite. You can also supply a joint `Pi` dictionary.

When you supply a joint `Pi` dictionary, `build_model` checks these conditions.

- Each state is a unique vector of two indicators, each exactly `0` or `1`.
- Each probability is finite and in `[0, 1]`. The probabilities sum to one.
- Trait 1 has positive startup mass in `{10, 11}`.
- Trait 2 has positive startup mass in `{01, 11}`.
- The shared state `11` has positive startup mass.

For example, `(0.90, 0.05, 0.05, 0.00)` in `00, 10, 01, 11` order gives
both traits positive inclusion probabilities but fails the shared-state
check. Omit `Pi` to use the defaults or assign positive probability to
`[1, 1]` and reduce other entries so the total stays one. This check applies
even if you supply [marker covariance](bayesc_bayesr_comparison.md#Marker-covariance)
directly.

The entry `[1, 0] => 0.6` assigns a 60% starting probability to a SNP
affecting only trait 1. A fractional label such as `[0.6, 0]` raises an error.
JWAS accepts integer and floating-point indicators in any dictionary order.
The following keys identify the four states.

- `[0.0, 0.0]`
- `[1.0, 0.0]`
- `[0.0, 1.0]`
- `[1.0, 1.0]`

Those checks happen during model setup, before marker variance scaling.

## Sampler Selection

Two-trait annotated BayesC supports explicit sampler selection through
`multi_trait_sampler`:

- `:auto`
- `:I`
- `:II`

Sampler `:I` is the default and changes one trait's inclusion indicator at
a time. The states with positive probability must be reachable from one
another by those changes. For example, if `00` and `11` both have positive
probability and the other two states have zero probability, use `:II` to draw
the joint state in one step or `:auto` to select it automatically.

The same sampler choices apply to both:

- the ordinary sweep (`fast_blocks=false`)
- the fast-block sweep (`fast_blocks != false`)

The fast-block sweep also supports explicit block starts, for example
`fast_blocks=[1, 501, 975]`. `independent_blocks=false` is the default exact
sequential block sweep. Set `independent_blocks=true` only when you intentionally
want the approximate independent-block mode for block-level thread parallelism.
See [BayesR3 Block Strategy](block_bayesc.md) for the statistical assumption and server
threading guidance.

## Example

```julia
using JWAS, CSV, DataFrames

phenotypes = CSV.read("phenotypes.txt", DataFrame, delim=',', missingstring=["NA"])
phenotypes_mt = DataFrame(
    ID=copy(phenotypes.ID),
    y1=copy(phenotypes.y1),
    y2=Float32.(coalesce.(phenotypes.y1, 0.0)),
)

annotations = [
    0.0 1.0
    1.0 0.0
    1.0 1.0
    0.0 0.0
    0.5 0.5
]

Pi0 = Dict(
    [0.0, 0.0] => 0.45,
    [1.0, 0.0] => 0.20,
    [0.0, 1.0] => 0.15,
    [1.0, 1.0] => 0.20,
)

genotypes = get_genotypes(
    "genotypes.txt",
    [1.0 0.5; 0.5 1.0];
    method="BayesC",
    separator=',',
    quality_control=false,
    annotations=annotations,
    Pi=Pi0,
)

model = build_model(
    "y1 = intercept + genotypes\ny2 = intercept + genotypes",
    [1.0 0.5; 0.5 1.0],
)

output = runMCMC(
    model,
    phenotypes_mt;
    chain_length=2000,
    burnin=500,
    output_samples_frequency=10,
    fast_blocks=true,
)
```

This example uses the default `multi_trait_sampler=:I`. Add
`multi_trait_sampler=:auto` or `multi_trait_sampler=:II` in `get_genotypes(...)`
only when you want to override the default explicitly. Set
`fast_blocks=false` if you want the original non-block sweep instead.
Add `independent_blocks=true` only for the approximate independent-block sweep.

## Output Interpretation

The two-trait annotation output uses three named steps:

- `step1_zero_vs_active`
- `step2_11_vs_singleton`
- `step3_10_vs_01`

The returned `pi_<geno>` summary is the average marker-level joint prior over the
four states `00`, `10`, `01`, and `11`.

If you inspect MCMC output files directly, the joint state labels follow the
same fixed order used throughout JWAS:

- `00`
- `10`
- `01`
- `11`

## Practical Notes

- All annotation slopes start at zero. The three intercepts are inverse normal
  quantiles of the probabilities of any effect, both traits given an effect,
  and trait 1 given exactly one effect. For `[0.94, 0.03, 0.02, 0.01]`, these
  probabilities are `0.06`, `1/6`, and `0.60`. The first marker sweep and the
  annotation model start from the same probabilities.
- JWAS bounds each conditional probability between `eps(Float64)` and
  `1 - eps(Float64)`. When neither single-trait pattern has any mass,
  the unused third split starts at 0.5.
- After the first marker sweep, JWAS learns marker-specific joint probabilities.
  The starting `Pi` also affects the marker covariance prior when JWAS derives
  it from genomic covariance.
- If you want the old one-trait annotated BayesC behavior, use the single-trait
  page instead: [Annotated BayesC](annotated_bayesc.md).
