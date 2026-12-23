# BayesC and BayesR Comparison

The tables compare single-trait BayesC and BayesR with and without
annotations. See [Multi-Trait Note](#Multi-Trait-Note) for joint inclusion
probabilities and [Two-trait BayesR](#Two-trait-BayesR) for a worked example.

## Starting Values

Omit `Pi` in `get_genotypes` to start both methods at **5% inclusion per trait**.
This is the prior probability used in the first marker sweep.
The number of markers included after sampling depends on the data.

| Method | Default starting `Pi` | Default probit intercepts |
| --- | --- | --- |
| BayesC | 0.95 exclusion | — |
| BayesC with annotations | 0.95 exclusion per marker | −1.6449 |
| BayesR | (0.95, 0.03, 0.015, 0.005) | — |
| BayesR with annotations | (0.95, 0.03, 0.015, 0.005) per marker | −1.6449, −0.2533, −0.6745 |

## Starting Value Sources

- **Effects and indicators.** Marker effects default to zero. Supply
  `starting_value` to override them. With default inputs, BayesC indicators
  start included and BayesR indicators start in the zero-effect class.
- **BayesC.** A scalar `Pi` gives the exclusion probability. Set `Pi=0.0`
  explicitly to start with all markers included. With annotations, the
  intercept uses the mean inclusion probability across markers.
- **BayesR.** A four-element `Pi` gives probabilities for zero, small,
  medium and large effects. Explicit `Pi=0.0` selects the default mixture.
  The default conditional probabilities are `(0.05, 0.40, 0.25)`.
- **Annotations.** JWAS sets each probit intercept to the standard normal
  quantile of its conditional probability. Slopes start at zero. Every
  initial linear predictor therefore equals its step's intercept.
- **Variances.** Supply genomic variance `G` in `get_genotypes` and residual
  variance `R` in `build_model`, or let JWAS estimate their prior means
  from the phenotypes. JWAS uses the starting `Pi` when deriving the
  marker-effect variance prior from `G`. Changing the starting probabilities
  can therefore affect inference even when `estimatePi=true`.

For single-trait BayesR, `genetic2marker` uses the following formula.

```math
\sigma^2 = \frac{V_g}{\mathrm{sum2pq} \cdot \sum_k \gamma_k \pi_k}
```

- `V_g` is the genetic variance
- `sum2pq = \sum_j 2 p_j (1-p_j)` for the current marker set
- `gamma_k` are the BayesR class variance multipliers
- `pi_k` are the starting BayesR class probabilities

If the user instead supplies marker-effect variance directly by setting
`G_is_marker_variance=true`, JWAS skips this conversion and uses that supplied
value as `sigmaSq`.

## Variance-Scale Starting Values

JWAS initializes the variance-component scale parameters from the corresponding
starting variance means.

For single-trait residual variance, JWAS uses:

```math
\mathrm{scale}_R = R \cdot \frac{df - 2}{df}
```

where `R` is the starting residual variance mean.

For single-trait marker-effect variance, JWAS uses:

```math
\mathrm{scale}_G = G \cdot \frac{df - 2}{df}
```

where `G` is the starting marker-effect variance mean.

For BayesR, this same marker-scale formula is applied after the starting shared
marker-effect variance `sigmaSq` has been determined. So if JWAS is given
genetic variance first, the order is:

1. convert genetic variance `V_g` to BayesR `sigmaSq`
2. compute `G.scale` from that `sigmaSq`

In that step, `sigmaSq` is the shared **marker-effect variance** scale, while
`V_g` is the **genetic variance**. They are not the same quantity.

## Prior Structure

| Method | Marker-effect prior | Prior on mixture state | Annotation role |
| :-- | :-- | :-- | :-- |
| `BayesC` | Two-component mixture: one zero-effect class and one nonzero normal class. The nonzero effect variance is the current marker-effect variance `G`. | One shared exclusion probability `π`, updated from the total number of included markers. | None. |
| `BayesR` | Four-component mixture: class 1 is zero; classes 2 to 4 are normal with variances `gamma[k] * sigmaSq`. | One shared four-class vector `π`, updated from class counts with a Dirichlet draw. | None. |
| `Annotated_BayesC` | Same BayesC effect prior as above. | Marker-specific exclusion probabilities `π_j`. JWAS uses the probit rule `Pr(δ_j = 1 | a_j, γ) = Φ(a_j'γ)`, so the stored BayesC exclusion prior is `π_j = 1 - Φ(a_j'γ)`. | One binary annotation model with latent error variance fixed to `1`. |
| `Annotated_BayesR` | Same BayesR effect prior as above. | Marker-specific four-class prior matrix `π_j`. JWAS builds it from three conditional probabilities: `p1_j = Pr(δ_j > 1)`, `p2_j = Pr(δ_j > 2 | δ_j > 1)`, and `p3_j = Pr(δ_j > 3 | δ_j > 2)`. | Three nested annotation models, each with latent error variance fixed to `1`. |

## Sampler Order

| Method | Marker update | Mixture probability update | Variance updates |
| :-- | :-- | :-- | :-- |
| `BayesC` | Sample binary inclusion `δ_j` and marker effect for each marker. | Sample one shared exclusion probability `π` from the current number of included markers. | Update marker-effect variance `G`, then update residual variance. |
| `BayesR` | Sample one four-way class assignment `δ_j` and then the corresponding marker effect for each marker. | Sample one shared four-class vector `π` from the current class counts. | Update shared BayesR `sigmaSq`, then update residual variance. |
| `Annotated_BayesC` | Run the ordinary BayesC marker sweep using the current marker-level `π_j`. | After the marker sweep, sample annotation liabilities and annotation coefficients, then rewrite the full marker-level exclusion vector `π_j`. | Update BayesC marker-effect variance `G`, then update residual variance. |
| `Annotated_BayesR` | Run the ordinary BayesR marker sweep using the current class probabilities in `snp_pi`. | Construct `z1 = 1(δ > 1)`, `z2 = 1(δ > 2)`, `z3 = 1(δ > 3)`, update the three annotation submodels, then rebuild each marker's four class probabilities in `snp_pi`. | Update shared BayesR `sigmaSq`, then update residual variance. |

## Key Distinctions

| Comparison | Main difference |
| :-- | :-- |
| `BayesC` vs `BayesR` | `BayesC` is a binary inclusion model with one shared exclusion probability. `BayesR` is a four-class mixture model with one shared class-probability vector. |
| `Annotated_BayesC` vs `Annotated_BayesR` | `Annotated_BayesC` uses one annotation-driven binary probit model to produce marker-specific `π_j`. `Annotated_BayesR` uses three nested annotation probit models to produce marker-specific four-class probabilities `snp_pi`. |
| Plain vs annotated methods | The plain methods learn one shared mixture prior. The annotated methods learn marker-specific priors from the supplied annotations. |

## BayesR Marker Frequency Output

For BayesR, `Model_Frequency` reports the posterior nonzero frequency
`Pr(delta > 1)`. It includes small-, medium-, and large-effect classes.

BayesR marker-effect output also reports class-specific frequencies:

- `Class1_Frequency = Pr(delta == 1)`, the zero-effect class
- `Class2_Frequency = Pr(delta == 2)`, the small-effect class
- `Class3_Frequency = Pr(delta == 3)`, the medium-effect class
- `Class4_Frequency = Pr(delta == 4)`, the large-effect class
- `MediumLarge_Frequency = Pr(delta >= 3)`

Use `MediumLarge_Frequency` when a plot should ignore small class-2 effects.
Comparing `Class2_Frequency` with `Class3_Frequency + Class4_Frequency` can
show whether a high BayesR `Model_Frequency` is mostly driven by small-effect
class assignments.

Set `output_marker_effect_samples=false` in `runMCMC` to skip writing the large
`MCMC_samples_marker_effects_*` files. Final marker-effect summaries, including
`Estimate`, `SD`, `Model_Frequency`, and BayesR class-frequency columns, are
still computed. Sample files such as `MCMC_samples_pi_*` and
`MCMC_samples_marker_effects_variances_*` are still written. This option is not
supported with `causal_structure`, because SEM post-processing requires
marker-effect MCMC sample files.

## Related Pages

- [Annotated BayesC](annotated_bayesc.md)
- [Annotated BayesR](annotated_bayesr.md)
- [BayesR3 Block Strategy](block_bayesc.md)

## Multi-Trait Note

Joint BayesC and two-trait BayesR start with 5% inclusion per trait. For any
pair, the starting probability of inclusion for one trait given inclusion
for the other is 75%. This gives `(0.9375, 0.0125, 0.0125, 0.0375)` for the
patterns `(00, 10, 01, 11)`. Independent-trait fits use the marginal
probabilities only.

For three or more traits, unannotated joint BayesC assigns probability
`0.05 / 0.75` to a component where each trait is included independently with
probability 0.75. The remaining probability goes to a component that excludes
every trait. This gives the same marginal and pairwise probabilities for any
number of traits.

See [Multi-Trait Annotated BayesC](multitrait_annotated_bayesc.md) for the
three inclusion steps and [Annotated BayesR](annotated_bayesr.md) for the
additional magnitude steps.

### Marker covariance

When JWAS derives marker covariance from genomic `G`, the result must be
positive definite. For two traits, the allowable genetic correlation depends
on the starting `Pi` and, in BayesR, the class variance multipliers. With
the defaults, the absolute correlation must be below 0.75 for BayesC and
approximately 0.3582 for BayesR, with or without annotations. These limits
apply at initialization. When JWAS estimates `Pi`, the posterior genetic
correlation can fall outside the initial range.

For example, a genetic correlation of 0.50 with the default BayesR mixture
would require a marker correlation of about 1.40. JWAS reports the trait
pair, the allowable range and the implied marker correlation. Choose
the remedy that matches the prior information you have.

- Omit `G` to use phenotype-based variance estimates and zero initial genetic covariance.
- Supply a genomic `G` and starting `Pi` that give a valid marker covariance.
- Supply a **marker-effect covariance matrix** directly with
  `G_is_marker_variance=true`. This flag changes how JWAS interprets `G`.
  It does not convert a genomic covariance matrix.

## Two-trait BayesR

Use dense genotypes and an unconstrained marker covariance
(`storage=:dense`, `constraint=false`). The following fits a single
mixture across markers for phenotype columns `y1` and `y2`.

```julia
using JWAS

geno = get_genotypes("genotypes.csv"; method="BayesR")
model = build_model("y1 = intercept + geno; y2 = intercept + geno")
output = runMCMC(model, phenotypes; chain_length=5000, burnin=1000)
output["pi_geno"]
```

Each trait has four classes numbered 1 through 4 for zero, small, medium
and large effects. The 16 joint probabilities follow this order, with
trait 1 first in each pair.

| Entries | Class pairs |
| --- | --- |
| 1 | (1,1) |
| 2–4 | (2,1), (3,1), (4,1) |
| 5–7 | (1,2), (1,3), (1,4) |
| 8–10 | (2,2), (2,3), (2,4) |
| 11–13 | (3,2), (3,3), (3,4) |
| 14–16 | (4,2), (4,3), (4,4) |

With or without annotations, pass a 16-element probability vector as `Pi`
in this order. For example, `Pi=fill(1.0 / 16, 16)` starts all pairs at
equal probability. Values must be finite, nonnegative and sum to one.
Deriving marker covariance from genomic covariance requires positive
probability of inclusion on both traits together.

**Without annotations**, JWAS counts markers in each pair after each sweep
and draws a shared vector from `Dirichlet(counts .+ 1)` by default. All 16
pairs can gain positive probability, including pairs that started at zero.
The `pi_geno` table summarizes those draws.

To hold the unannotated mixture fixed, set `estimatePi=false`. JWAS then
omits the `pi_geno` table. The sampler changes one trait's class at a time,
so every pair with positive probability must be reachable from every other
such pair through positive-probability steps. If only (1,1) and (2,2) have
mass, add some mass to (1,2) or (2,1) to connect them.

**With annotations**, pass `annotations=A`. JWAS uses the starting vector
for the first sweep, then estimates marker-specific probabilities through
seven probits. See the [custom example](annotated_bayesr.md#Custom-two-trait-probabilities)
and the [block schedules](annotated_bayesr.md#Two-trait-fast-blocks) shared by both fits.
