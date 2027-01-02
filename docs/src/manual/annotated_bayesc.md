# Annotated BayesC

Annotated BayesC lets marker annotations change marker-state priors.

For a single continuous trait with packed genotypes and binary annotations,
see the four-chain example in [Experimental joint mixing for annotated BayesC](@ref).
It uses `better_mixing=true` without choosing an annotation sampler.

This page focuses on the original single-trait production paths:

- single-trait dense BayesC with marker-specific exclusion probabilities `π_j`
- single-trait dense BayesC with exact fast-block sweeps
- single-trait dense BayesC with optional approximate independent-block sweeps
- single-trait packed BayesC

JWAS also supports dense and packed two-trait annotated BayesC with a marker-specific
4-state joint prior over `00`, `10`, `01`, and `11`. That method now has its
own guide: [Multi-Trait Annotated BayesC](multitrait_annotated_bayesc.md).

## Method Overview

Standard BayesC uses:

- `δ_j = 0` when marker `j` is excluded
- `δ_j = 1` when marker `j` is included
- a common exclusion probability `π`

Annotated BayesC replaces that common prior with annotation-driven probabilities:

```math
\Pr(\delta_j = 1 \mid a_j, \gamma) = \Phi(a_j^\top \gamma)
```

where:

- `a_j` is the annotation row for marker `j`
- `γ` is a vector of annotation coefficients
- `Φ` is the standard normal CDF

JWAS stores BayesC `π` as an exclusion probability, so the internal update is:

```math
\pi_j = 1 - \Phi(a_j^\top \gamma)
```

Omit `Pi` in `get_genotypes` for 5% starting inclusion, equivalent to
`Pi=0.95` in single-trait BayesC. The annotation slopes start at zero and
the intercept starts at the standard normal quantile of 0.05, about −1.645.
If you supply a vector of exclusion probabilities, the first marker sweep
uses each marker's value and the intercept uses the mean inclusion probability.
Specify `Pi=0.0` to start with all markers included.

The legacy MCMC algorithm alternates between these steps.

1. sampling marker inclusion indicators and marker effects using current `π_j`
2. sampling latent liabilities for the annotation model
3. sampling annotation coefficients `γ`
4. refreshing the per-marker exclusion probabilities `π_j`

JWAS uses the standard probit identification convention for this annotation
submodel:

- latent annotation error variance is fixed to `1`
- the annotation variance parameter controls coefficient shrinkage, not the
  latent probit noise scale

## Input Requirements

- Current support is:
  - single-trait dense `method="BayesC"`
  - single-trait dense `method="BayesC"` with `fast_blocks != false` and `independent_blocks=false`
  - single-trait dense `method="BayesC"` with `fast_blocks != false` and `independent_blocks=true`
  - single-trait packed `method="BayesC"`
- Pass annotations through `get_genotypes(...; annotations=...)`.
- `annotations` must be a numeric matrix with one row per marker in the raw genotype input.
- JWAS applies the same marker QC/filtering mask to `annotations` as it applies to genotypes.
- JWAS prepends an intercept column automatically after filtering. Users should not include an intercept column.
- Annotation columns must be non-constant and not perfectly collinear after JWAS adds the intercept.

For the dense 2-trait method and its restrictions, see
[Multi-Trait Annotated BayesC](multitrait_annotated_bayesc.md).

## Annotation storage and sampling order

Single-trait and two-trait BayesC and BayesR accept the same options in
`get_genotypes`. For example, to shuffle the annotation coefficients, use

```julia
geno = get_genotypes("genotypes.txt", G; method="BayesC", annotations=A,
                     annotation_storage=:auto, shuffle_annotations=true)
```

Supply a numeric matrix or a sparse matrix with one row per raw marker. After
marker filtering, `annotation_storage=:auto` (the default) treats the intercept
as a column of ones without storing it. JWAS chooses storage for each column
using the retained markers.

| Column | Stored data |
| --- | --- |
| All values are zero or one | Row and column indices of the ones |
| Other numeric values, at most 25% nonzero | Row indices and nonzero Float64 values |
| Other numeric values, over 25% nonzero | Dense Float64 values |

Use `annotation_storage=:dense` for the explicit Float64 design including the
intercept. This option is independent of `storage`, which controls genotypes.
Both modes keep the original annotation labels and output order.

For coordinate updates, `shuffle_annotations=false` samples slopes in input
order. Set it to `true` to draw a fresh permutation after sampling the
intercept in each nonempty probit regression. Joint slope updates ignore
this option. Shuffling changes the random draws consumed by a chain
while preserving marker order and block schedules. Even with
fixed order, small rounding differences between dense and sparse sums can
lead to different draws later in a chain. Keep storage, order and seed fixed
when reproducing a run.

## Sampling rare inclusions

For packed CPU fits using [Experimental joint mixing for annotated BayesC](@ref),
JWAS supplies a proper Normal intercept prior automatically. For other
single-trait fits, you can request this prior with [`BayesCProbit`](@ref).
The following example uses the grouped slice sampler and assumes a binary
annotation matrix `A` with one row per raw marker. Choose the prior using
scientific information available before fitting.

```julia
using JWAS
config = BayesCProbit(sampler=:slice, intercept_mean=0.0, intercept_sd=1.0)
genotypes = get_genotypes("genotypes.txt", G; method="BayesC",
    Pi=0.99, estimatePi=true, annotations=A,
    annotation_sampler=config, shuffle_annotations=true)
```

For zero-valued annotations, a standard Normal intercept induces a uniform
prior on the baseline inclusion probability. It can put substantial mass
on dense models. `Pi` sets the initial exclusion probability and can affect
JWAS's calibration of the prior for marker variance. It does **not** set
the probit intercept prior. With `slope_sd=nothing` each pass samples the
shared slope variance. Supplying a positive `slope_sd` fixes it and changes
the model. See [Choosing the annotation variance prior](@ref) for defaults
and overrides.

!!! warning "Legacy intercept prior"
    With `better_mixing=false`, omitting `annotation_sampler` retains the
    legacy flat intercept prior for reproducibility. In joint BayesC the
    empty marker model has positive likelihood. For finite slopes, its
    probability tends to one as the intercept tends to minus infinity.
    The resulting integral against a flat prior diverges. Clipping
    probabilities leaves a positive tail and cannot fix this. A proper
    intercept prior removes this problem.

- With an explicit `BayesCProbit()`, `sampler=:auto` uses grouped slice
  updates when `better_mixing=false` and centered Hamiltonian Monte Carlo
  for the slopes when `better_mixing=true`. Both allow a fixed or an
  estimated common slope variance.
- `sampler=:liability` uses the latent Gaussian update with the configured
  proper prior. It also supports continuous annotations.
- `sampler=:slice` requires binary columns. It integrates out the latent
  liabilities while conditioning on the **current** marker indicators.
  Identical rows share one predictor. A row profile with `k` inclusions
  among `n` markers contributes `k log(p) + (n-k) log(1-p)`, up to a constant,
  with `p` the probit inclusion probability. Stepping out and shrinking a
  slice updates each coefficient. The probability sent to the marker update
  is bounded away from zero and one at machine precision. With few repeated
  profiles the computational savings may be small.
- `sampler=:mean` also requires binary columns. It separates the average
  inclusion probability over the fitted SNPs from annotation enrichment.
  The intercept remains random. A scalar slice update in the intercept
  coordinate changes average inclusion. A joint Hamiltonian update then
  changes the slopes at fixed average inclusion, solving for the intercept
  each time. Its Metropolis correction includes the inverse Jacobian of
  the transformation. This preserves the specified intercept and slope
  priors. A direct prior on average inclusion would change the model.
  The slope order is irrelevant to this joint update. As with `:slice`,
  the SNP inclusion indicators are held fixed during each annotation update.
  Monitor their total and the marker variance separately. This change of
  coordinates cannot by itself ensure rapid movement of the marker set.
- `sweeps` repeats the conditional update with the same indicators. It
  does not add independent marker draws. Fast blocks update annotations
  once per outer pass by default, regardless of the inner block length.

Configured fits write `MCMC_samples_annotation_<term>.txt` at the parameter
sample frequency. The comma-separated columns are the intercept, slopes in
input order, shared slope variance, mean inclusion probability across markers,
and realized count of selected markers. Keep the mapping from column number
to annotation name. Use `compact=false` to also write the individual marker
probabilities. Posterior mean per-marker exclusion probabilities are still
available in the returned output.

Check several independent chains on the **same phenotype**, including
rank-normalized split R-hat and bulk and tail ESS for each slope, the
intercept, inclusion level, and variance components. Exclude fixed values
from the diagnostics. Inspect the uncertainty of the effects themselves.
Even a well-mixed chain can have little information about a rare feature.

```@docs
BayesCProbit
```

## Choosing the annotation variance prior

Conditional on the shared variance `v`, the annotation slopes have independent
Normal priors with mean zero and variance `v`. JWAS chooses the default for
`v` when you run the model. This also applies when you supply `BayesCProbit()`
or change only its intercept prior.

| Setting in `runMCMC` | Default prior for `v` | Prior mean |
| --- | --- | --- |
| `better_mixing=false` or omitted | Inverse-gamma(1, 1) | Infinite |
| `better_mixing=true` | Inverse-gamma(3, 0.08) | 0.04 |

The second row changes the v3.7.0 default for the experimental sampler.
To reproduce its previous prior or compare the two samplers under the
same priors, pass an explicit shape and scale to `get_genotypes` in both
fits. For example, to use the previous prior with either setting, write

```julia
prior = BayesCProbit(slope_variance_prior=(shape=1, scale=1))
genotypes = get_genotypes("panel"; method="BayesC", storage=:packed,
    annotations=A, Pi=0.99, estimatePi=true, annotation_sampler=prior)
```

For shape `a` and scale `b`, the density is proportional to
`v^(-a-1) exp(-b/v)`. When `a > 1`, the mean is `b/(a-1)`. Both parameters
must be finite and positive. They apply to the variance of each raw
annotation slope, with no scaling by the annotation panel. Choose them
before fitting and check sensitivity across traits and annotation sets.
The probit error variance remains one. The intercept, marker effects and
phenotype residuals have separate priors.

To fix `v` at 0.04, use `BayesCProbit(slope_sd=0.2)` instead. JWAS rejects
a fixed SD combined with an inverse-gamma prior.

## Joint updates of local marker sets

With `better_mixing=false`, the standalone [`LocalBayesC`](@ref) option
lets chains reconsider nearby SNPs together. It requires one continuous
trait, one packed BayesC term and unit weights. With `better_mixing=true`,
use `local_exchanges=true` instead, as described in
[Experimental joint mixing for annotated BayesC](@ref). The standalone
example below requests 4,500 outer passes and saves 4,000 draws.

```julia
output = runMCMC(model, df; compute=:cpu, fast_blocks=16,
    independent_blocks=false, chain_length=16*4500, burnin=500,
    output_samples_frequency=1, output_marker_effect_samples=false,
    local_bayesc=LocalBayesC(width=384, rounds=4, every=1))
output["Local BayesC"]
```

Use genomic order so that nearby markers can exchange positions. The
window width counts markers and must be a multiple of the integer fast
block size. The last window can be shorter. The first pass initializes
indicators with the usual fast blocks. On subsequent scheduled passes
choose one of two origins at random, offset by half a window rounded down
to whole fast blocks. In each window, condition on the current effects
outside it. Each auxiliary draw keeps the whole active set or drops one
member, choosing uniformly among these options. Given the retained set
of size `k`, consider keeping it or adding any one candidate, including
the SNP just removed. Each candidate gets its inclusion odds times its
conditional Bayes factor times `(k+1)/(k+2)`. The last factor accounts for
the auxiliary draw. The Bayes factor integrates over retained effects.
After the last round, draw the active effects jointly. Run the ordinary
fast blocks in the window, then carry its total change into the individual
residual before advancing. This retains dependence across windows.

Packed calls are read once per pass. Both updates share the current
projection and within-window cross-products. Two origins use up to
`8 * marker_count * width` bytes for Float32 cross-products in addition
to a shared tile and scratch space. The default automatic cache keys
each partition separately. An explicit cache path also uses a file with
suffix `.shifted` for the second origin. The output records the window
settings, number of passes, count of auxiliary draws and how often they
changed the set. Multiple changes can cancel. Use multi-chain diagnostics
to decide how long to run and compare effective draws per unit time.
With many selected sites per window, factoring a dense matrix of their
cross-products at each round can be expensive. Benchmark smaller windows
for dense models. The default `local_bayesc=nothing` retains the original sweep.

```@docs
LocalBayesC
```

## Experimental joint mixing for annotated BayesC

**Start with `better_mixing=true` in `runMCMC` for centered Hamiltonian
Monte Carlo (HMC) without extra marker proposals.** HMC updates the
annotation slopes. The marker effects and indicators use the
ordered fast-block Gibbs sweep. Set annotation data and priors in
`get_genotypes` and select the optional moves in `runMCMC`.

### What changes when you enable better mixing?

With the default `better_mixing=false` and no `annotation_sampler`, JWAS
samples a latent liability for each marker and updates the probit
coefficients one at a time by Gibbs sampling. Enabling better mixing
changes the annotation update in three ways.

1. **Integrate out the liabilities.** Conditional on the selected SNPs,
   JWAS counts selected and total SNPs in each distinct binary annotation
   profile. This gives the exact probit likelihood with one predictor per
   profile. The savings are greatest when many SNPs share a profile.
2. **Center the annotation columns.** Subtracting each feature's prevalence
   lets the intercept describe the average linear predictor across SNPs.
   JWAS samples this intercept by slice sampling, transforms the prior
   consistently and reports coefficients on the original scale.
3. **Move the slopes together.** HMC uses the log posterior gradient and
   a matrix accounting for correlations between features to propose all
   slopes jointly. A Metropolis acceptance step corrects the numerical
   integration error. Each outer pass includes one joint proposal.

JWAS also supplies `BayesCProbit()` for this fit when you omit
`annotation_sampler`. This gives a proper Normal intercept prior, a
different default prior for the shared slope variance, and compact traces.
Both samplers estimate the shared slope variance by default. Switching
the flag alone therefore changes both the sampler and the priors.

### Four chains with centered HMC

The example assumes a centered packed panel called `panel`, a phenotype
table with columns `ID` and `y`, and a binary matrix `A` aligned by marker ID
to the raw marker order before QC. Align and verify those IDs before dropping
the marker ID column.

```julia
using JWAS

genotypes = get_genotypes("panel"; method="BayesC", storage=:packed,
    annotations=A, Pi=0.99, estimatePi=true, estimate_variance=true)

function run_chain(phenotypes, seed)
    model = build_model("y = intercept + genotypes")
    width = isqrt(genotypes.nObs)  # Automatic fast-block width
    try
        runMCMC(model, copy(phenotypes); seed=seed, compute=:cpu,
            better_mixing=true,
            chain_length=width*(500+4_000), burnin=500,
            output_samples_frequency=1, output_marker_effect_samples=false,
            outputEBV=false, output_heritability=false,
            output_folder="fit_$(seed)")
    finally
        close(model)
    end
end

try
    for seed in 101:104
        out = run_chain(phenotypes, seed)
        println(out["Better mixing prior"])
        println(out["Better mixing"])
    end
finally
    close(genotypes)
end
```

### Continuing an HMC chain

Each fit above saves a complete `checkpoint.jwas` in its output folder at
the end of sampling. To give chain 101 **4,000 more outer iterations**,
rebuild the same model and use its checkpoint. Use the actual folder JWAS
created, including any suffix it added if the requested folder already existed.

```julia
using JWAS

genotypes = get_genotypes("panel"; method="BayesC", storage=:packed,
    annotations=A, Pi=0.99, estimatePi=true, estimate_variance=true)
fresh_model = build_model("y = intercept + genotypes")
try
    out = runMCMC(fresh_model, copy(phenotypes);
        resume_from=joinpath("fit_101", "checkpoint.jwas"),
        additional_iterations=4_000,
        output_folder="fit_101_next")
    println(out["MCMC continuation"])
finally
    close(fresh_model)
    close(genotypes)
end
```

JWAS resumes at pass 4,501 and runs through pass 8,500. It restores the HMC
settings, block width, burn-in schedule, sampling frequency and random stream.
The 500 burn-in passes happen only once. With `output_samples_frequency=1`,
the new folder contains 4,000 new draws and a checkpoint for the next extension.
Posterior summaries cover all 8,000 retained draws. The `"MCMC continuation"`
table reports the pass range and the previous and new draw counts.

`additional_iterations` counts outer passes directly, even with fast blocks.
With a sampling frequency of 2, 4,000 additional passes produce 2,000 draws.
For several independent chains, resume each from its own file. Changing the
seed while reusing one checkpoint would duplicate the same chain.

#### Checkpoint settings

- `checkpoint_file=:auto` saves `checkpoint.jwas` for eligible fits. Supply
  a private file path to select another destination. Give each file one writer.
- `checkpoint_frequency=0` saves only at the end. Set `checkpoint_frequency=500`
  to replace the same file every 500 outer passes and at completion.
- `checkpoint_file=nothing` disables saving. You can still resume an existing
  chain and finish without writing another checkpoint.

Automatic saving supports a single continuous trait with packed CPU annotated
BayesC, ordered fast blocks and `better_mixing=true`. Use fixed effects only,
leave staged proposals and local exchanges off, and set `outputEBV=false`,
`output_heritability=false` and `output_marker_effect_samples=false` as above.
The short continuation call uses these settings automatically. Other fits
skip automatic saving. An explicit request for checkpointing with an
unsupported configuration raises an error.

Use only trusted checkpoint files. Keep the model, priors, data, annotation
and marker order, and individual order identical. Keep Julia, JWAS, thread
counts and numerical libraries consistent. Different CPUs can change
floating-point rounding. A checkpoint includes the last SNP effects and
inclusion indicators needed to resume. Ordinary summary files alone cannot
restart a chain.

#### Earlier checkpoints and cumulative targets

For a version 1 checkpoint, supply `resume_from` with the original sampler
and output settings, burn-in, block width and sampling frequency. Specify
the new **cumulative** `chain_length`. For example, at `fast_blocks=210`
with 500 burn-in passes and one draw per pass, use
`chain_length=210*(500+8_000)` to reach 8,000 retained draws.
Use either `chain_length` or `additional_iterations` in a continuation,
never both.

### Which prior does the example use?

JWAS samples the raw probit intercept under a standard Normal prior,
`N(0, 1)`. When all annotation slopes are zero, the inclusion probability
is `Φ(intercept)`. Its prior is uniform on the unit interval, matching the
Beta(1, 1) prior for inclusion in ordinary single-trait BayesC with estimated
`Pi`. With nonzero slopes, the same uniform prior applies at an all-zero
annotation row. The average inclusion probability need not be uniform.

The annotation slopes have a Gaussian RR-BLUP prior with a shared variance
drawn under an inverse-gamma(3, 0.08) prior. The probit error variance stays at
one. By symmetry, the prior expected inclusion probability for each marker
is 50%. The example's `Pi=0.99` starts the chain at 1% inclusion. It sets
neither the intercept prior nor the posterior fraction of selected markers.
Consider a more informative intercept prior if you expect sparse effects.

To override the automatic settings, pass `annotation_sampler=prior` to
`get_genotypes`. This example gives a baseline prior median near 1% and
still estimates the slope variance.

```julia
prior = BayesCProbit(intercept_mean=-2.326, intercept_sd=0.5)
```

Adding `slope_sd=0.2` to that configuration fixes the variance at 0.04.
Choose priors before examining validation outcomes.

**To compare samplers**, explicitly match `intercept_mean`, `intercept_sd`
and either `slope_variance_prior` or `slope_sd` in both fits. Keep the
marker sweep and prior settings the same. With `better_mixing=false`,
use `BayesCProbit(sampler=:liability, ...)` for a liability Gibbs comparison
or `sampler=:auto` for grouped slice. With `better_mixing=true`, keep
`sampler=:auto`. The separate `:mean` sampler uses different coordinates.

### Optional marker moves

Both moves are experimental and **off by default**. Set the switches in
`runMCMC` with `better_mixing=true`. Enabling either adds computation per
pass. JWAS emits one `@info` message at the start of the fit, combining
the two notices if you enable both.

| `staged_proposals` | `local_exchanges` | Updates in addition to centered HMC and the marker sweep |
| --- | --- | --- |
| `false` | `false` | None (default) |
| `true` | `false` | Staged joint proposals |
| `false` | `true` | Local SNP exchanges |
| `true` | `true` | Both moves, as in v3.8.0 |

- **Local** lets a chain reconsider which nearby SNPs are selected when
  correlated SNPs can explain similar signal. From pass two it makes
  auxiliary draws of the selected set in each window, then redraws the
  active effects jointly. See [Joint updates of local marker sets](@ref).
- **Staged** proposes a joint change to marker variance, annotation
  coefficients, SNP indicators and effects. From pass two it makes one
  proposal per pass. With probability 0.45 it shifts the intercept and
  marker variance over 24 stages. Otherwise it changes one slope with a
  compensating intercept and marker variance adjustment over eight stages.
  JWAS accepts or rejects the entire path. Staged requires `burnin >= 500`
  because it learns proposal settings on passes 101–500 using training
  outcomes, then freezes them. A uniform component keeps every slope
  eligible for selection.

### Why start with HMC alone?

Neither optional move has demonstrated a general advantage in **time to
convergence**. In one chromosome 1 milk-yield experiment, four chains per
method used matched priors, 500 burn-in passes and 210 inner iterations per
full block. Optional moves used windows of 384 SNPs and Local used eight
rounds. We estimated the cost per pass from 40 early passes of one short
Mac Studio run per method. At an estimated 36.44 minutes per chain,
including burn-in, we checked the larger of rank-normalized split and folded
R-hat for 36 slopes and six other quantities.

| Method | Relative cost per pass | Retained draws per chain | Quantities with R-hat below 1.1 |
| --- | ---: | ---: | ---: |
| HMC alone | 1.00× | 4,000 | 42/42 |
| HMC + Local | 1.42× | 2,660 | 38/42 |
| HMC + Staged | 1.50× | 2,508 | 37/42 |
| HMC + both moves | 1.95× | 1,805 | 40/42 |

Staged improved mixing for marker variance in this experiment. At equal
draw counts, some parameters can benefit even when the extra work slows
overall convergence. These estimates describe one panel and timing setup.
The experiment used a common marker workspace to isolate the moves and
did not measure prediction accuracy. Compare diagnostics and effective
samples per unit time on your data.

### Choosing Gibbs blocks and exchange windows

Centering and HMC require no exchange window or rounds. If you enable
optional moves, choose the window independently of the Gibbs block.
JWAS rejects an explicit window when both moves are off and an explicit
round count when Local is off.

| Keyword | Default with mixing enabled | Effect |
| --- | --- | --- |
| `fast_blocks` | `true` | Use the integer square root of the genotype row count, or specify a positive integer width. |
| `better_mixing_window` | `384` with either move | Number of adjacent SNPs in each window for Local or Staged. |
| `better_mixing_rounds` | `8` with Local | Number of local marker-set draws per window from pass two onward. This setting does not change the number of stages. |

**Upgrading from v3.8.0.** To retain the previous combination, enable both
moves and keep your original priors, block width, window, rounds and output
schedule. For 44,211 genotype rows, automatic sizing gives 210 SNPs per
full Gibbs block. This example fixes that width and requests 500 warm-up
passes and 400 saved draws.

```julia
out = runMCMC(model, copy(phenotypes); better_mixing=true,
    staged_proposals=true, local_exchanges=true,
    fast_blocks=210, better_mixing_window=384, better_mixing_rounds=8,
    chain_length=210 * (500 + 400), burnin=500, output_samples_frequency=1,
    output_marker_effect_samples=false)
```

Changing either exchange setting leaves the Gibbs schedule unchanged.
When changing the Gibbs width, multiply the desired number of outer
passes by the new width to set `chain_length`. Without `better_mixing=true`,
fast blocks remain off by default and the two switches and their tuning
keywords are unavailable.

Each Local scan randomly chooses between two origins separated by
half a window, rounded down. If both sets of window boundaries fall
between Gibbs blocks, JWAS combines the local and Gibbs updates in one
scan. Otherwise it completes the local exchanges before a separate Gibbs
scan. Both scans carry the current individual residual forward. A Gibbs
block crossing a window boundary keeps its full width and repeat count.
Only the final block at the end of the panel can be short.

The separate scan can increase runtime and memory. JWAS reuses the
unshifted workspace if the grids coincide. Otherwise it needs additional
cross-products for the Gibbs blocks. With an explicit `packed_gram_cache`
path, the shifted window and additional Gibbs caches use the suffixes
`.shifted` and `.fast`, respectively. Choose a fresh explicit cache path
when changing either width. The default `:auto` cache distinguishes
the layouts automatically.

### Supported fits

- Use one continuous trait and one centered packed BayesC term, unit
  residual weights, Float32 computation on CPU and ordered fast blocks.
  Keep the markers in genomic order. The Gibbs width must be smaller
  than the marker count. Explicit block-start vectors and `fast_blocks=false`
  are unsupported with mixing enabled.
- For optional moves, use positive integers for the active settings.
  Choose a window no larger than the marker count, including for small
  test panels. Neither width needs to divide the other. The 384-SNP
  window places no restriction on HMC alone.
- Use at least one nonconstant binary feature. The columns including the
  intercept must have full rank. If you supply `BayesCProbit`, keep
  `sampler=:auto` and `sweeps=1`.
- Estimate inclusion, marker variance and residual variance. Keep the
  prior scale fixed. Explicit `local_bayesc`, independent blocks, random
  regression, single-step analysis and structural equations are unsupported.
  Unsupported combinations raise an error. JWAS honors the specified
  priors, block size and burn-in period.

### What one outer pass does

JWAS updates markers and the individual residual using ordered Gibbs blocks,
including Local exchanges if enabled. It then runs Staged if enabled, before
the centered intercept and joint slope updates. Optional moves start at
pass two. Staged reads packed markers again on each eligible pass. The
grouped design can also require substantial memory when most profiles are
unique.

With `slope_sd=nothing`, JWAS draws the shared slope variance given the
updated slopes. For K slopes with squared norm Q and prior shape a and
scale b, it divides Q + 2b by an independent chi-squared draw with K + 2a
degrees of freedom. The intercept is excluded from Q and K. The probit
error variance remains one. The marker variance and phenotype residual
variance have separate updates.

### Reading the results

The four-chain example requests 4,500 outer passes per chain. It discards
the first 500 and saves 4,000 draws. Use 500 as a starting point for
burn-in and check each parameter across chains. Only Staged enforces
this minimum. Each Gibbs block receives as many inner sweeps as its
width, including a short final block. Local rounds, leapfrog steps and
intermediate stages do not count as saved draws.

- `out["Better mixing prior"]` records the intercept prior mean and SD
  and the shared slope variance prior or fixed SD. JWAS also saves this
  table as `Better_mixing_prior.txt` when `better_mixing=true`.
- `out["MCMC metadata"]` reports the actual passes and saved draws.
  `out["Better mixing"]` records the enabled moves, `inner_block_width`,
  `exchange_window`, `exchange_rounds`, `separate_sweep` and proposal
  counts including burn-in. Unused window, round and adaptation counts
  are zero.
- With either optional move, `out["Local BayesC"]` describes the shared
  window workspace. Staged alone records zero local passes and rounds.
  Only Staged produces `out["Better mixing slopes"]`, with frozen settings
  in annotation input order. Slope probabilities are conditional on
  choosing the slope branch.
- For the example term, `MCMC_samples_annotation_genotypes.txt` contains
  the probit intercept, slopes, common slope variance, mean inclusion
  probability and selected count. Use the separate marker variance and
  residual variance traces too. Compare at least four independent seeds
  for one phenotype and one prior. An example diagnostic rule requires
  rank-normalized split and folded R-hat below 1.01, bulk and tail ESS
  each at least 400 and mean MCSE at most 10% of posterior SD for every
  varying quantity. Include the common slope variance only when estimated.
- When estimating the common slope variance, include medians and quantiles.
  The previous inverse-gamma(1, 1) prior has an infinite mean. With binary annotations
  and uncertain marker selection, even a proper posterior can retain that
  tail. For example, when all slopes are negative, increasing their scale
  cannot lower the empty marker model probability. Its likelihood is
  positive. In this setting, sample means and mean MCSE for the variance
  are descriptive only. Slope second moments may also be infinite.
- Acceptance rates alone cannot establish convergence. Check stability
  of individual marker probabilities separately, particularly for nearby
  markers with indistinguishable genotypes. Strong feature overlap can
  leave large uncertainty even for well-mixed draws. Performance on a
  whole-genome panel needs separate validation.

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
    "genotypes.txt";
    method="BayesC",
    separator=',',
    quality_control=false,
    annotations=annotations,
)

model = build_model("y1 = intercept + genotypes")

output = runMCMC(
    model,
    phenotypes;
    chain_length=2000,
    burnin=500,
    output_samples_frequency=10,
)
```

The returned output includes an annotation-coefficient table:

```julia
output["annotation coefficients genotypes"]
```

The first row is the automatically added intercept, followed by `Annotation_1`,
`Annotation_2`, and so on.

## Multi-Trait Method

Two-trait annotated BayesC is documented separately because it has a
different prior structure, startup `Pi` rules, sampler selection, and runtime
restrictions than the original single-trait method.

See [Multi-Trait Annotated BayesC](multitrait_annotated_bayesc.md) for:

- the 4-state prior over `00`, `10`, `01`, `11`
- the 3-step tree annotation model
- dense 2-trait examples
- `multi_trait_sampler=:auto|:I|:II`
- output interpretation for the joint `pi_<geno>` summary

## Dense Example with `fast_blocks`

Annotated BayesC also works with the dense block sampler:

```julia
output = runMCMC(
    model,
    phenotypes;
    chain_length=6000,
    burnin=500,
    output_samples_frequency=10,
    fast_blocks=true,
)
```

This example fits the **single-trait** model. See [Multi-Trait Annotated BayesC](multitrait_annotated_bayesc.md) for two-trait block configurations.
The block sampler retains the annotation-driven `π_j` updates.
JWAS rescales the outer `chain_length` in block mode, so the nominal `chain_length` should be chosen large enough that the effective post-scaling chain is still longer than `burnin`.
You can also provide explicit block starts, for example `fast_blocks=[1, 501, 975]`.
With the default `independent_blocks=false`, this is the exact sequential block sweep.
Set `independent_blocks=true` only when you intentionally want the approximate independent-block mode for block-level thread parallelism.
For block-update details, see [Fast-block Gibbs sampling](block_bayesc.md).

## Packed example

Prepare a packed file for **single-trait** annotated BayesC using the same raw marker order as the annotations.

```julia
using JWAS, CSV, DataFrames

prepare_packed_genotypes(
    "genotypes.txt";
    output_prefix="annotated_panel",
    separator=',',
    header=true,
    quality_control=false,
    center=true,
)

annotations = [
    0.0 1.0
    1.0 0.0
    1.0 1.0
    0.0 0.0
    0.5 0.5
]

genotypes = get_genotypes(
    "annotated_panel";
    method="BayesC",
    storage=:packed,
    annotations=annotations,
)

phenotypes = DataFrame(
    ID=copy(genotypes.obsID),
    y1=Float32[1.1, -0.3, 0.8, -0.9, 0.5, -0.1, 0.2],
)

model = build_model("y1 = intercept + genotypes")

output = runMCMC(
    model,
    phenotypes;
    chain_length=2000,
    burnin=500,
    output_samples_frequency=10,
    outputEBV=false,
    output_heritability=false,
)
close(model)
close(genotypes)
```

For this single-trait example, packed BayesC requires the following settings.
For two traits, see [Multi-Trait Annotated BayesC](multitrait_annotated_bayesc.md).

- unit residual weights only
- `double_precision=false`
- phenotype IDs must exactly match genotype IDs in the same order
- the packed files must include the original marker mapping saved by `prepare_packed_genotypes`

Use the CPU default or load Metal and set `compute=:metal` for Apple GPU
acceleration. JWAS updates the annotation model on the CPU.
See [Genotype storage and computation](genotype_storage.md) for both workflows.

## Practical Notes

- JWAS bounds probabilities away from zero and one when computing the intercept.
  The first annotation update follows the first marker sweep.
- Annotation rows are defined on the raw marker order, not the post-QC marker order.
- If QC drops markers, JWAS drops the corresponding annotation rows before adding the intercept column.

## Equivalence With Multi-Class BayesC

For non-overlapping categorical annotations, Annotated BayesC assigns one
exclusion probability to each annotation class. This section states when that
single annotated model is equivalent to a multi-class representation that splits
the marker matrix by class.

Write the single annotated model as:

```math
y = Xb + M\alpha + e, \qquad e \sim N(0, \sigma_e^2 I).
```

For marker `j`:

```math
\alpha_j = \delta_j \beta_j,
```

where `δ_j = 0` excludes marker `j` and `δ_j = 1` includes marker `j`. The
nonzero marker effect has the BayesC prior:

```math
\beta_j \mid \sigma_\alpha^2 \sim N(0, \sigma_\alpha^2).
```

With one-hot categorical annotations, marker `j` belongs to exactly one class
`c(j) ∈ {1, ..., K}`:

```math
A_{jc} =
\begin{cases}
1, & c = c(j),\\
0, & c \ne c(j),
\end{cases}
\qquad
\sum_{c=1}^K A_{jc} = 1.
```

The annotated probit model then reduces to one class-level inclusion probability:

```math
\Pr(\delta_j = 1 \mid c(j)=c) = \Phi(\theta_c),
```

or, using the BayesC exclusion probability,

```math
\pi_j = \pi_{c(j)}, \qquad \pi_c = 1 - \Phi(\theta_c).
```

A multi-class representation splits the full marker matrix into class-specific
blocks:

```math
M = [M_1 \; M_2 \; \cdots \; M_K],
```

and writes the model as:

```math
y = Xb + M_1\alpha_1 + M_2\alpha_2 + \cdots + M_K\alpha_K + e.
```

The two likelihoods are the same when:

```math
\alpha = [\alpha_1^\top \; \alpha_2^\top \; \cdots \; \alpha_K^\top]^\top
```

and each marker appears in exactly one class block. The priors are equivalent
when both formulations use:

```math
\delta_j \mid \pi_{c(j)} \sim \mathrm{Bernoulli}(1 - \pi_{c(j)}),
```

```math
\beta_j \mid \sigma_\alpha^2 \sim N(0, \sigma_\alpha^2).
```

Thus, class membership changes the exclusion probability `π_c`, but does not
change the marker-effect variance. A multi-class model with separate
class-specific marker-effect variances,

```math
\beta_j \mid c(j)=c, \sigma_{\alpha,c}^2 \sim N(0, \sigma_{\alpha,c}^2),
```

is a different model unless the annotated model is also extended to use the same
class-specific variances.

For one-hot annotations, both formulations can have one `π_c` per class. They
are fully equivalent only if they also use the same parameterization and update
for `π_c`. Current Annotated BayesC uses the probit parameterization:

```math
\pi_c = 1 - \Phi(\theta_c).
```

A multi-class model that instead updates each class probability directly with a
BayesC-style Beta update,

```math
\pi_c \sim \mathrm{Beta}(a_c, b_c),
```

```math
\pi_c \mid \delta \sim \mathrm{Beta}(a_c + N_{0c}, b_c + N_{1c}),
```

where `N_{0c}` and `N_{1c}` are the excluded and included marker counts in class
`c`, is not the same prior model as the probit annotation model. It becomes
equivalent only if Annotated BayesC is changed to use the same direct
class-specific Beta update, or if the multi-class model is changed to use the
same probit-generated class probabilities as Annotated BayesC.
