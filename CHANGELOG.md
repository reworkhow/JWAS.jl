# Changelog

All notable changes to this project are documented in this file.

## Unreleased

- **Continue a packed HMC BayesC chain.** Supported runs now save a complete
  `checkpoint.jwas` in their output folder at completion. In `runMCMC`,
  supply `resume_from` and `additional_iterations=4_000` to run 4,000 more
  outer passes with the saved schedule. A positive `checkpoint_frequency`
  enables periodic saves. Set `checkpoint_file=nothing` to disable saving.
  Version 1 checkpoints still support a cumulative `chain_length` target.

- **Changed default for opt-in annotated BayesC.** `better_mixing=true`
  now updates the centered probit intercept by slice sampling and all
  annotation slopes jointly by Hamiltonian Monte Carlo (HMC), with the
  usual ordered marker sweep. `better_mixing=false` is unchanged.
- To reproduce the v3.8.0 sampler, pass both `staged_proposals=true` and
  `local_exchanges=true` to `runMCMC` alongside `better_mixing=true`.
  Each move is optional. JWAS logs one informational message per fit when
  either is enabled. Both add work per pass and neither has demonstrated a
  general reduction in time to convergence. `better_mixing_window` requires
  either move, `better_mixing_rounds` requires Local, and only Staged
  requires 500 or more burn-in passes for adaptation.
  See [Annotated BayesC](docs/src/manual/annotated_bayesc.md).

## v3.8.0 — 2026-12-31

- Base the default fast-block output interval on complete outer passes
  remaining after burn-in. This can retain more posterior draws and write
  larger trace files. Set `marker_trace_frequency` to save marker effects
  less often. Explicit intervals and ordinary sampling are unchanged.

- Make the local exchange window and round count configurable independently
  of the Gibbs block size. With `better_mixing=true`, the defaults are
  `better_mixing_window=384` and `better_mixing_rounds=8`. Omitting
  `fast_blocks` with mixing enabled selects the automatic block size.
  Set `fast_blocks=16` to retain the previous mixing schedule.

- For single-trait annotated BayesC, `better_mixing=true` now defaults to
  inverse-gamma(3, 0.08) on the shared annotation slope variance. To retain
  the v3.7.0 prior, pass
  `annotation_sampler=BayesCProbit(slope_variance_prior=(shape=1, scale=1))`
  to `get_genotypes`. Both parameters are configurable. The default
  `better_mixing=false` and fixed `slope_sd` fits keep their existing behavior.
  See [Annotated BayesC](docs/src/manual/annotated_bayesc.md).

## v3.7.0 — 2026-12-30

- Add experimental `better_mixing=true` for single-trait annotated packed
  CPU BayesC with ordered 16-marker blocks. Omitting `annotation_sampler`
  in this mode selects `BayesCProbit()` with a standard Normal intercept
  prior and an estimated shared annotation slope variance. An explicit
  configuration can fix the slope SD or change the intercept prior.
  The default `better_mixing=false` preserves existing behavior.
  See [Annotated BayesC](docs/src/manual/annotated_bayesc.md) for the
  example, supported inputs, warm-up and diagnostics.
- Add optional `BayesCProbit` and `LocalBayesC` configurations, compact
  coefficient traces and separate proposal counts. Existing model calls
  retain their original priors and output schedules.

## v3.6.0 — 2026-12-23

- Use `prepare_packed_genotypes`, `storage=:packed` and `compute=:cpu` or
  `compute=:metal`. The existing names `prepare_streaming_genotypes`,
  `storage=:stream` and `packed_compute` still work. Dense CPU remains
  the default. Existing packed files can be reused without conversion.
  See [Genotype storage and computation](docs/src/manual/genotype_storage.md).
- Preserve the caller's matrix by default in `get_genotypes`, including
  writable memory maps. BayesC again accepts supported integer and floating
  point inputs at either precision. Opt into in-place preparation with
  `copy_genotypes=false` on a matching-precision matrix (#177).
- Default to `shared_genotypes=:auto` in `runMCMC`. Eligible dense BayesC
  fits reuse consecutive rows and copy irregular, reordered or repeated
  selections as needed, separately for training and prediction. Use
  `true` to require sharing or `false` for conventional alignment (#178).
  See [Sharing dense genotypes](docs/src/manual/bayesc_shared_memory.md).
- Show the requested chain length, actual full passes and saved draws
  before fast-block sampling. Warn if only 1 to 9 draws will be retained.
  Chain length, burn-in and independent-block behavior are unchanged.
- Reuse validated within-block Gram matrices automatically across packed
  CPU and Metal fits with the same panel and block boundaries. Automatic
  caching can fall back to memory. Set `packed_gram_cache=nothing` to
  disable disk caching or provide a path for strict validation.
  See [Fast-block Gibbs sampling](docs/src/manual/block_bayesc.md).

## v3.5.0 — 2026-12-23

- Fit two-trait BayesR without annotations using dense genotypes and
  `constraint=false` (#224). JWAS estimates one 16-state mixture across
  markers or holds it fixed with `estimatePi=false`. Ordinary sweeps,
  sequential fast blocks and approximate independent blocks are available.
- Start BayesC and BayesR at 5% inclusion per trait when `Pi` is omitted,
  with or without annotations. In joint models, a marker included for one
  trait has a 75% starting probability of inclusion for any other trait.
  Set `Pi=0.0` explicitly in BayesC to retain the previous all-included start.
- Initialize annotation slopes at zero and each probit intercept from its
  conditional probability. Single-trait BayesR keeps its four-class mixture.
  Two-trait BayesR now uses that mixture for each trait in place of uniform
  probabilities over the 16 pairs.
- Accept a custom 16-state `Pi` in annotated two-trait BayesR (#168).
  The first sweep uses the supplied probabilities. Later sweeps use
  marker-specific probabilities from the seven probits.
- Explain which starting probabilities fail the inclusion checks in
  annotated two-trait BayesC (#170). For incompatible genomic covariance
  and starting `Pi`, report the affected traits, allowable genetic correlation
  and implied marker correlation in BayesC and BayesR (#173).
- Rename internal annotation functions to distinguish sampling the model
  from rebuilding marker probabilities (#174). The public API is unchanged
  by these renames.

**Repeating an older analysis** — Starting `Pi` enters the conversion from
genomic covariance to the marker covariance prior. Check this prior when
using the new defaults. The [BayesC and BayesR guide](docs/src/manual/bayesc_bayesr_comparison.md#marker-covariance)
explains the correlation limits.

## v3.4.0 — 2026-12-21

- Reduce annotation memory use for single-trait and two-trait BayesC and
  BayesR (#171). After marker filtering, `get_genotypes` now defaults to
  `annotation_storage=:auto`. It stores binary features as indices, other
  columns with at most 25% nonzero values as sparse numeric data, and the
  remaining columns as dense Float64 values. Use `annotation_storage=:dense`
  for an explicit Float64 design with an intercept.
- Set `shuffle_annotations=true` in `get_genotypes` to shuffle the slopes
  after the intercept in each nonempty probit regression. The default
  remains fixed order. Output labels and marker order are unchanged.
  See the [annotation benchmarks](benchmarks/reports/2026-12-21-hybrid-annotations/README.md).
- Enable fast blocks for dense annotated two-trait BayesR with unconstrained
  marker covariance (#172). Set `fast_blocks=true` for sequential updates.
  Add `independent_blocks=true` to opt into approximate parallel updates.
  Ordinary sweeps remain the default. See the
  [block benchmarks](benchmarks/reports/2026-12-21-mt-bayesr-fast-blocks/README.md).
- Add automated BayesC posterior, mixing and resource checks for dense
  and packed genotypes (#210, #218).

## v3.3.3 — 2026-12-13

- Reject partially observed training records in multi-trait marker models
  when imputation is disabled. Keep `missing_phenotypes=true` (the default)
  for these records. Structural equation models (SEM) require complete
  training records (#194).
- Use each observation's residual weight when imputing missing traits in
  dense multi-trait analyses. Unit-weight draws are unchanged (#195).
- Reject nonzero `update_priors_frequency` before fitting. Leave this option
  at zero to sample variance components under the specified priors (#197).
- Build SEM causal predictors from the observed parent traits so custom
  location and marker starting values cannot change the fixed design (#202).

Rerun analyses that used partial training records with imputation disabled,
imputed missing traits with non-unit weights, or used nonzero starting
effects for parent traits in an SEM.

## v3.3.2 — 2026-12-13

- Speed up ordinary packed CPU sweeps for all supported single-trait methods
  and both multi-trait BayesC samplers. The shared decoder reads up to 32 SNPs
  at once and preserves the order of marker draws and residual updates (#209).
  See the [50,000 × 50,000 benchmark](benchmarks/reports/2026-12-13-packed-cpu-209/README.md).
- Compute packed SNP statistics from exact genotype counts to avoid losing
  precision for nearly constant markers (#205). **To apply this correction to
  an existing panel**, rebuild it from the original calls. If you use a saved
  Gram cache, select a new `packed_gram_cache` path for the rebuilt panel.
- Use Cholesky solves for packed multi-trait BayesC sampler II to improve
  numerical stability when scoring inclusion patterns (#206).
- Accumulate posterior variances directly for more reliable standard deviations
  in ordinary and random regression models. Float32 fits use an additional
  8 MB per million markers per trait for marker summaries (#207).
- Read quoted sample IDs, marker IDs and genotype calls in CSV input (#204).
- Use each genotype term's name when reading marker traces and writing
  summaries for structural equation models (#203).
- Document how to pass non-marker starting values to `runMCMC` and marker
  starting values to `get_genotypes` after SNP filtering (#208).

## v3.3.1 — 2026-12-13

- Build independent models from one `get_genotypes` input. Each model owns its
  sampler state and, for packed data, its file reader. Read fitted marker
  effects from the results or `only(model.M).α`. The input `geno.α` retains
  its starting values. Call `close(model)` to release a packed reader early (#193).
- Initialize an unidentified marker covariance at zero when the joint inclusion
  probability and target genomic covariance are both zero. Reject conflicting
  targets and check positive definiteness (#190).
- Initialize the three probit intercepts in two-trait annotated BayesC from
  the requested joint probabilities, including finite bounds at the endpoints (#191).
- Check custom location and marker effects at the selected precision before
  sampling. Require compatible starting inclusion states for mixture models (#192).
- Speed up conversion of CSV genotypes that have already passed quality control.
  With `conversion_mode=:lowmem` and `quality_control=false`, JWAS parses each
  genotype call once and groups writes for wide panels.
- Let each Julia version resolve dependencies from `Project.toml` in a fresh
  checkout. This fixes an HTTP loading error on Julia 1.12.

## v3.3.0 — 2026-12-12

- Add optional lossless binary marker-effect traces with automatic per-draw
  encoding, streaming and selected reads, text export and direct GWAS support.
  Set `marker_trace_format=:binary` to enable them. Text remains the default.
- Match window markers by ID and support window GWAS on packed genotypes.
- Correct sliding windows that used markers from the preceding chromosome
  and keep markers at exact window boundaries in both text and binary GWAS.
  If you used sliding windows across chromosomes, rerun GWAS with your saved
  marker draws, original genotypes and map. The correction leaves MCMC
  estimates unchanged.
- See [Saving marker effects in binary](docs/src/manual/binary_marker_effects.md)
  for a runnable example and benchmarks.

## v3.2.1 — 2026-12-12

- Warn and continue without prompting when marker-effect traces are estimated
  at 1 GiB or more. Exceeding the disk budget still stops the fit with an error.

## v3.2.0 — 2026-12-12

### Sampling and model validation

- Correct the single-trait BayesL local-scale conditional. BayesL now samples
  local scales even when the global variance is fixed. Rerun affected analyses.
- Correct Metal Gram products for tall genotype tiles and refresh missing
  phenotypes after multi-trait location updates.
- Check genomic terms across trait equations, select a compatible BayesC
  sampler for the specified inclusion states, and validate annotated two-trait
  BayesC probabilities and state labels.
- Validate covariance inputs at the selected precision and require proper
  priors with finite means for estimated variance components.

### Packed genotypes and MCMC output

- Publish each packed dataset in a single manifest swap and verify SHA-256
  checksums when loading it. Legacy datasets remain readable.
- Check marker norms and Gram diagonals on CPU and Metal. Choose a new
  `packed_gram_cache` path to rebuild an older cache once.
- Reject schedules that retain no draws. Report effective passes, retained
  draws and trace size estimates in `output["MCMC metadata"]`.
- Set `marker_trace_frequency` independently of the posterior summary interval.
  Marker-effect traces estimated at 1 GiB or more require explicit opt-in.
  The default disk budget for marker traces is 80% of available space.

## 2026-11-18

### BayesC no-copy revision

- Infer runMCMC precision from stored genotype terms when double_precision is
  omitted: Float32 selects false and Float64 selects true. Models without
  genotypes retain false; mixed genotype precisions require an explicit choice.
  Explicit true/false behavior and the existing mixed arithmetic are retained.
- Keep BayesC matrix-adoption and shared-view defaults, enabling automatic
  sharing only when the initial matrix matches the requested run precision.
  Explicit sharing still validates precision; mismatched automatic runs retain
  the existing conversion and copying path.
- Check known retained genotype buffers plus the Float64 destination before
  run-time conversion, using the existing memory guard options. Dense estimates
  use the actual stored precision.
- Keep the genotype matrix when all SNPs pass QC; actual SNP removal still
  allocates a filtered matrix. Document mixed precision and the limits of dense
  import and conversion memory checks.

## 2026-10-31

### BayesC memory and residual updates

- Dense BayesC matrix input defaults to adoption and may be modified during
  preprocessing; copy_genotypes=true preserves input or permits conversion.
- Single-/multi-trait BayesC can share contiguous training/prediction/block
  views. Other methods retain upstream copying defaults.
- Ordinary and fast-block BayesC, multi-trait samplers I/II, and sequential/
  independent blocks are supported. Priors and sampling schedules are retained.
- BayesC blocks use one in-place residual path with genotype-typed BLAS
  multipliers. Multi-trait sequential updates copy only the current alpha block
  and do not allocate a residual product workspace. Seeded chains can differ
  from upstream through floating-point rounding.

## 2026-05-01

### Added

- `independent_blocks=true` support for fast-block marker samplers, with the exact sequential fast-block sweep remaining the default (`independent_blocks=false`).
- Explicit marker block starts for `fast_blocks`, including full-sweep chain semantics for user-supplied block partitions.
- Independent-block sampler coverage across single-trait BayesA/B/C, BayesR, annotated BayesC/BayesR, plain multi-trait BayesC, and dense 2-trait annotated BayesC paths.
- Packaged `simulated_annotations` dataset files for annotation-aware examples, including generated genotypes, phenotypes, annotations, truth data, raw genotype input, and the regeneration script.

### Documentation

- Added a dedicated dense 2-trait annotated BayesC manual page covering the 4-state prior, 3-step annotation parameterization, `Pi` validation, sampler selection, output interpretation, and current support restrictions.
- Refreshed annotated BayesC/BayesR and streaming genotype guidance to distinguish dense, fast-block, and streaming workflows.
- Documented the support boundary between exact sequential `fast_blocks` sweeps and approximate `independent_blocks=true` block-level parallelism.

## 2026-02-26

### Added

- Low-memory, out-of-core streaming conversion for genotype text files in `prepare_streaming_genotypes`, including staged spool + transpose flow and disk guard checks.
- `conversion_mode` support for `:lowmem`, `:dense`, and `:auto` conversion paths.
- `auto_dense_max_bytes` threshold for automatic conversion-path selection.
- Unit coverage for low-memory conversion behavior, including dense/lowmem auto selection parity.

### Documentation

- Added usage guidance and examples for `conversion_mode` and `auto_dense_max_bytes`.
- Updated streaming backend and large-data walkthrough docs to reflect the low-memory conversion flow.
