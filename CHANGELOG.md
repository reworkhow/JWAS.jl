# Changelog

All notable changes to this project are documented in this file.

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
