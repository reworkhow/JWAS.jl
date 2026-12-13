# Independent JWAS model initialization

## Changes

- **#190** — The joint probability conversion computes marginal and pairwise inclusion masses before dividing. With no joint mass and zero target covariance, the affected entry starts at zero. Inconsistent targets and undefined marginals raise errors. A supplied marker covariance bypasses conversion and must still be positive definite.
- **#191** — Annotated two-trait BayesC maps the supplied probabilities to three conditional probit intercepts. Zero slopes give all markers the same initial predictors. The initialization and subsequent updates use the same probability reconstruction. Endpoint probabilities are bounded at machine precision and an unused singleton split starts at 0.5. The default remains effectively all shared.
- **#192** — Starting values are checked during conversion to the selected precision. A failure identifies the affected location parameter or SNP. The initial mixture indicators and latent marker effects must represent the supplied starts. BayesR uses a supported nonzero class when the supplied effect is nonzero, preferring the largest supported scale.
- **#193** — Each build creates private model terms from the loaded input. The genotype matrix and annotation design are shared read-only. Each packed term owns its file position and decode buffer, and checks that its handle refers to the original data file. A new build from a retired generation requires reloading the source. Current benchmark scripts and reproduction checks now inspect fitted model terms.

## Compatibility

Build a fresh model per chain. Use the returned results for posterior summaries or inspect `only(model.M).α` for the last sampled effects in a one-term model. The original genotype input remains available with its original configuration. `close(model)` and `close(geno)` release the corresponding packed readers independently. The existing alignment and precision options still control additional dense allocations. This change does not implement rerunning a previously sampled model object.

The default probability decision in #169 and disabled imputation in #194 remain separate.

## Verification

The tests ran on an Apple M2 Ultra with Julia 1.12.3. The tracked Julia 1.11 manifest could not load MbedTLS on this installation, so the root suite used a temporary version-specific Julia 1.12 manifest with the same project. Metal tests loaded the checkout and the optional extension in a separate environment. No tracked dependency files changed.

- The full suite passed all 6,020 checks with `julia --project=. --startup-file=no test/runtests.jl`.
- The independent-model suite passed 1,485 checks on four Julia threads with Metal enabled. It compared two seeds against freshly loaded controls by trait and normalized marker ID, tested single- and two-trait models with and without annotations, and exercised ordinary sweeps, sequential blocks and Gram cache reuse. Simultaneous CPU fits and independent packed readers matched their serial controls.
- The separate Metal regression suite passed 2,455 checks covering CPU and GPU paths, including packed Bayesian samplers, fast blocks, annotations and binary traces.
- The simulated omics integration suite passed all 83 checks.
- The documentation build succeeded. Deployment was skipped.
- The dense memory and packed Metal benchmark drivers passed small production smoke tests. The [model construction memory check](../../benchmarks/reports/2026-12-13-model-initialization.md) confirmed one shared 204.8 MB matrix and about 0.43 MB of allocations per additional build on 50,000 individuals and 1,024 SNPs. This check covers setup only.

Test counts refer to separate runs with overlapping coverage.
