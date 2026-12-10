# Packed BayesA, BayesB, and BayesR implementation

## Production paths

- `get_genotypes(...; storage=:stream)` accepts `method="BayesA"`, `"BayesB"`, or `"BayesR"`. `runMCMC` selects CPU or Metal with `packed_compute` and uses ordinary sweeps or sequential fast blocks according to `fast_blocks`.
- BayesA uses the BayesB conditional with fixed zero exclusion probability. The BayesABC packed routes accept the per-marker variances of BayesA and BayesB.
- The dense ordinary, dense sequential fast, packed CPU, and packed Metal BayesR routes share the four-class conditional. The standard class-summary, variance, mixture-prior, and single-trait annotation updates run in the common MCMC loop.
- Ordinary CPU BayesR decodes one marker into a Float32 buffer. Packed blocks reuse the existing tile and Gram machinery. Metal decodes tiles and computes projections and residual changes on the GPU. The host samples the ordered marker effects and updates the within-block scores.
- BayesR fast blocks make one update sweep through each block during burn-in and block-width sweeps afterward. BayesA and BayesB use block-width sweeps throughout.
- Packed methods can use the same `packed_gram_cache` file when the genotype data, centering, and block boundaries match. Packed models keep an empty dense genotype matrix. The dense BayesA/B/R fast-block memory check also counts their copied genotype blocks.

## Verification

- The package regression exercises irregular block widths, a partial hard-call byte, mean imputation, nonzero starting effects, estimated priors and variances, and annotation-specific class probabilities. It pairs same-seed dense and packed runs by normalized marker ID and checks class and inclusion frequencies. Metal runs are opt-in through `RUN_METAL_TESTS=true`.
- A separate seeded test compared the refactored dense BayesR conditionals against the previous source. The ordinary and sequential fast schedulers preserved effects, classes, residuals, and the next RNG draw across Float32 and Float64 fixtures, weighted data, and shared and marker-specific priors.
- The production benchmark and reproduction commands are in [the 50,000 × 50,000 report](../../benchmarks/reports/2026-12-09-packed-bayesa-bayesb-bayesr/README.md).
