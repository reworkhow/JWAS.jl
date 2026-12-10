# Single-trait BayesL and RR-BLUP fast-block implementation

- Select the packed genotype backend with `get_genotypes(...; storage=:stream)`. Choose `packed_compute=:cpu` or `:metal` at `runMCMC`. All three backends support ordinary sweeps and sequential `fast_blocks` for single-trait BayesL and RR-BLUP.
- The Gaussian conditional uses the common RR-BLUP variance or BayesL's local shrinkage scale for each marker. Each marker remains active. BayesL's scale update and both models' variance updates run between outer passes.
- Each fast block initializes the residual projection, visits its markers in order once per SNP in the block, and applies the combined residual change. Dense fast blocks reuse views of the genotype matrix. Packed CPU and Metal accept the same reusable `packed_gram_cache` file for a matching panel and block layout.
- Packed fits retain the existing Float32, ID-order, and unit-weight constraints. Dense Gaussian fast blocks also support weighted residuals. The new fast-block paths require one genotype term and sequential updates.
- Package tests pair same-seed dense and packed results by marker ID and check output counts and included markers. A weighted Float64 test compares single-SNP fast blocks with ordinary sweeps, which visit the same markers in the same order.

The [50,000 × 50,000 benchmark](../../benchmarks/reports/2026-12-09-packed-bayesl-rrblup/README.md) records runtime, peak RAM, disk usage, and marker and held-out score comparisons.
