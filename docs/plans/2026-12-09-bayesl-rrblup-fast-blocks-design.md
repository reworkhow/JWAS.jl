# Single-trait BayesL and RR-BLUP fast blocks

## Scope

Add dense sequential fast blocks and packed CPU and Metal ordinary and sequential fast-block sampling for single-trait BayesL and RR-BLUP. Preserve existing dense ordinary samplers, marker priors, and variance updates. The packed routes retain the existing requirements for Float32 genotypes, unit residual weights, and aligned IDs. Annotations and approximate independent blocks are outside the scope of these two samplers.

## Implementation

- Reuse the existing scalar Gaussian conditional for marker effects. RR-BLUP uses one common variance. BayesL uses its sampled marker-specific shrinkage scales. Both keep every marker in the model and use one normal draw per update.
- For fast blocks, project the residual onto the current block, update the projected scores from the saved within-block Gram matrix, and reconcile the residual before visiting the next block. Repeat each block according to its width, as in BayesA/B/C. Use views of the dense genotype matrix and reuse the existing packed tile and Gram cache for CPU and Metal.
- Retain the existing per-pass BayesL scale, residual variance, and marker variance updates. Restrict the new block samplers to single-trait analyses, with explicit validation for unsupported block combinations.

## Verification

Exercise the public API with dense and packed genotypes, irregular and partial blocks, mean-imputed calls, marker and residual variance updates, and nonzero starting effects. Verify seeded ordinary results against the existing sampler and compare matching schedules by marker ID. Measure production runs on the same 50,000 × 50,000 simulated panel with two seeds, one worker at a time, the packed genotype file and reusable cache on disk, and the established host resource limits.
