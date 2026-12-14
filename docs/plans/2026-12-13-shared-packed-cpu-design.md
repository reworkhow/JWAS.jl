# Shared packed CPU decoder for ordinary sweeps (#209)

## Design

Use the packed CPU fast-block decoder for groups of adjacent markers in ordinary sweeps. Share the reading and unpacking code across BayesA, BayesB, BayesC, BayesR, BayesL, RR-BLUP and joint multi-trait BayesC, including supported annotated models. Reuse a bounded workspace per fit and account for its memory. Start with 32 markers per group. Read the final partial group at its true size and support the existing hard calls, centering and missing values.

Preserve the original marker order, conditional code, dot products, immediate residual updates, random draws and output settings. Parallelize only independent genotype decoding on Julia versions with RNG-safe task creation. Ordinary CPU runs require no Gram matrices. Keep the existing fast-block schedule, dense path and Metal dispatch.

## Validation

Exercise single and multiple threads, short and irregular panels, centered and raw genotypes, missing calls and supported priors. Compare production fits with the previous code at commit 18ac94e6 on the same simulated 50,000 × 50,000 packed file with paired seeds. Use normalized trait and marker keys with duplicate and completeness checks. Require exact agreement, including retained draws. Measure wall time and peak memory with bounded RAM and disk use. Run the integration-enabled suite, optional Metal tests and documentation build.
