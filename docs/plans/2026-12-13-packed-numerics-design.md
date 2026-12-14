# Packed genotype calculations and posterior summaries

## Scope

- #205. Count hard calls exactly during both packed preparation modes. Calculate squared norms in Float64 using the same centered or imputed values that the Float32 decoder emits. Preserve the on-disk layout and check QC, missing data and almost constant SNPs.
- #206. For packed multi-trait BayesC sampler II, factor each state's precision once, compute the Gaussian weight by a solve and a log determinant, and transform the random vector only for the selected state. Check analytic conditionals, existing seeded comparisons, time and allocations.
- #207. Accumulate central moments in place with Float64 summaries and use the existing population variance denominator. Check identical draws, small differences, ordinary draws and the memory cost for a million markers. Keep the sampler precision and output columns.
- #208. Demonstrate separate location and marker starts after filtering a marker in a two-trait analysis and test the example.
- #209. Evaluate a bounded, contiguous CPU decoder and ordered within-tile updates against the production packed multi-trait BayesC sweep. Keep the ordinary one-visit schedule and the existing default. Check projections, residuals, marker summaries by ID, run time, memory and effective samples per hour over multiple seeds. Distinguish file-backed reads from cached reads and avoid oversized data.

## Verification

Run focused regressions, the integration-enabled Julia suite, documentation build and available Metal checks. Store measurements in benchmarks/reports. The separate independent posterior study and CI work in #210 and #218 are deferred.
