# Fast-block output interval

`runMCMC` now leaves omitted intervals unset until the shared schedule has
resolved the block layout and pass count. Fast blocks use
`max(1, div(passes - burnin, 1000))`. The resolved value feeds posterior
summaries, parameter files, metadata and the default marker trace interval
before JWAS estimates disk use. Explicit positive intervals still override
the defaults. The sampler continues to save only at complete passes.

## Verification on Julia 1.13.5

- The schedule tests checked automatic and fixed widths, explicit starts,
  ordinary fits, imputation, random regression, file row counts and a
  separate marker trace interval. With 50,000 individuals and 1,000,000
  markers the schedule alone gave 448 passes and 348 draws for
  `chain_length=100_000` and `burnin=100`.
- Two seeded packed CPU fits with better mixing used 50,000 synthetic
  individuals, 392 markers, a Gibbs width of 223 and an exchange window
  of 384. After 500 burn-in passes out of 900, all 400 annotation rows
  matched the run with `output_samples_frequency=1` exactly.
- The packed Metal fast-block tests ran on an Apple M2 Ultra. A run with
  670 passes and 658 burn-in passes produced 12 residual-variance draws.
- All 164 exact-posterior checks for annotated BayesC passed.
- The full suite with integration tests passed 19,687 checks and the
  run with optional Metal coverage passed 21,326. All five extended
  cases passed, including 264 posterior comparisons. The manual built
  successfully with doctests disabled.
