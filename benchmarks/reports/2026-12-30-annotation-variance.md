# Common annotation slope variance in the opt-in sampler

## Numerical reference

The [four-marker test](../../test/extended/better_mixing_exact.jl) enumerates all 16 marker support patterns, with two identical genotype columns across local windows. It integrates out the effects and, for an estimated common variance, uses the marginal Student t distribution with two degrees of freedom for the single slope. The phenotype residual variance and mean are fixed for this kernel test.

With each prior, each of four seeds used 1,000 warm-up and 50,000 retained passes. Both prior settings passed all 21 checks per setting under Julia 1.13.5 on Apple silicon and Julia 1.12.1 on Linux. In the estimated case the largest absolute support probability error over individual chains was 0.006535. The largest discrepancy in the six summary statistics was 0.02247. Both staged branches accepted and rejected proposals. The slope variance was held fixed during each staged transition.

## Regression checks

Two full runs of the [synthetic benchmark](../better_mixing/fit.jl) used seeds 132001 and 132002, with 500 warm-up and 24,000 retained passes each. The data comprise 155 observations, 392 SNPs and 36 features. The slope SD was fixed at 0.2. On Julia 1.13.5, each run reproduced the original fixed-SD annotation, marker variance and residual variance traces byte for byte. The tuning tables, move summaries and sample metadata matched. The 392 unique normalized marker IDs matched in both directions and the keyed marker estimates were identical.

These checks test the sampling target and compatibility. Real-data convergence requires independent chains for each fit.
