# Configurable BayesC annotation variance prior

The new automatic prior for a single-trait annotated BayesC fit with
`better_mixing=true` is IG(3, 0.08). We tested the prior update, the
posterior target and reproduction of v3.7.0 outputs separately. All inputs
here are synthetic. The local environment used Julia 1.13.5 on Apple
silicon, with one Julia thread and one BLAS thread per process.

## End-to-end sampler check

We ran the [packed CPU benchmark](../better_mixing/fit.jl) with
`--automatic` on 155 animals, 392 markers and 36 binary features. Each of
four independent chains discarded 500 outer passes, then retained 24,000.
All four reported the same standard Normal intercept and IG(3, 0.08)
variance prior. The table uses unrounded rank-normalized split and folded
R̂ < 1.01, bulk and tail ESS ≥ 400 and mean MCSE ≤ 10% of sample SD.

| Prior | Passed | Largest R̂ | Lowest bulk ESS | Lowest tail ESS | Highest MCSE/SD |
| --- | ---: | ---: | ---: | ---: | ---: |
| [IG(1, 1), previous benchmark](2026-12-30-automatic-bayesc-probit.md) | 31/42 | 1.01990 | 277 | 163 | 10.33% |
| [IG(3, 0.08), new run](2026-12-31-annotation-variance-prior.tsv) | 42/42 | 1.00122 | 4,440 | 3,045 | 2.03% |

The priors define different posterior distributions. These results check
sampling on one simulated panel. They do not establish predictive accuracy
or a universal default across species and traits.

To repeat this check from the package root, choose an unused directory
and use Julia 1.13.5, NumPy and SciPy.

```bash
for seed in 132001 132002 132003 132004
do
    julia --project=. --startup-file=no -t1 benchmarks/better_mixing/fit.jl \
        "runs/ig3/c$seed" "$seed" 24000 --automatic
done
python3 benchmarks/better_mixing/diagnostics.py runs/ig3/c13200{1,2,3,4}
```

## Numerical checks

The [exact test](../../test/extended/better_mixing_exact.jl) integrates
over the distribution of a single annotation slope and enumerates all
16 inclusion patterns in a four-marker example. It compares posterior
moments and support probabilities for seeds 14, 27, 40 and 53. For each
chain it uses 1,000 warm-up passes and 50,000 retained passes. Each of
four configurations passed 21 checks, including fixed SD, two IG(1, 1)
overrides with different intercept priors, and the new default. The
largest absolute support probability error for the new default was 0.00345
or less across the four chains.

The [ordinary sampler tests](../../test/unit/test_bayesc_probit.jl)
compare liability, slice and mean-inclusion updates with independent
quadrature, including a custom IG(2.5, 0.4) prior. The
[packed tests](../../test/unit/test_better_mixing.jl) check that implicit
and explicit priors agree under each mode and that a custom pair changes
the variance draws.

## Reproducibility

The [legacy comparison](../better_mixing/README.md) used v3.7.0
(`44127cce`) as the reference. For eight model settings and two seeds
each, both the omitted flag and explicit `better_mixing=false` reproduced
all 176 output files per arm byte for byte. All 6,416 marker comparisons
joined by marker ID agreed, along with output keys, trace plans and the
random numbers drawn immediately after each fit. The legacy 16-field
`MarkerAnnotations` serialization fixture passed.

For an additional cross-version check we used the 155-animal synthetic
panel with seeds 132001 and 132002, 500 burn-in passes and 80 retained
passes. We compared the old automatic improved fit with the new explicit
IG(1, 1) override, ordinary `BayesCProbit()` across versions, and the
improved fixed-SD fit across versions. All six comparisons reproduced the
draws, marker summaries matched by ID and RNG state. The only differing
field was the measured `setup_seconds` in the local exchange reports.
