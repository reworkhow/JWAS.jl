# Experimental better mixing in annotated BayesC

Tested locally on an Apple M2 Ultra with Julia 1.13.5 and a single Julia
and BLAS thread per fit. The [reproduction instructions](../better_mixing/README.md)
use generated inputs. No external research code or private data are dependencies
of the package or required to run the public benchmarks.

## Release compatibility

Compare release 3.6.0 commit `aaf089b7`, the candidate without the keyword,
and the candidate with `better_mixing=false`. Eight configurations and
two seeds gave 16 independent release comparisons per arm, 48 fits total.
All 176 release files matched byte for byte in each candidate arm. Each
trace plan matched including names, order and types. The result keys and
four subsequent UInt64 RNG draws matched after every fit.

Each case used 129 observations, 401 markers, 48 effective passes, 12
discarded and 18 saved parameter draws. Results for 6,416 marker rows
were joined to their original shuffled marker IDs after normalization,
without duplicates or losses. All fields matched and spot checks confirmed
the joins. A synthetic serialized release annotation record loaded with
the original 16 fields and values. These checks do not guarantee portability
of all serialized objects across Julia versions.

## Posterior correctness

The [four-marker test](../../test/extended/better_mixing_exact.jl) enumerates
16 possible supports with a duplicate genotype across two windows. It
integrates the regression parameters independently and checks the actual
sampler kernels with a known zero phenotype mean and fixed residual variance.
This small internal test uses two-marker windows. Four seeds, 1,000 warm-up
and 50,000 retained passes each gave 21 passing checks. The largest absolute
support probability error was 0.00416 and the largest standardized difference
was 2.60. Separate regular tests check the transformed log density, gradients,
and staged forward and reverse proposal ratios against dense calculations.

## Public runMCMC results with the option enabled

The fixture generates 155 observations, 392 markers and 36 binary features.
It includes identical marker columns, two nearly overlapping features, a missing
call, and a partial final block. Independent seeds 132001 through 132004 share
a single phenotype. Each fit uses 500 adaptation passes and 24,000 retained
passes. Settings are in [fit.jl](../better_mixing/fit.jl).

| Diagnostic across 41 quantities | Worst result | Requirement |
|---|---:|---:|
| Maximum rank-normalized split and folded R-hat | 1.00056 | < 1.01 |
| Minimum bulk ESS | 9,943 | ≥ 400 |
| Minimum tail ESS | 8,706 | ≥ 400 |
| Maximum mean MCSE relative to posterior SD | 1.30% | ≤ 10% |

All 41 passed before rounding. See [individual diagnostics](2026-12-30-better-mixing.tsv).
They cover the probit intercept, 36 slopes, mean inclusion, selected count,
marker variance and residual variance. The common slope SD is fixed. Each
of the three parameter trace files per chain matched the pinned development
prototype byte for byte. Frozen tuning, acceptance totals and keyed marker
summaries also agreed.

The four concurrent candidate fits took 37.2–37.8 seconds each inside
`runMCMC`, including compilation. Peak process RSS was at most 2.2 GiB
including the Julia runtime, input generation and compilation. These timings
come from a small regression fixture on a shared machine. They do not
estimate whole-genome throughput or establish a speedup.

## Interpretation

This supports an opt-in experiment for the documented single-trait, packed
CPU configuration. A user who explicitly supplies a proper probit prior has
changed the model relative to the historical flat intercept. To isolate the
sampler change, keep the same explicit prior and input when toggling the flag.
A precise global posterior estimate need not resolve individual markers in
high linkage disequilibrium. Recheck individual marker probabilities, numerical
stability, chain diagnostics and resources for any new application.
