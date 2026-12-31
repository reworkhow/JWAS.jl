# Automatic probit prior in annotated BayesC

The short call with `better_mixing=true` and no `annotation_sampler` uses
`BayesCProbit()` for this fit. The public API tests reproduce the explicit
configuration's seeded draws. On the synthetic panel, some quantities
still have low tail effective sample sizes after 96,000 retained passes.

## Four-chain check

The [fixture](../better_mixing/fit.jl) uses a single synthetic phenotype,
155 animals, 392 SNPs and 36 binary annotations. It includes overlapping
annotations, a duplicated genotype column and a partial last block.
The raw probit intercept has a standard Normal prior. The shared slope
variance has an inverse-gamma(1, 1) prior. The probit error variance is one.
The first marker sweep starts at 1% inclusion. Prior mean inclusion is
50% by symmetry. Neither value fixes subsequent inclusion probabilities.

| Retained passes per chain | Passing | Highest R̂ | Lowest bulk ESS | Lowest tail ESS | Highest MCSE/SD |
|---:|---:|---:|---:|---:|---:|
| 24,000 | 31/42 | 1.01990 | 277.3 | 162.9 | 10.33% |
| 96,000 | 39/42 | 1.00573 | 676.1 | 376.0 | 5.35% |

The [parameter table](2026-12-30-automatic-bayesc-probit.tsv) uses unrounded
split rank and folded R̂ below 1.01, bulk and tail ESS each at least 400
and mean MCSE at most 10% of sample SD. Treat mean MCSE as descriptive
where heavy tails can invalidate moment assumptions. Inspect medians,
quantiles and rank diagnostics.

At 24,000 passes, ten slopes and their common variance missed at least
one threshold. At 96,000 all 36 slopes passed. The common variance, mean
inclusion and selected count still missed the tail ESS threshold, with
376.0, 388.2 and 383.5 effective draws, respectively. These are two lengths
of the same four chains. The three parameter traces matched byte for byte
over their shared prefix. The earlier [fixed-SD benchmark](2026-12-30-better-mixing.md)
also uses a different intercept prior. The comparison cannot isolate the
effect of estimating one variance or establish a general run length.

### Reproduction

Use the v3.7.0 checkout for this historical comparison. Later versions
change the automatic prior for the common annotation slope variance.
Run from the package root with Julia 1.13.5, one thread per process,
one BLAS thread, NumPy and SciPy. These runs used Apple silicon and
500 discarded outer passes per chain. Choose a fresh output directory.
The [diagnostic script](../better_mixing/diagnostics.py) returns status 1
after writing the table when any quantity misses a threshold.

```bash
for draws in 24000 96000
do
  root="runs/automatic-$draws"
  for seed in 132001 132002 132003 132004
  do
    julia --project=. --startup-file=no -t1 benchmarks/better_mixing/fit.jl \
      "$root/c$seed" "$seed" "$draws" --automatic
  done
  python3 benchmarks/better_mixing/diagnostics.py "$root"/c13200{1,2,3,4} > "$root/diagnostics.tsv"
done
```

## Numerical reference and compatibility

The [four-SNP reference](../../test/extended/better_mixing_exact.jl) checks
all 16 marker supports and posterior summaries against numerical integration.
Each of three prior configurations passed 21 of 21 checks. For the standard
Normal intercept with estimated variance, the largest absolute discrepancy
in any support probability across four seeds was 0.00618 or less.

The [legacy comparison](../better_mixing/README.md) used commit `0affd1b0`
as the reference. Across eight cases and two seeds, omitted and explicit
false calls matched all 176 files per configuration, all 6,416 keyed marker
comparisons, trace plans and subsequent random draws. Two fixed-SD fits
with 24,000 retained draws also reproduced the earlier coefficient, marker
variance and residual variance traces, tuning and proposal counts. Their
392 normalized marker IDs matched one to one in each fit and all keyed
marker summaries agreed.
