# Single-trait mixed-model equation scaling

A BayesC pilot with one million individuals found that the location-parameter update could dominate an entire sweep. Julia's sparse fallback for `(X' * Diagonal(w)) * residual` incrementally inserts entries into the wide intermediate matrix. Each insertion can update column pointers for many remaining observations. Even an intercept-only model can incur quadratic work in the number of individuals, including when all residual weights equal one.

The production single-trait sampler now applies the observation weights to the residual vector before multiplying by `X'`. It checks once per chain whether any weights differ from one. Unit weights use `X' * residual` directly. During equation setup, scaling the rows of the sparse design before transposition supplies the same weighted normal equations. The training-row selector also sets a Boolean mask from the selected indices once, then reuses it across model terms. This replaces a scan of the training indices for every row and term.

## Before and after in production BayesC

The A/B runs use the regular packed CPU entry points `get_genotypes(...; storage=:stream)` and `runMCMC` on an Apple M2 Ultra with Julia 1.11.6, eight Julia threads, and four OpenBLAS threads. Both versions fit the same synthetic 200,000-individual, 4,096-SNP fixture, with one intercept and unit observation weights. The sparse and high-inclusion cases use fixed exclusion probabilities of 0.99 and 0.10 and seeds 73 and 314, respectively. A smaller fit warms each process. Each timed fit completes four ordinary sweeps and summarizes markers online, with per-draw marker files, EBV output, and heritability disabled.

| Case | Before, seconds per sweep | After, seconds per sweep | Before, seconds to first completed sweep | After, seconds to first completed sweep |
| --- | ---: | ---: | ---: | ---: |
| Sparse | 3.730 | 0.602 | 15.959 | 0.844 |
| High inclusion | 3.748 | 0.619 | 16.283 | 0.831 |

Steady sweep time averages sweeps 2–4. The first-sweep durations include setup inside `runMCMC`. The changes made steady sweeps 6.1–6.2 times as fast on this fixture.

Each comparison checks the 4,096 expected normalized `Marker_ID` keys, uniqueness, and full join size before comparing values. Sampled keys include `snp1`, `snp2049`, and `snp4096`. All saved marker effect means, posterior standard deviations, and inclusion frequencies match exactly in both comparisons.

## One-million-individual check

With the fix, the benchmark checkout's experimental Metal extension also completed four sweeps on one million individuals and 8,192 SNPs for each prior and seed. The sparse and high-inclusion fits averaged 0.576 and 0.584 s over sweeps 2–4. They completed their first sweep, including setup, in 3.584 and 3.053 s. Each retained all 8,192 expected unique marker IDs and four residual variance draws. This checks the full individual count with a smaller SNP panel.

The isolated Float32 intercept right-hand side at one million rows took 79.34 s with the old expression and a median 0.90 ms across seven calls with the new unit-weight expression. The two results were identical. The removed operation alone represents about 4.6 days at 5,000 repeats in this experiment. This timing excludes the genotype sampler.

## Regression coverage

The benchmark checkout passed all 2,496 checks with the repository manifest, including 48 new assertions for training-row selection and unit and nonunit weights in both precisions. The separate experimental Metal test file passed all 28 checks. An earlier full-suite attempt in the auxiliary Metal environment encountered a Beta-sampling error with its newer Distributions dependency. The full-suite result uses the repository's pinned dependency versions.
