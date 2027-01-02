# Annotated BayesC comparisons

## Longer synthetic runs

This historical comparison explicitly enables both `staged_proposals` and
`local_exchanges` to reproduce the full v3.8.0 sampler. New calls with
`better_mixing=true` alone use centered HMC without either additional move.

Use one separate process and output directory per seed. From the root of the
checkout, run the following with a locally installed project environment.

```bash
for seed in 132001 132002 132003 132004
do
  julia --project=. --startup-file=no -t1 benchmarks/better_mixing/fit.jl "runs/c$seed" "$seed"
done
python3 benchmarks/better_mixing/diagnostics.py runs/c13200{1,2,3,4} > runs/diagnostics.tsv
julia --project=. --startup-file=no test/extended/better_mixing_exact.jl
```

The optional Python diagnostics require NumPy and SciPy. They read only the
synthetic benchmark format and exit with a nonzero code on a failed check.
The four processes share the same generated phenotype, 155 observations,
392 markers and 36 binary features, including a near duplicate. Each fit uses
500 burn-in and 24,000 retained outer passes. A third argument to `fit.jl`
can shorten the run for a smoke test. See the [benchmark](../reports/2026-12-30-better-mixing.md)
for the convergence criteria and limitations. The exact test exercises a
separate four-SNP target with known residual variance.

To exercise the automatic prior, append `--automatic` to each `fit.jl` call
and choose a fresh output directory for each chain. This omits the
annotation sampler argument. JWAS uses a standard Normal intercept and
an inverse-gamma prior with shape 3 and scale 0.08 on the shared slope
variance. The diagnostic script checks the reported prior and includes
the estimated variance as a 42nd quantity. It also accepts historical
automatic runs with shape 1 and scale 1, for which the MCSE of the mean
is descriptive. All four chains must use the same prior. The fixed-SD
benchmark changes both the intercept prior and the variance specification.
See the [comparison of automatic priors](../reports/2026-12-31-annotation-variance-prior.md)
for the four-chain results and compatibility checks.

## Legacy compatibility

This directory contains a synthetic public-API regression test. It requires two independent JWAS source checkouts with their environments installed, the same Julia binary and BLAS settings for both, and Python 3. Run from here. Use fresh output directories each time.

```bash
export JBIN=/path/to/julia
./run.sh release /path/to/release-project release_run > release_run.log 2>&1
./run.sh candidate /path/to/feature-project candidate_run > candidate_run.log 2>&1
python3 compare.py release_run candidate_run
```

The release process loads only the original code. The feature process runs both omitted and explicit false calls with fresh models and matched seeds. The release reference used here is v3.6.0 at `aaf089b7973ae69d70444a7dda7d6e1b697f204b`. All fits run offline with one Julia thread and one BLAS thread. To use a separate pre-populated depot, set `JULIA_DEPOT_PATH` before running.

Each case uses 129 synthetic animals and 401 shuffled numeric and string marker IDs, with one duplicated genotype column and one missing call. Each arm uses the same two seeds, 3179 and 86137. Each run has 48 iterations or 48 effective outer passes, 12 discarded for burn-in, 18 parameter draws and either 12 marker draws or marker traces disabled. Ordered fast blocks have width 16. This checks reproducibility of existing behavior. The short chains serve no inference or convergence purpose.

| Case | Genotypes | Blocks | Annotations | Marker draw format |
|---|---|---|---|---|
| BayesC | Packed | 16 | Binary | Text |
| BayesC | Packed | Off | Binary | Off |
| BayesC | Dense | Off | Mixed binary and continuous | Text |
| BayesC | Packed | 16 | None | Binary |
| BayesC | Dense | Off | None | Text |
| BayesR | Packed | 16 | Binary | Off |
| BayesB | Packed | 16 | None | Text |
| RR-BLUP | Dense | 16 | None | Off |

Before comparisons, the checker requires identical synthetic input files. It normalizes each marker ID, checks uniqueness and full marker-set equality and joins each trait's marker results against the original 401 marker IDs. It checks every field on each joined row, then checks filenames and SHA-256 hashes of all output files including MCMC metadata and traces. It also compares the exact ordered trace plan with value types, the returned result keys and the first four UInt64 random draws immediately following each fit. Outputs `summary.tsv`, `sha256.tsv` and `marker_comparison.tsv` appear in the candidate output directory if all assertions hold.

The optional `state.jl` script creates a serialized synthetic legacy annotation record on the old branch and reloads it on the new branch. It checks type identity, all field names and declared types, and the design, predictions and coefficients on that object. Run only against a trusted local fixture using the same Julia version. This tests the annotation struct and makes no assumption that serialized models are generally portable across versions.

```bash
"$JBIN" --project=/path/to/release-project --startup-file=no -t 1 state.jl release release_run
"$JBIN" --project=/path/to/feature-project --startup-file=no -t 1 state.jl candidate release_run
```
