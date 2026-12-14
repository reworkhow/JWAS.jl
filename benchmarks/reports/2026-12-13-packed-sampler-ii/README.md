# Packed multi-trait BayesC sampler II (#206)

On the Apple M2 Ultra, reducing each candidate state to one precision factorization sped up these packed CPU fits by 1.32× to 3.17×. The larger gains occurred when each marker had more candidate states.

| Traits | Pi support | States | Before (s) | After (s) | Speedup | Before (MiB allocated) | After (MiB allocated) |
|---:|:---|---:|---:|---:|---:|---:|---:|
| 2 | Full | 4 | 0.2088 | 0.1158 | 1.80× | 358.7 | 60.5 |
| 2 | Restricted | 2 | 0.1410 | 0.1018 | 1.38× | 209.0 | 59.9 |
| 4 | Full | 16 | 0.7851 | 0.2475 | 3.17× | 2131.4 | 98.7 |
| 4 | Restricted | 2 | 0.2071 | 0.1567 | 1.32× | 348.5 | 94.4 |

Each entry is the median across three measured seeds (106, 207, 308) after one warm-up (17) per case. Speedups divide the unrounded median times. Julia's `@timed` counts cumulative bytes allocated over a fit. Peak RAM was not measured. Raw timings, allocations and garbage collection times are in [before.csv](before.csv) and [after.csv](after.csv).

## Scope

- Julia 1.12.3 on macOS, one Julia thread and one BLAS thread.
- 128 individuals, 512 SNPs, 64 ordinary sweeps with 8 burn-in sweeps and output every 4 sweeps. Genotypes are random 0/1/2 calls from data seed 206. Each trait has one simulated marker signal plus independent noise.
- Packed CPU BayesC with `multi_trait_sampler=:II`, fixed marker and residual covariances, and fixed uniform Pi. Full support uses every inclusion pattern. Restricted support allows all traits together or none.
- The timed call is production `runMCMC`, including model setup inside that call and summary output. Input generation, packing, `get_genotypes`, `build_model` and an explicit garbage collection before the fit are excluded.
- These short runs measure computation on a small dataset. They cannot establish posterior convergence or predict speedups for a million SNPs, Metal or fast blocks.

The independent test in [test_packed_sampler_ii.jl](../../../test/unit/test_packed_sampler_ii.jl) checks state weights and seeded draws against a marginal Gaussian calculation, including nearly singular covariances and a case where direct determinants overflow. The [existing regression](../../../test/unit/test_packed_multitrait_bayesc.jl) compares packed and dense fits by trait and marker ID with both update schedules.

## Reproduction

Run from the repository root with Julia 1.12. Both snapshots use the same project and locally resolved dependencies. Only the packed sampler file changes relative to `9903577f`. The measured file's Git blob is `ae53a528b4e4c93ef5709704b37e94c2b25d832a`.

```sh
set -eu
work=$(mktemp -d)
mkdir "$work/before"
git archive 9903577f Project.toml src ext | tar -xf - -C "$work/before"
if test -f Manifest-v1.12.toml; then
    cp Manifest-v1.12.toml "$work/before/"
fi
julia --project="$work/before" --startup-file=no -e 'using Pkg; Pkg.instantiate()'
cp -R "$work/before" "$work/after"
file=src/1.JWAS/src/markers/packed_multitrait_bayesc.jl
blob=ae53a528b4e4c93ef5709704b37e94c2b25d832a
if test "$(git hash-object "$file")" = "$blob"; then
    cp "$file" "$work/after/$file"
else
    git cat-file blob "$blob" > "$work/after/$file"
fi
for revision in before after; do
    OPENBLAS_NUM_THREADS=1 julia --threads=1 --project="$work/$revision" --startup-file=no \
        benchmarks/reports/2026-12-13-packed-sampler-ii/benchmark.jl "$work/$revision.csv"
    cat "$work/$revision.csv"
done
```
