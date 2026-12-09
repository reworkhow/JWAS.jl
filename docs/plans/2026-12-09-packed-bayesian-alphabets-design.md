# Packed BayesA, BayesB, and BayesR design

## Scope

Extend the existing `storage=:stream` interface to single-trait Float32 BayesA, BayesB, and BayesR with `packed_compute=:cpu` or `:metal`, using ordinary sweeps or sequential fast blocks. Preserve aligned phenotype IDs, unit weights, one genotype term, and the existing packed model restrictions. Preserve single-trait annotations where the model supports them. The dense interfaces and the existing packed BayesC behavior remain available.

## Implementation

- Keep BayesA as BayesB with fixed zero exclusion probability. Reuse the binary BayesABC conditionals for A and B with their per-marker variance vectors.
- Add a shared four-class BayesR marker draw for the packed samplers, using the same class prior, posterior class weights, and state updates as the dense sampler. Reuse the existing outer-level Pi, annotation, variance, and class-summary updates.
- Use the existing one-marker CPU decoder for ordinary BayesR, and reuse the packed tile, residual projection, and Gram workspaces for CPU and Metal block paths. Metal provides genotype decoding and linear algebra while the ordered conditional draws run on the host.
- Preserve the BayesR fast-block schedule, including one update pass within each block during burn-in and block-width repeats after burn-in. The existing genotype- and layout-keyed Gram format can be shared across methods and backends.
- Keep memory accounting tied to the allocated tile and Gram storage. Packed runs must retain an empty dense genotype matrix.

## Verification

Exercise the four packed routes for each method through `get_genotypes` and `runMCMC`. Test same-schedule dense and packed parity on small fixtures, variance/Pi and class outputs, missing calls and partial blocks, and reusable caches. Test annotation-aware BayesR on the supported single-trait routes. Keep Metal tests opt-in.

Regenerate the same 50,000-individual × 50,000-SNP synthetic fixture from seed `20261207` and reuse its phenotype generator. Use multiple seeds and document chain settings. Validate keyed results and report timing, RAM, and disk. Keep native whole-marker draw files suppressed for the resource benchmark, use a single shared packed input and Gram cache, and limit dense reference fits to one at a time with pressure and free-disk checks.
