# Fast-block Gibbs sampling

Use `fast_blocks` in `runMCMC` to update markers in groups. JWAS reuses
the cross-products of markers within each block for several updates,
then updates the full residual once when leaving the block. This is the
default sequential schedule. It generalizes the
[BayesR3 method](https://www.nature.com/articles/s42003-022-03624-1)
to several marker models.

## Chain length and saved draws

**Check the number of saved draws before a long run.** One actual
MCMC pass visits every block once. Automatic and fixed block sizes
reduce the number of passes to account for repeated updates inside
each block. Both `burnin` and `output_samples_frequency` count actual
passes.

For example, suppose a panel has 50,000 individuals and 1,000,000 SNPs
after quality control. Use the automatic block size and retain a draw
on every pass after burn-in.

```julia
out = runMCMC(model, phenotypes; fast_blocks=true,
              chain_length=100_000, burnin=100)
```

Before sampling, JWAS prints the schedule.

```text
Fast-block Gibbs sampling
Block size                          223 (automatic)
Number of blocks                               4485
Block schedule                           Sequential
Requested chain length                       100000
Actual MCMC passes                              448
Burn-in passes                                  100
Post-burn-in passes                             348
Output sampling frequency                         1
Saved posterior draws                           348
Actual MCMC passes = floor(100000 / 223) = 448
Burn-in and output sampling frequency count actual MCMC passes.
```

JWAS rounds down the square root of 50,000 to get a width of 223.
The last of the 4,485 blocks contains 68 SNPs. After discarding 100
of the 448 passes, JWAS has 348 passes left. The number of draws is
`div(passes - burnin, output_samples_frequency)`.

When you omit `output_samples_frequency`, JWAS uses
`max(1, div(passes - burnin, 1000))` for all fast-block schedules,
including explicit block starts. Here the interval is 1, so JWAS retains
all **348 draws**. Setting `output_samples_frequency=100` explicitly
would retain only **3 draws**, at passes 200, 300 and 400.

JWAS warns when a fast-block schedule retains 1 to 9 draws, even if
`printout_model_info=false` hides the schedule. It rejects a schedule
with no draws. Reduce the interval to save more often or increase
`chain_length` to run more passes.

The count refers to draws used for posterior summaries. You can save
[marker-effect traces less frequently](workflow.md#Posterior-draws-and-marker-traces)
without changing that count. For memory requirements, see
[Memory Usage](memory_usage.md).

## Configuration and Supported Paths

For the same example with `chain_length=100_000`, the choice of block
boundaries determines how many passes JWAS runs.

| `fast_blocks` | Grouping | Actual MCMC passes |
| --- | --- | --- |
| `false` (default) | Ordinary marker sweep | 100,000 |
| `true` | Automatic width of 223 | 448 |
| `200` | Fixed width of 200 | 500 |
| `collect(1:200:1_000_000)` | Explicit starts every 200 SNPs | 100,000 |

Automatic and numeric widths must create at least two blocks. For
**explicit starts**, JWAS uses `chain_length` directly as the number of
passes, even when the supplied blocks have equal widths. The screen
shows `Block boundaries` and `User-defined starts`. The separate random
regression sampler also uses the requested chain length directly.

### User-defined unequal blocks

To define blocks from linkage disequilibrium (LD) or other genomic
information, supply the **first marker index** of each block in the
marker order after filtering. Start at 1 and use strictly increasing
indices within the panel. The last block ends at the last marker.
Convert physical coordinates to indices before passing them to JWAS.

For a separate panel with 2,000 SNPs, the following four blocks cover
markers 1–500, 501–974, 975–1,599 and 1,600–2,000.

```julia
ld_starts = [1, 501, 975, 1600]
out = runMCMC(model, phenotypes; fast_blocks=ld_starts,
              chain_length=500, burnin=100, output_samples_frequency=1)
```

By default, the next block sees the residual updated by the previous
block. On supported dense models, adding `independent_blocks=true`
selects an approximate schedule in which all blocks use the residual
from the start of the pass. This changes the sampler even with one
Julia thread. See [Exact sequential blocks vs independent blocks](#Exact-Sequential-Blocks-vs-Independent-Blocks)
for the assumptions behind this choice. All
[supported packed models](streaming_genotype_backend.md#Supported-Scope)
use the sequential schedule on CPU or Metal.

### Supported Sampler Paths

- In single-trait dense BayesA/B/C, JWAS calls `BayesABC_block!`.
- In single-trait dense BayesR, JWAS calls `BayesR_block!`.
- Single-trait BayesL and RR-BLUP use the Gaussian conditional in dense and
  packed blocks. BayesL updates its local shrinkage scales between outer passes.
  Use `independent_blocks=false` for these two methods.
- Single-trait annotated BayesC and BayesR use the corresponding dense or packed machinery with marker-specific priors.
- In multi-trait BayesA/B/C with unconstrained marker covariance (`Mi.G.constraint == false`), JWAS calls `MTBayesABC_block!` and honors `multi_trait_sampler=:I`, `:II`, or `:auto`.
- Dense annotated 2-trait BayesC uses the same multi-trait block sampler choices.
- Dense [two-trait BayesR](bayesc_bayesr_comparison.md#Two-trait-BayesR) uses
  `MTBayesR_block!` with unconstrained marker covariance. Both sequential and
  independent blocks use a shared 16-state prior without annotations and
  SNP-specific priors [with annotations](annotated_bayesr.md#Two-trait-fast-blocks).
- In multi-trait BayesA/B/C with `Mi.G.constraint == true`, JWAS uses `megaBayesABC!` (non-block path).

## Reusing packed block cross-products

With packed genotypes and fast blocks, JWAS automatically saves the
within-block cross-products (Gram matrices) on disk. The first fit
computes them. Later fits with the same panel and block boundaries
can load them and skip that work. The matrices still occupy RAM during
sampling. The default has no effect on dense fits or ordinary sweeps.

| `runMCMC` option | When to use it |
| --- | --- |
| `packed_gram_cache=:auto` (default) | Let JWAS choose a file, check free space and reuse compatible matrices |
| `packed_gram_cache=nothing` | Compute in memory on every fit, with no cache reads or writes |
| `packed_gram_cache="cattle.gram"` | Choose a specific file, for example on a scratch disk, and require it to work |

For example, start with the [prepared cattle panel](streaming_genotype_backend.md)
and a phenotype table with matching IDs in genotype order. Build a fresh
model for each fit.

```julia
using JWAS

geno = get_genotypes("cattle", 1.0; method="BayesC", storage=:packed)
model = build_model("trait1 = intercept + geno", 1.0)
out = runMCMC(model, phenotypes;
              compute=:cpu, fast_blocks=true,
              chain_length=100_000, burnin=100, output_samples_frequency=1,
              outputEBV=false, output_heritability=false,
              output_marker_effect_samples=false, seed=314)
close(model)
close(geno)
```

JWAS prints the automatic cache size and path, then reports whether
it built or loaded the cache. Look for a file such as
`cattle.jwas-…/gram/blocks-….gram` next to the packed data. Older flat
panels use a directory named after the data file, such as
`cattle.jgb2.gram.d/`. You can remove unused automatic `.gram` files
between runs. JWAS can rebuild them from the packed panel.

CPU and Metal fits can share a cache across methods, seeds and aligned
phenotypes when the packed file, centering data, marker norms and exact
block boundaries match. JWAS validates the file and checks each Gram
diagonal against the marker's stored sum of squares. Float32 rounding
can differ across devices.

The Float32 matrices require `4 * sum(s_i^2)` bytes for block widths
`s_i`. For a million SNPs at width 223, this is about 0.89 GB in RAM
and another 0.89 GB on disk. A width of 1,000 increases each to 4 GB.
Each distinct layout can create its own file.

If the automatic cache cannot be read or written, JWAS warns and uses
in-memory matrices for that fit. The same applies if the disk budget
cannot cover a new cache after accounting for planned traces on the
same disk. JWAS leaves a damaged file in place. With an explicit path,
an unreadable, damaged or incompatible cache raises an error. Choose a
new path to rebuild it, including for files older than cache format 4.

## Single-Trait BayesC Example: Without Blocks

In the standard BayesC update (`BayesABC!`), each marker `j` is updated one-by-one:

1. Compute conditional posterior terms (`rhs`, `lhs`, `gHat`) from current `yCorr`.
2. Compute marker inclusion probability `probDelta1`.
3. Sample `δ[j]` (include/exclude) and sample/update `β[j]`, `α[j]`.
4. Immediately update `yCorr` using marker column `x_j`.

So `yCorr` is updated every marker.

## Single-Trait BayesC Example: Block Strategy in JWAS

In the block version (`BayesABC_block!`), markers are partitioned into blocks.

### Precomputation (once before MCMC)

For each block `b`, JWAS builds:

- `X_b` (block genotype matrix)
- `X_b'R^{-1}X_b` (`XpRinvX`, block Gram matrix)

`X_b'R^{-1}` is not persisted as a block matrix. Instead, JWAS computes
`X_b'R^{-1}yCorr` on demand into a reusable block workspace vector each outer
iteration.

### Update flow inside each MCMC outer iteration

For each block:

1. Build block RHS once: `XpRinvycorr = X_b'R^{-1} yCorr`.
2. Update markers inside the block using BayesC logic.
3. Instead of touching full `yCorr` each marker, update the block RHS using columns of `X_b'R^{-1}X_b`.
4. After finishing the block, update full `yCorr` once:
   `yCorr += X_b * (α_old_block - α_new_block)`.

### Updates within one pass

BayesC sweeps the markers inside each block as many times as there are
SNPs in that block. In the example above, each full block receives 223
inner sweeps and the final short block receives 68. These updates reuse
the small block Gram matrix. Only the outer passes count toward burn-in
and the output interval.

## Exact Sequential Blocks vs Independent Blocks

The default block sampler composes conditional Gibbs updates in sequence. After
one block finishes, JWAS reconciles that block's effect changes into the global
corrected phenotype / residual before it constructs the right-hand side for the
next block. These steps form the exact sequential blocked schedule for the
implemented model.

This is a different transition schedule from dense marker-by-marker Gibbs: it
groups conditional marker updates by block and can repeat updates within a
block. It does not, however, introduce the frozen-residual approximation
described below. That approximation is selected only by
`independent_blocks=true`.

### Single-Trait View

Let:

- `y*` be the phenotype after non-marker terms are removed
- `X = [X_1, X_2, ..., X_B]` be the marker matrix partitioned into blocks
- `alpha_b` be marker effects in block `b`
- `W` be the diagonal observation-weight matrix represented by `Rinv`

The sequential update for block `b` uses:

```text
s_b = X_b' W (r + X_b alpha_b)
    = X_b' W (y* - sum_{c != b} X_c alpha_c)
```

By contrast, `independent_blocks=true` freezes the global residual at the start
of a marker sweep, so blocks do not see effect changes made by other blocks
during that sweep. This independent-block schedule is exact only when the
off-block weighted genotype crossproducts vanish:

```text
X_b' W X_c = 0  for b != c
```

Under that condition, the off-block terms vanish. For two marker blocks, this is the user's intuition:

```text
x1' W (y - x1 alpha1 - x2 alpha2) = x1' W (y - x1 alpha1)
```

when:

```text
x1' W x2 = 0
```

If the off-block crossproducts are small but not zero,
`independent_blocks=true` is an approximation.

### Multi-Trait View

For multi-trait models, let:

- `Y*` be the matrix of corrected phenotypes after non-marker terms are removed
- `A_b` be the marker-effect matrix for block `b`
- `R^{-1}` be the residual precision matrix among traits

The within-block sampler still uses the existing multi-trait residual covariance logic through `R^{-1}`.
The independent-block assumption is still about genotype-side block leakage:

```text
X_b' W X_c = 0  for b != c
```

So the independent-block approximation:

1. freezes the trait-wise corrected phenotype vectors at the start of the marker sweep;
2. updates each genotype block independently from that frozen state;
3. applies all block effect deltas to the global corrected phenotypes after all blocks finish.

The prior is not changed by this option. Plain and annotated priors keep their existing marker-state logic.

### Server Use

The independent-block path uses Julia threads over blocks. For example,
with eight CPU cores available, start Julia with eight threads.

```bash
export JULIA_NUM_THREADS=8
export OPENBLAS_NUM_THREADS=1
julia --project=.
```

`OPENBLAS_NUM_THREADS=1` avoids oversubscribing the machine with nested BLAS threads while JWAS is already parallelizing over marker blocks.

### Detailed Comparison with BayesR3

Reference paper: BayesR3 (Communications Biology, 2022), DOI: `10.1038/s42003-022-03624-1`.

The tables below are a worked comparison between the original BayesR3 method and the JWAS block BayesC implementation. JWAS also applies this generalized block strategy to BayesR and to the supported annotated paths described above.

For the repeat schedules in this comparison:

- `b` is the nominal block size.
- `s_i` is the realized number of markers in block `i`.
- `r_i` is the number of inner marker-update repeats performed while block `i` is active.

#### Step-by-step correspondence

| BayesR3 paper step | JWAS block BayesC implementation | Status |
| --- | --- | --- |
| Partition markers into blocks | `fast_blocks` builds marker blocks | Same strategy |
| Build per-block RHS \(r_b = V_b'We\) | `block_rhs!(XpRinvycorr, XArray[i], yCorr, Rinv, unit_weights)` | Same strategy |
| Within-block marker update uses current block RHS | BayesC per-marker `rhs/lhs/gHat` from `XpRinvycorr` | Same strategy |
| In-block RHS correction via block Gram column | `BLAS.axpy!(..., view(XpRinvX[i],:,j), XpRinvycorr)` | Same strategy |
| Update residual once on block exit | `yCorr += X_b*(α_old_block-α_new_block)` | Same strategy |

#### What is different

| Topic | BayesR3 paper | JWAS block BayesC | Practical implication |
| --- | --- | --- | --- |
| Marker prior model | BayesR mixture (multiple non-zero normal components plus zero component) | BayesC spike-slab style inclusion (`δ∈{0,1}` for this path) | Same acceleration idea, different posterior model |
| Marker state sampling | Multi-class mixture state | Binary include/exclude state | Not numerically identical to BayesR |
| Inner-repeat schedule | `r_i = b` for every block, including a final block with `s_i < b` | `r_i = s_i` | Short blocks receive fewer repeats; explicit unequal blocks can receive different repeat counts |
| Outer-loop scheduling | Described as a fixed block sweep schedule | For `fast_blocks=true` or numeric `fast_blocks=<block_size>`, JWAS rescales outer `chain_length` by block size; explicit starts keep full-sweep `chain_length` | Compare effective updates and partition semantics, not just outer iterations |
| Scope | BayesR algorithm | JWAS block path is wired to BayesA/B/C and BayesR marker samplers, with multi-trait BayesC honoring sampler I/II dispatch | Strategy reused across Bayesian alphabet members |

#### Scheduling detail (explicit)

Under the original BayesR3 convention, most blocks have `s_i = b`, while the final block may have `s_i < b`. BayesR3 nevertheless uses `r_i = b` for that final short block. Consequently, every SNP effect receives the same number of updates under the paper's chain-length convention.

Current JWAS repeat policies depend on the marker sampler:

- BayesA, BayesB, BayesC, BayesL, RR-BLUP and two-trait BayesR use `r_i = s_i`.
- Single-trait BayesR uses `r_i = 1` during burn-in and `r_i = s_i` afterward.

With fixed-size partitioning, full blocks have `s_i = b`, while a final short block has a smaller repeat count under the JWAS BayesC policy and under the post-burn-in JWAS BayesR policy. Explicit unequal starts can likewise produce different repeat counts among blocks. These scheduling differences do not stop JWAS from using the generalized BayesR3 block strategy: the block RHS, Gram-matrix update, and block-exit residual reconciliation remain the shared computational pattern.

## Algorithm Comparison

| Aspect | Standard BayesC (`BayesABC!`) | Exact block BayesC (`BayesABC_block!`) | Independent blocks (`independent_blocks=true`) |
| --- | --- | --- | --- |
| Update unit | One marker at a time | One block, then markers inside block | One block per thread/chunk, then markers inside block |
| `yCorr` / corrected phenotype updates | Every marker | Once per block, before the next block | Once after all blocks in the sweep finish |
| Inter-block schedule | Fully sequential | Sequential and exact | Parallelizable and approximate unless off-block crossproducts vanish |
| Main per-marker linear algebra size | `nObs` | `block_size` (inside block cache) | `block_size` (inside block cache) |
| Extra precompute | Minimal | `X_b'R^{-1}X_b` for all blocks (RHS computed on demand) | Same block precompute |
| Extra memory | Minimal | Stores block Gram matrices (`XpRinvX`) and block workspaces | Same plus block-local deltas and thread-local buffers |
| Chain behavior | Direct `chain_length` | Fixed-size blocks use inner repeats + outer chain scaling; explicit starts use full sweeps | Same chain semantics as the selected `fast_blocks` partition |

## Computational Complexity

Use the notation:

- `N`: number of records (`nObs`)
- `P`: number of markers (`nMarkers`)
- `b`: nominal block size
- `B = ceil(P/b)`: number of blocks
- `L`: requested chain length

### Standard BayesC (non-block)

- Per MCMC iteration: `O(PN)` (marker-wise dot products and residual updates over `N` records)
- Total over `L` iterations: `O(LPN)`

### JWAS block BayesC (current implementation)

Let block sizes be `s_i` with `sum_i s_i = P`.

Per outer iteration:

- Block RHS construction across all blocks: `O(NP)`
- In-block updates: `O(sum_i s_i^3)` (because `nreps = s_i` and in-block RHS updates are length-`s_i`)
- Residual updates on block exit across all blocks: `O(NP)`

So per outer iteration:

- `O(NP + sum_i s_i^3)`
- With near-uniform blocks (`s_i ≈ b`): `O(NP + P b^2)`

For `fast_blocks=true` or numeric `fast_blocks=<block_size>`, JWAS rescales outer iterations to approximately `m = floor(L/b)`, so the main total cost is:

- `O((L/b) * (NP + P b^2)) = O(LP(N/b + b))`

For explicit `fast_blocks=[...]`, JWAS instead treats one outer iteration as one full sweep over the supplied block starts and does not rescale `chain_length`. The total over `L` requested full sweeps is:

- `O(L * (NP + sum_i s_i^3))`

### JWAS simplified unit-cost proxy example (`N=200,000`, `P=2,000,000`)

Assume `fast_blocks=true`, so JWAS uses `b = floor(sqrt(N)) = 447`.
Then:

- `B = ceil(P/b) = ceil(2,000,000/447) = 4,475` blocks
- Standard BayesC total scaling: `O(LPN) = O(L * 2,000,000 * 200,000)`
- JWAS block BayesC main scaling: `O(LP(N/b + b)) = O(L * 2,000,000 * (200,000/447 + 447))`

For a simplified unit-cost proxy, define `C_standard = LPN` and
`C_block = LP(N/b + b)`. Assigning equal cost to each retained term gives
`C_standard / C_block = N / (N/b + b) ≈ 224`. This proxy omits constants and
kernel-specific costs; it is neither a flop count nor a measured speedup.
Wall-clock performance also depends on memory traffic, BLAS, hardware, and the
workload.

### BayesR3 published empirical runtime fit

BayesR3 uses the same block-strategy family but is a distinct BayesR mixture
implementation with its own repeat schedule. At fixed `N = 41,925`,
`P = 400,000`, and chain length `10,000`, Figure 5 of the BayesR3 paper reports
measured processing time across the tested block sizes and fits processing time
per SNP as proportional to `(N + b)/b = N/b + 1`. This is an empirical fit for
that implementation, data, software libraries and hardware, and those tested
block sizes. It is not an operation-count derivation.

The JWAS operation-count expression above and the BayesR3 empirical fit must
not be compared coefficient by coefficient or interpreted as a software
benchmark comparison between JWAS and BayesR3. Such a comparison would require
both implementations to be timed under a controlled benchmark using aligned
models, chain schedules, data, libraries, and hardware.

## Detailed Resource Model (Current `fast_blocks` Path)

Use:

- `N`: records
- `P`: markers
- `b`: nominal block size
- `s_i`: size of block `i`, `sum_i s_i = P`
- `t`: bytes per floating-point value (`4` for `Float32`, `8` for `Float64`)

### Memory formulas

For dense genotypes, JWAS keeps the following arrays in memory.

- dense `X`: `N*P` values
- block Gram matrices `XpRinvX`: `sum_i s_i^2` values
- marker summary `xpRinvx`: `P` values
- optional `xRinvArray` extra `N*P` for non-unit weights
- small reusable block workspaces (`O(b)`) for RHS and local deltas

Approximate totals:

- Unit weights:
  - `Mem_block_unit ~= t * (N*P + sum_i s_i^2 + P) + O(b*t)`
- Non-unit weights:
  - `Mem_block_nonunit ~= t * (2*N*P + sum_i s_i^2 + P) + O(b*t)`

### Runtime working set

Per block update, active high-volume buffers are:

- `X_b` view (`N x s_i`; no data copy)
- `XpRinvX[i]` (`s_i x s_i`)
- block RHS workspace (`s_i`)
- `yCorr` (`N`)

So peak additional block-local workspace is roughly:

- `O(s_i^2 + s_i + N)` values

### I/O and precompute considerations

For in-memory dense `X`, no out-of-core read is required during MCMC sweeps.
The expensive setup term is building `XpRinvX`:

- precompute cost scales with approximately `O(N * sum_i s_i^2)` (`~O(NPb)` under near-uniform blocks)

This setup can dominate startup time for very large `N,P`, even when per-iteration sampling is fast.

## Worked Large-Scale Example (`N=500,000`, `P=2,000,000`)

Assume `fast_blocks=true`, so `b=floor(sqrt(N))=707`.

- `B = ceil(P/b) = 2,829`
- `sum_i s_i^2 = 1,413,937,788`

Memory-relevant terms:

| Term | Float32 | Float64 |
| --- | ---: | ---: |
| `X` | `~4.00 TB` (`3.64 TiB`) | `~8.00 TB` (`7.28 TiB`) |
| `XpRinvX` | `~5.66 GB` (`5.27 GiB`) | `~11.31 GB` (`10.53 GiB`) |
| `xpRinvx` | `~8.0 MB` | `~16.0 MB` |

So for unit weights, block mode remains dominated by `X`, with `XpRinvX` as the main incremental memory term.

## What To Watch Closely

1. `block_size` choice:
   - too small: less speedup (`N/b` term remains large)
   - too large: `XpRinvX` memory and precompute cost rise (`~P*b` memory and `~NPb` setup trend)
2. Effective chain length:
   - with `fast_blocks=true` or numeric `fast_blocks=<block_size>`, current implementation rescales outer iterations by the nominal block size `b`
   - BayesC and two-trait BayesR use `r_i = s_i` throughout. Single-trait BayesR uses `r_i = 1` during burn-in and `r_i = s_i` afterward.
   - with explicit `fast_blocks=[...]`, one outer iteration is a full sweep over the supplied block starts and `chain_length` is not rescaled
   - compare runs by effective updates, not only outer-iteration count
3. Final short block behavior:
   - a final short block uses its actual width `s_i < b` in the same method-specific repeat rule
4. Independent blocks:
   - exact only when off-block weighted genotype crossproducts vanish
   - otherwise it is an explicit approximation for speed and parallelism
5. Multi-trait block path specifics:
   - BayesC supports sampler I, sampler II and `:auto` for unconstrained covariance. Two-trait BayesR draws each trait's class conditional on the other.
   - extra temporaries (e.g., trait-wise old-alpha handling) can become noticeable at larger trait counts
6. Numerical reproducibility:
   - mathematically equivalent refactors (e.g., in-place BLAS updates) can change floating-point roundoff
   - expect tiny non-bitwise differences, especially in `Float32`
7. Weighting mode:
   - block `XRinvArray` is no longer persisted
   - separate non-unit weighted `xRinvArray` materialization remains a distinct issue
8. Scope constraints:
   - current source notes this fast block option is intended for one genotype category
   - numeric `fast_blocks` should keep `block_size < nMarkers`

## Example: Speed/Memory Tradeoff

Assume:

- `nObs = 5_000`
- `nMarkers = 50_000`
- `block_size = 70` (similar to `sqrt(nObs)`)
- `nBlocks = 715`

Approximate memory (Float32):

| Item | Approx size |
| --- | --- |
| Genotype matrix `X` (`nObs x nMarkers`) | `~953.7 MiB` |
| Extra `XpRinvX` in block mode | `~13.4 MiB` |

Interpretation:

- Block mode can be much faster for large `nObs`, because heavy per-marker operations are shifted to block-level cached operations.
- Block mode uses more memory than non-block mode, mainly from `XpRinvX` (plus small block workspaces).
- Practical speedup is typically below theoretical arithmetic speedup due to random branching, allocation overhead, and BLAS/runtime effects.

## Practical Guidance

1. Start with `fast_blocks=true` for large marker sets and enough RAM.
2. If memory is tight, set a smaller numeric block size (e.g., `32` or `64`) and benchmark.
3. If speed gain is small, try a few block sizes and choose based on wall time + memory headroom.
4. If you have external LD, recombination, IBD, or pedigree-informed blocks, pass them as explicit starts with `fast_blocks=[...]`.
5. Use `independent_blocks=true` only when you intentionally accept the independent-block approximation and want block-level thread parallelism.
