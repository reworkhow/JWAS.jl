# Annotated two-trait BayesR fast blocks

## Comparison

The [benchmark](../../mt_bayesr_fast_blocks.jl) fits a common simulated panel
of 3,072 individuals and 128 SNPs with dense Float64 genotypes. Each haplotype
copies its preceding allele with probability 0.65 within a block and 0.25
across a boundary, otherwise drawing a fresh allele. Eight markers affect at
least one trait. The model estimates marker and residual covariance matrices
and all seven annotation steps using one binary and one continuous annotation.

We used three seeds (1201–1203) per mode, rotated the run order and warmed up
each mode separately. All runs requested `chain_length=4096`. Each SNP receives
4,096 visits, including 1,024 during burn-in. Blocked runs update annotations,
covariances and intercepts less often because these change once per outer pass.

| Mode | Block width | Outer passes | Burn-in passes | Save every | Draws per chain |
|---|---:|---:|---:|---:|---:|
| Ordinary | 1 | 4,096 | 1,024 | 8 | 384 |
| Sequential | 8 | 512 | 128 | 1 | 384 |
| Independent | 8 | 512 | 128 | 1 | 384 |

The [timings](runs.csv) cover the production `runMCMC` call, including
block setup and summary output. They exclude data generation, genotype
import and model construction. Marker traces and breeding values are
disabled. Allocated bytes measure cumulative Julia allocations during
the call. Peak memory was not measured.

## Results

| Mode | Median seconds | Ordinary time / mode time | Median allocated GB | Residual ESS/s, y1 | Residual ESS/s, y2 |
|---|---:|---:|---:|---:|---:|
| Ordinary | 3.139 | 1.00 | 9.90 | 121 | 118 |
| Sequential | 0.740 | 4.24 | 1.37 | 450 | 517 |
| Independent | 0.666 | 4.71 | 1.55 | 547 | 512 |

The [mixing diagnostics](../../bayesc_mixing.jl) use the retained residual
variance draws across all three chains and their total run time. Split
R-hat for both residual variances ranged from 0.999 to 1.003. These ESS
rates reflect the thinning choices above and apply only to the two
residual variances. The time savings include the fewer outer updates.
Independent blocks use the same initial residuals for all blocks in a
pass, which makes that schedule approximate on this correlated panel.

## Marker comparison

For each seed, we normalized marker IDs to integer SNP indices and
joined on trait and index. Every input and join had exactly the 256
expected unique keys. The [aligned estimates](aligned.csv) include all
768 seed, trait and SNP combinations. We spot-checked both traits at SNPs
3, 10 and 121 for seed 1201. For example, the y1 mean effect for SNP 3
was 0.4845, 0.4819 and 0.4894 in ordinary, sequential and independent
order. SNP 10 had y1 effects of 0, 0.0010 and 0.

| Compared with ordinary | Effect correlation range | Effect RMSE range | Mean absolute inclusion difference |
|---|---:|---:|---:|
| Sequential | 0.99948–0.99997 | 0.00058–0.00217 | 0.56 percentage points |
| Independent | 0.99845–0.99997 | 0.00052–0.00372 | 2.24 percentage points |

Ranges cover all six seed and trait pairs. Inclusion differences average
over all aligned rows. **Inclusion estimates were sensitive to the chain.**
Every inclusion frequency was either 0 or 1 for ordinary seeds 1201
and 1202 and independent seed 1201. Strong effect correlations on this
panel do not establish convergence or posterior equivalence.

## Check against an exact marker posterior

The [reference calculation](../../mt_bayesr_block_reference.jl) isolates
the marker updates. It fixes the 16 probabilities at each SNP, both covariance
matrices and six observation weights. It integrates out the Gaussian effects
for each of the 4,096 possible class assignments across three markers. The
first block contains markers 1 and 2. Marker 3 forms the second block.

We compared each sampler with this exact result in two designs. The first has
zero weighted cross-products between blocks. The second adds 0.6 times the
first genotype column to the third. We averaged 20,000 retained passes after
1,000 burn-in passes for each of three seeds (44, 70 and 71). Each
[join](reference.csv) used six unique trait and marker index pairs. We also
checked the product of each effect in block one with the effect of marker 3
for the same trait, which measures how the markers vary together.

The table shows maximum absolute errors of the three-seed means. Inclusion
errors are in percentage points. The last column compares expected products,
including the contribution from the covariance between effects.

| Blocks | Sampler | Mean effect | Inclusion | Mean product |
|---|---|---:|---:|---:|
| Orthogonal | Ordinary | 0.00147 | 0.287 | 0.00045 |
| Orthogonal | Sequential | 0.00088 | 0.127 | 0.00026 |
| Orthogonal | Independent | 0.00182 | 0.264 | 0.00009 |
| Correlated | Ordinary | 0.00159 | 0.230 | 0.00048 |
| Correlated | Sequential | 0.00085 | 0.129 | 0.00034 |
| Correlated | Independent | 0.00175 | 0.224 | 0.01030 |

Independent blocks gave similar marginal means but a substantially different
cross-block product in the correlated design. Prefer sequential blocks when
correlations extend across boundaries. These small-model checks do not test
the mixing of the annotation or variance updates in the production fits.

## Reproduction

We ran Julia 1.13.5 on an Apple M2 Ultra with two Julia worker threads for
timing and four for the reference check. Both scripts set one BLAS thread.
The production benchmark uses a temporary directory for individual fits.

```sh
julia --project=. --startup-file=no --threads=2 --compiled-modules=existing \
  benchmarks/mt_bayesr_fast_blocks.jl /tmp/jwas-mt-bayesr-fast-blocks
julia --project=. --startup-file=no --threads=4 \
  benchmarks/mt_bayesr_block_reference.jl /tmp/jwas-mt-bayesr-fast-blocks
```
