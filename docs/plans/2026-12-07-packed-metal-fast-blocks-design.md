# Packed Metal fast blocks

## Interface

Use `get_genotypes(...; storage=:stream, method="BayesC")` and
`runMCMC(...; packed_compute=:metal, fast_blocks=true, packed_gram_cache=path)`.
The same default width, numeric width, explicit block starts, and outer-pass
rules used by dense fast blocks apply. The new path runs single-trait Float32
BayesC with unit residual weights and sequential blocks. Existing packed CPU
and one-visit Metal behavior stays available through their existing settings.
`packed_gram_cache=nothing` keeps cross-products in memory for the fit. A path
creates a reusable file or loads the compatible file already there.

## Sampler

Reuse the Metal decoder and GPU buffers for one block at a time. Decode the
block, project the current residual against it on the GPU, and run the dense
fast-block number of ordered Gibbs visits on the CPU. After each accepted
effect change, update the entire block projection with the relevant column
of the Gram matrix. Apply the net effect change to the residual on the GPU
before projecting the next block. Each block uses its actual width, including
its diagonal, repeat count, and residual update. Cache full Float32 Gram
matrices in contiguous host memory to keep the CPU updates efficient.

The Gram file holds the ordered within-block cross-products. Cache validation
checks format, file length, payload integrity, the identity of the packed
input and its centering means, and the block boundaries. A cache can be
reused across chains and phenotypes with the same compatible genotypes.
Create it through a temporary file in the destination directory and publish
it atomically. An incompatible or damaged existing file produces a clear
error and is preserved.

## Verification and timing

Test production `runMCMC` entry points for numerical agreement with dense
fast blocks, cache creation and reuse, incompatible inputs, partial blocks,
and existing validation rules. Join marker results by normalized unique ID.
Keep ordinary Metal tests in the verification run.

Benchmark cold Gram construction and warm cache loading separately. Measure
steady outer passes at 50,000 and one million individuals with the closest
feasible SNP widths, capture process peak RSS and Metal workspace size, and
clearly distinguish measured dimensions and passes from projections. With
one million SNPs and `chain_length=100000`, the default block widths give
448 and 100 outer passes, respectively. Document storage limits or bandwidth
assumptions if the full target shape cannot be timed.
