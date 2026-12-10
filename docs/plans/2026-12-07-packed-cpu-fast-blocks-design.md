# Packed CPU fast blocks

## Interface

Enable sequential fast blocks in single-trait Float32 packed BayesC with
`runMCMC(...; packed_compute=:cpu, fast_blocks=true, packed_gram_cache=path)`.
Use the same block boundaries, unit residual weights, Gibbs order, and
outer-pass rules as dense and packed Metal fast blocks. A cache path is
optional. Retain the ordinary packed CPU and Metal entry points.

## Workspace and cache

Read and decode one packed block at a time. Use CPU threads for independent
decoding and BLAS for Gram products, the block projection, and the net
residual update. Revisit markers in serial Gibbs order within each block.
Keep the current decoded tile and the full within-block Float32 Gram
columns in host RAM. Include the packed staging bytes, tile, projection,
effect changes and Gram matrices in the memory guard.

Move the persistent Gram reader and writer into JWAS so both backends use
the same validated format. A cache stores the centered genotypes' cross-products
for its exact block layout. Reuse existing version-three Metal caches on the
same packed input. Separately computed Float32 cross-products can differ
through rounding. Compare the two samplers on the same saved Gram payload.

## Verification and timing

Verify dense parity, seeded cache replay, irregular blocks, validation and
memory bounds, and shared cache reuse where Metal is available. Benchmark
the production `runMCMC` path using the same full-width synthetic fixtures,
seeds, priors, storage, and hardware as the packed Metal benchmark. Measure
CPU passes and peak memory at both shapes, and project the observed per-pass
time to the 448 and 100 outer passes selected by `chain_length=100_000`.
Measure CPU cold cache construction separately from reuse. Use a pilot if
necessary to estimate a full-size cold build, and label its width and assumptions.
