# Packed Metal fast blocks implementation

`runMCMC` accepts sequential fast blocks for single-trait Float32 packed Metal
BayesC. Its existing block schedule chooses the exact widths, repeat counts,
and outer-pass count. The memory precheck accounts for the decoded GPU tile,
packed staging, residual buffers, and the complete host Gram cache.

The Metal extension shares its decoder and projection code with ordinary
packed sweeps. The fast-block workspace stores contiguous full Float32 Gram
columns for all blocks. It applies each draw's effect change to the whole
block projection and sends the net change to the GPU for the residual update.
Block starts, repeat counts, and the Gram layout follow the actual block
widths, including partial blocks.

The sampler resolves genotype fields at entry and passes the concrete
arrays to the inner loop. Julia can specialize the Gibbs visits on the
array types without changing the order of draws.

The cold build decodes contiguous slabs of up to 8,192 individuals and
accumulates native Float32 Metal products. This avoids the large leading
dimension that produced invalid cross-products in the first million-row
pilot. JWAS checks each block for values within the packed dosage bounds
and matches its diagonal to the packed genotype norms before accepting it.
The 223-SNP layout uses a 256-column tile with the original 223-SNP sampler
blocks. Each fit restores the exact packed norms to the diagonal used for
both projection updates and sampler conditionals.

The optional `packed_gram_cache` is a versioned binary file containing the
Gram payload and an input fingerprint. The fingerprint binds the packed file
identity, dimensions, centering means, and ordered block starts. Cache reads
verify the exact file length and SHA-256 payload checksum. Writers close a
temporary file before publishing it with a no-overwrite hard link. Concurrent
builders can reuse the winner. Existing incompatible files are preserved.

The focused Metal regression run passed 88 assertions. It includes seeded
dense parity for irregular blocks, a CPU reference for partial slabs, exact
cache reuse by normalized marker ID, incompatible and damaged cache
rejection, and the ordinary Metal and packed CPU constraints. The cache
helper also passed 17 CPU-only checks covering temporary-file cleanup,
concurrent creation, and source replacement.

The standard Julia suite passed 2,498 assertions. The documentation built
successfully. The [production benchmark](../../benchmarks/reports/2026-12-07-packed-metal-fast-blocks.md)
records the 100,000 chain-length projections and the measured setup and
memory costs.
