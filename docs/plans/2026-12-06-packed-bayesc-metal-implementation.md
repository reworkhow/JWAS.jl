# Packed BayesC Metal implementation

Set `packed_compute=:metal` in `runMCMC` after loading Metal.jl. `packed_block_size` defaults to 256. The optional extension holds device and host state in one workspace per fit, and the run checks the workspace bytes with the marker-memory guard before allocation.

The implementation stages the packed file into a reusable shared Metal buffer. A GPU kernel decodes a padded Float32 tile with centering and mean-imputation. Metal computes the full tile Gram once during setup. The CPU caches the strictly lower triangle for ordered projection updates, cutting the host cache from about 1.02 GB to 0.51 GB for one million markers in 256-SNP tiles.

Within each sweep, the GPU computes a tile's residual projection. JWAS applies its scalar Gibbs draw to each SNP in order, updating later projections using the cached Gram entries. Metal applies the accumulated tile changes to the residual, which stays on the device between tiles and returns to JWAS before variance and other model updates. GPU rounding can move a draw across its inclusion threshold, so fixed seeds can take different paths on larger inputs.

The automated tests exercise optional selection and compare keyed summaries from ordinary CPU and Metal runs with two seeds, missing calls, nonzero starting effects, odd row counts, and partial tiles. The [benchmark report](../../benchmarks/reports/2026-12-06-packed-bayesc-metal.md) records end-to-end sampling, setup, and memory at the target dimensions.

The 2,448-assertion default suite and 22 GPU assertions passed on Julia 1.11.6. The GPU tests ran on Apple M2 Ultra with Metal.jl 1.13.0. The local documentation build completed successfully.
