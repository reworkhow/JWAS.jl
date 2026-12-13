# Metal trial for packed BayesC

The goal is to measure whether an Apple GPU can reduce ordinary packed BayesC sweep time at 50,000 individuals and 1 million SNPs. The CPU baseline and the faster CPU decoder trial provide comparison points. Sampling should still work from the packed file with bounded decoded storage.

Add an opt-in Metal workspace for the existing single-trait, unit-weight streaming path. Read a contiguous group of packed SNPs into a reusable buffer, decode a centered Float32 tile on the GPU, and cache its within-block Gram matrix on the CPU. Apple unified memory can share the packed staging buffer and small vectors between processors. The file remains the backing store, with steady staging sized by the chosen tile.

For each ordinary sweep, visit each SNP once in input order. Project the current residual into each tile, then use the cached Gram columns to update the projected residual after each draw. Keep the scalar conditional arithmetic and random draws in JWAS on the CPU. Apply the tile's accumulated effect changes to the full residual on the GPU and return the residual to JWAS before its other updates. Float32 reductions can produce different rounding, so verify controlled block updates and compare keyed summaries from more than one seeded run.

Load Metal as an optional Julia extension and keep GPU state local to each run. Report setup and steady sweep time separately, account for Gram and tile storage, and test the production entry point at the target size. Compare to the current CPU path and the byte-wise CPU decoder trial before drawing a speed conclusion.
