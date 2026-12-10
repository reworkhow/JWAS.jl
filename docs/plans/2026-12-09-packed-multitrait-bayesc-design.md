# Packed multi-trait BayesC design

Extend disk-backed, two-bit genotypes to unconstrained multi-trait BayesC on CPU
and Apple Metal. Support ordinary marker sweeps and sequential fast blocks.
Reuse the existing two-trait annotation model and its four joint inclusion
states. Unannotated fits can use the existing global state prior, including
models with more than two traits.

Keep the normal BayesC sampling order, covariance model, missing-phenotype
updates, and output. Each packed marker update uses the current projection
for every trait, the marker norm, the genetic and residual covariance matrices,
and the current joint inclusion prior. CPU and Metal use the same ordered host
draw. Metal decodes genotype tiles and runs residual projections and updates
on the GPU. With ordinary updates, visit each marker once per sweep. With
fast blocks, repeat each block according to the dense sampler's block width.

Decode one marker at a time for ordinary CPU sweeps. For fast blocks, reuse the
existing decoded tile, Gram cache format, and file validation. For Metal,
bound the decoded tile and residual buffers and include them in the memory
check before allocation. Keep the existing streaming limits for aligned
training rows, Float32, one genotype term, and unit observation weights.
Dense multi-trait and existing single-trait paths retain their entry points.

Compare dense and packed production fits on a small seeded synthetic dataset.
Exercise both samplers, annotations, asymmetric missing phenotypes, all four
CPU and Metal modes, starting effects, and cache reuse. Align marker summaries
by trait and marker ID before calculating agreement. Use a bounded benchmark
fixture and suppress files containing individual marker-effect draws to limit
RAM and temporary disk use.
