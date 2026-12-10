# Packed multi-trait BayesC implementation

`runMCMC` dispatches unconstrained multi-trait `storage=:stream` BayesC to
the packed joint sampler. Both Gibbs samplers use the existing joint inclusion
priors, variance updates, missing-residual augmentation, and output files.
Exactly two traits can use marker annotations. Ordinary sweeps visit each
marker once. Sequential fast blocks use the same ordered within-block
repetitions as dense BayesC.

The ordinary CPU path decodes one marker for all traits. The fast CPU path
reuses the packed tile decoder and block Gram cache. Metal decodes each tile
once, projects all trait residuals, and applies their updates on the device.
Marker effects are drawn on the CPU in marker order. Ordinary Metal sweeps
hold the forward Gram entries for the tile layout. Either backend can create
or reuse the same sequential fast-block cache for the same packed input and
block boundaries.

Packed fits use Float32 genotype storage, unit observation weights, exact
genotype and training-row order, and one genotype term. The marker memory
guard includes backend workspaces, trait state, and retained annotations.
Packed inputs retain the existing streaming limits on breeding-value and
heritability output.

The regression suite compares dense and packed in the same sweep mode with
both Gibbs samplers. It covers two annotated traits and three unannotated
traits, QC-filtered markers, imputed calls, missing phenotypes, nonzero starts,
cache interchange, and guard failures. Marker summaries are joined by trait
and marker ID before comparison. Covariance, inclusion probabilities and
annotation coefficients are also compared.

The [Mac Studio benchmark](../../benchmarks/reports/2026-12-09-packed-multitrait-bayesc/README.md)
records fit time, process memory, disk use, and keyed agreement with dense
BayesC for both schedules and both packed backends.
