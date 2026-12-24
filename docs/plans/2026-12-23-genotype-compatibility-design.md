# Genotype compatibility and fast-block usability

## Dense genotype handling

For #177 restore non-mutating direct matrix imports for every method.
Convert supported numeric matrices to the requested precision. Keep
`copy_genotypes=false` as an explicit, matching-precision opt-in to
in-place preparation. Preserve CSV, DataFrame and packed file behavior.

For #178 default to `shared_genotypes=:auto`. For eligible dense BayesC
models select training and prediction rows separately. Reuse whole
matrices or contiguous views when possible, and use normal ID alignment
for irregular, reordered or repeated records. Preserve explicit strict
sharing and copying options. Retain existing model and precision checks
and account for any retained backing matrices in the memory guard.

## Fast blocks

Keep chain length, burn-in, sampling intervals and independent blocks
unchanged. Before sampling show block size or boundaries, number of
blocks, sequential or independent schedule, requested chain length,
actual full passes, burn-in, output interval and saved draws. Explain
the arithmetic and warn for very few retained draws.

## Packed Gram caching

For packed fast blocks default to `packed_gram_cache=:auto` on CPU and
Metal. Resolve compatible files by dataset and exact block layout in a
managed cache location, validate them on read, and reuse them across
compatible fits. Publish atomically even under concurrent writers.
Check disk space and gracefully fall back to in-memory computation on
automatic cache failures. Preserve `nothing` for no persistence and
explicit path behavior including strict integrity errors. Leave ordinary
sweeps and dense fits unaffected by the automatic default.

## Release checks

Keep the storage guide focused on dense CPU, packed CPU and Apple GPU.
Explain the sampling display and automatic Gram caching in the fast-block
manual and Julia help. Test production fits and edge cases, build the
manual and verify the GitHub release on master. Include the previously
verified packed naming changes in the same release.
