# Packed input integrity and MCMC output safety

This work covers issues #198 through #201. It leaves the statistical model
and the default retention schedule for valid fits unchanged.

## Packed genotype publication

Both converters will stage a complete, uniquely named generation beside its
destination. One atomic manifest replacement will publish the generation.
Readers will validate the referenced payload and sidecars as a set. Existing
legacy datasets will remain readable. Failure tests will exercise interrupted
and concurrent publication using small panels of identical dimensions.

## Fast-block cache

The shared CPU and Metal cache identity will include marker norms. Validate
the diagonal of each newly calculated Gram block against the supplied norms
before accepting the block. Confirm reuse across backends, including a test
where a norm sidecar of unchanged length is replaced.

## Sampling and output

Resolve the effective passes, burn-in and sample count before opening output
files. Invalid schedules must fail before sampling. Include the effective
counts in a one-row result table.

Allow marker traces to be written less frequently than the posterior summaries.
Estimate trace space using the resolved count, marker IDs, number of terms,
traits and numeric precision. Check free space on the output filesystem at
setup and during long writes, and require explicit consent for large default
traces. Keep trace opt-out and the summaries independent. Use small synthetic
disk budgets in tests. No large files are needed for verification.
