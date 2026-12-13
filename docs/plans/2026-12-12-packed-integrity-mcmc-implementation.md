# Packed input integrity and MCMC output safety

## Publication and cache identity

Both packed converters now prepare a complete private directory. A short
publication lock serializes writers at the manifest swap. The loader verifies
SHA-256 digests on open handles and retries once if a newer generation was
published during the read. Only the previous managed generation owned by
the same prefix is eligible for cleanup. Legacy flat files remain readable
with their original validation. A hard process kill can leave a lock or
unpublished files. Recovery instructions are in the streaming backend manual.

The version 4 CPU and Metal Gram cache header includes the hash of the marker
norms. Fresh and cached Gram diagonals must agree with the norms within the
existing Float32 tolerances before JWAS sets the diagonal used in sampling.
Use a fresh cache path to regenerate older formats. A rejected cache is
preserved for inspection.

## Sampling and storage

JWAS resolves the effective sampler passes and checks the number of retained
draws before creating results. `output["MCMC metadata"]` and `MCMC_metadata.txt`
provide both counts plus the marker trace count and disk estimates.

`marker_trace_frequency` counts passes after burn-in independently of the
posterior summary interval. By default the intervals are equal. SEM requires
equal intervals. A marker-effect estimate of 1 GiB or more requires an
explicit choice. The default disk budget is 80% of free space. JWAS checks
space before creating the output folder, after workspace setup and during
sampling. The check includes the SNP-specific variance and probability files
that follow the summary interval. Text estimates depend on numeric precision.
Users should budget separately for other outputs. Runtime errors close the
sample streams and may leave partial traces on disk.

## Verification

- Interrupted conversions, same-size replacements, legacy loading, manifest
  integrity, simulated competing writers and active readers were tested on
  small panels. Two concurrent readers completed 2,000 coherent loads during
  24 successive replacements in a separate three-thread stress test.
- CPU and Metal cache tests cover cross-backend reuse, an altered norm,
  a checksum-valid incorrect diagonal and incompatible block boundaries.
- Schedule tests check invalid and one-draw boundaries, explicit starts,
  automatic and numeric block widths and random regression pass counts.
- A two-trait, 20-SNP test at two seeds checked all 40 unique trait and
  marker keys. Estimates, standard deviations and inclusion frequencies
  were identical when writing 10, 5 and 0 marker-effect draws.
- An isolated process supplied synthetic free-space readings to `runMCMC`.
  Ordinary and annotated BayesC, BayesA and BayesB stopped before the 65th
  draw on low space. With sufficient space the same fits saved all 70 draws.
  No large genotype matrix or disk-filling operation was required.
