# Genotype storage and compute names

Give users three entry points in the manual, dense CPU, packed CPU and
packed Apple GPU. Keep dense CPU as the default. Storage describes the
genotype representation and compute selects the device at fit time.

## Compatibility

- Export `prepare_packed_genotypes` and retain `prepare_streaming_genotypes`
  for the same converter. Preserve the output prefix, its default suffix,
  return value, manifest, file layout and conversion options. Show a named
  prefix that users can reopen in another Julia session.
- Accept `storage=:packed` and `:stream` in `get_genotypes`. Both use
  the existing file reader and internal `:stream` tag. Keep dense inputs,
  matrix ownership, validation and supported model combinations unchanged.
- Accept `compute=:cpu` or `:metal` in `runMCMC` and keep `packed_compute`.
  Accept matching keyword values, reject conflicts before mutating the
  model and preserve CPU as the default. Keep existing Metal requirements.

## Documentation and tests

Describe one-time conversion, file-backed reads, OS caching, and the
distinction between disk size and process memory. Keep advanced sampling
and cache material separate from the introductory storage workflow.
Preserve existing documentation paths and update help and diagnostics.
Leave sampling, fast blocks and cache behavior unchanged.

Test both naming conventions and mixed calls, file reuse, defaults, bad
arguments and fits on CPU and optional Metal. Build the manual and run
the full regular suite with integration coverage.
