# Extended JWAS tests (#218)

The test entry point selects the extended suite when `RUN_LONG_TESTS=true`.
All other runs use the existing regular suite, with short checks for the new
validators and worker limits. On Ubuntu with stable Julia, CI now runs the
unit and integration tests together once. An integration failure fails CI.

The separate workflow runs weekly, on request, on changes to the extended
suite and during release preparation. Changing the root `Project.toml`
triggers checks on the pull request and on the resulting commit on master.
The maintainer checks the release commit before tagging or registering it.
Manual publication remains independent of Actions.

The runner starts one worker at a time and reuses the BayesC reference and
panel experiments from #210. It validates the complete set of normalized
keys, posterior uncertainty, four seeds, sample counts, mixing and resource
limits. A successful run requires all cases to pass and write a completion
file. Actions keeps the logs and available tables even if a worker fails.
See the [run instructions](../../test/extended/README.md) for the schedules,
thresholds, optional Metal coverage and output files.

## Verification

* On Julia 1.13.5, the CPU run passed 264 comparisons against the exact
  posterior and all four panel configurations. The panel used 16 chains
  across dense and packed CPU, with ordinary sweeps and sequential blocks.
* The 40 focused checks covered missing and duplicate results, invalid
  diagnostics, resource limits, worker failures and timeouts.
* The workflow command was also exercised with a failing process, a timeout,
  an empty successful process and a process that wrote the completion file.
  Only the last passed. All four produced logs.
