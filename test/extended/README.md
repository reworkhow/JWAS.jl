# Extended JWAS tests

[Extended tests](https://github.com/reworkhow/JWAS.jl/actions/workflows/extended-tests.yml)
runs on Mondays at 09:17 UTC using the latest stable Julia on Ubuntu. Use
**Run workflow** to test another branch or tag. Changes to the extended
workflow, the test dispatcher, this directory, the reference code or the
BayesC benchmark and mixing scripts also trigger the workflow on pull
requests to `master` and pushes to `master`.

## Before a release

The workflow tests changes to the root `Project.toml`, including the version
bump, on the release pull request and again on `master`. Check the result on
the commit you intend to release before tagging, publishing or requesting
registration. If the candidate changed after the bump, run **Extended tests**
on the new revision. The workflow can also be called from another workflow
using `workflow_call`. It does not publish releases or prevent manual tagging.

## Run locally

From the repository root, use the same Julia version for both commands.

```sh
julia --project=. --startup-file=no -e 'using Pkg; Pkg.instantiate()'
RUN_LONG_TESTS=true julia --project=. --startup-file=no test/runtests.jl
```

This flag selects the extended suite alone. The runner prints the location
of a fresh temporary results directory and keeps the reports there.
Set `JWAS_LONG_TEST_DIR` to an empty or new directory to choose where to
save them. On Apple silicon, make Metal.jl available on the Julia load path
and add `RUN_METAL_TESTS=true` to include the GPU cases. Each worker uses
two Julia threads and four BLAS threads. The default local suite and
`RUN_INTEGRATION_TESTS=true` retain their existing test selection.

## What passes

The [BayesC benchmark](../../benchmarks/reports/2026-12-21-bayesc-posterior/README.md)
uses four independently initialized chains with seeds 42611, 59203, 83743 and
90149. The same seeds are used for dense CPU, packed CPU and optional Metal.
The tests cover ordinary sweeps and sequential fast blocks.

* The exact check uses 4,608 outer passes with 512 burn-in passes. Each
  backend has 132 comparisons on complete, partly observed and all-active
  Gaussian examples. The nonconstant quantities must be within six Monte
  Carlo standard errors of the reference, with effective sample size (ESS)
  of at least 400 and split R-hat below 1.05. Fixed inclusion must equal one.
* On the 3,534-individual, 1,000-SNP panel, 1,000 outer passes and 200
  burn-in passes give 800 retained draws per chain. The tests check the
  active SNP count and genetic score for each trait. ESS below 100 or split
  R-hat at or above 1.1 signals a possible mixing problem. These thresholds
  catch severe regressions and do not certify convergence of every parameter.
* The time budget is 30 minutes for all workers together. The monitor samples
  worker RSS and temporary file sizes about once a second on Linux and macOS.
  Limits are 6 GiB per worker and 256 MiB of scratch files. The panel checks
  also use the worker's peak RSS and a 64 MiB output limit per measured fit.
  Sampling can miss transient file spikes. GitHub also stops the command
  after 33 minutes, leaving time to upload logs.

## Read failures

The job summary shows completed cases. GitHub keeps the `extended-tests-*`
artifact for 30 days, including partial results on failure. Start with
`runner.log` and the failed worker's log. `resources.csv` records worker exit
status, elapsed time and sampled peaks. `posterior.csv` contains exact targets
and estimates by trait and normalized marker ID. The `chains_*.csv` and
`mixing_*.csv` files include seeds, settings, timing, peak memory, ESS, Monte
Carlo standard error, ESS per hour and split R-hat. Missing cases, duplicate
keys, invalid metrics, worker failures and timeouts fail the job.
Only a complete, passing run writes `passed.txt`.
