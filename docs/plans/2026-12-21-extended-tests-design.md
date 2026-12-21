# Dedicated extended tests for JWAS (#218)

## Scheduling

Remove the repeated long-test step from routine CI. Use a separate, read-only
GitHub Actions workflow on Monday at 09:17 UTC, on manual dispatch and for
release preparation. JWAS versions change in the root Project.toml before
tagging or registration. Cover pull requests to master and pushes to master
touching that file, including direct version bumps. Exercise changes to the
extended workflow and its runner during review. A release maintainer checks
the candidate revision before publishing. The workflow does not publish.

## Test selection

Dispatch RUN_LONG_TESTS=true before any ordinary test setup or cleanup.
Reuse the independent fixed-prior posterior and multi-chain panel from #210.
Use separate Julia processes for the reference and each panel configuration
to keep peak memory comparable. Test ordinary and sequential fast blocks
with dense and packed CPU. Make Metal opt-in on a suitable local Mac.
Keep the short regression checks in the ordinary suite.

## Failure handling and evidence

Run serially. Check exact keys, nonempty coverage, seeds, schedules,
diagnostics, elapsed time, process RAM and file budgets. Preserve a progress
log and the statistical and resource tables even after a failure. Keep raw
chains in private temporary storage. Enforce a time limit shorter than the
job timeout to allow diagnostics to upload. Fail the job on failed assertions,
empty results, child process errors or timeouts.

Verify locally with an actual extended run, deliberately failing cases,
the ordinary suite and a documentation build. Review the workflow on a
pull request and verify the published workflow after checks pass.
