# Resuming packed BayesC HMC

The implementation targets the default centered HMC sampler in 8b4b97a9.
`runMCMC` now accepts `checkpoint_file`, `checkpoint_frequency` and
`resume_from`. All three are optional. The supported model is a single
continuous trait with fixed effects and a packed CPU annotated BayesC term.
The ordinary sampler, random effects, staged proposals, local exchanges,
EBV and heritability output and marker effect traces are outside this first
implementation. Unsupported checkpoint configurations fail explicitly.

## State and timing

After a completed pass, JWAS flushes the output streams and writes the current
state to a private file in the destination directory. It checksums that payload
and renames the completed file over the previous checkpoint. The frequency is
in outer passes. A frequency of zero writes only at the planned end. Keep each
chain's file on persistent storage. Use one writer per file and keep the most
recent complete checkpoint when moving between allocations.

On a fresh model, JWAS rebuilds the packed workspace, checks the panel digest,
ordered observations, marker IDs, model terms, fixed-effect design, phenotypes,
priors, annotation groups, schedule and runtime signature, then restores the
corrected residuals, current states, online moments, iteration and random stream.
The sampler reconstructs the probabilities from the same raw coefficients.
The last diagnostic row and posterior means from earlier releases omit state
needed for this operation. The file format uses Julia serialization and is
only for trusted inputs.

The output folder for each segment contains new samples. The posterior means,
variances and HMC attempt counters are cumulative. The `MCMC continuation`
table records the pass range and counts of old and new draws. Deduplicate
a partially written trace against these boundaries on interrupted runs.

## Verification

Julia 1.13.5 on the Mac Studio, using synthetic inputs. The unit tests compare
a single fit to three segments across two seeds with fixed and estimated slope
variance, including boundaries between thinned draws. They reject changed
inputs, settings, unsupported modes and damaged files.

The separate integration test uses a 57-by-227 packed panel with 210 inner
sweeps per full block. Each segment runs in a new Julia process. The reference
has 500 burn-in passes and 8,000 retained draws. The comparison stops after
4,000 retained draws and resumes at outer pass 4,501 with a different supplied
seed. It checks every stored model field, exact annotation and variance traces,
final SNP effects and posterior means joined by marker ID, and the next 1,024
random numbers. Julia's internal counter for seeding new child tasks can differ
between processes. Projection workers use no randomness. The test compares the actual
sampler state and sampling stream. Checkpoint file bytes can differ. Numerical
replay also depends on the CPU, Julia environment and math libraries.

Run the regular suite with `julia --project=. --startup-file=no test/runtests.jl`.
Run the process check separately with
`julia --project=. --startup-file=no test/integration/test_hmc_restart_process.jl`.

The regular suite passed 20,089 checks before the last signature and reporting
refinements. The final implementation passed the expanded 66 focused checks,
20 process checks and the documentation build. A separate test copied the
periodic file at pass 100, resumed at 101 and recovered all 4,000 post-burn-in
draws. The three trace files and subsequent sampling draws matched the
uninterrupted fit. Cattle convergence remains a separate empirical question.
