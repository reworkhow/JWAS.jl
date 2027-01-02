# Restarting an annotated BayesC chain

The first target is the single-trait, continuous, packed CPU BayesC model used for
the whole-genome HMC study. Ordinary runs must keep their existing behavior.
Reporting draws and posterior predictions omit the individual marker states and
cannot serve as restart files.

## Interface

Add optional `checkpoint_file`, `checkpoint_frequency` (outer passes, zero
means final only) and `resume_from` to `runMCMC`. Use the original burn-in and
a larger **cumulative** chain length. Rebuild a fresh model on identical data
with the same block size and sampling frequency. Restore after setup, before
the next pass. Save at completed pass boundaries, including the final pass.
A new output directory contains only the new samples. Posterior summaries
and the iteration count span both segments.

## Correctness

Persist current fixed and marker effects, marker inclusion, variances,
annotation state, corrected residuals, posterior accumulators, sweep counters
and the Julia random stream. Rebuild packed matrices and scratch buffers.
Check model, inputs, ordering, schedule and runtime before restoring.
Keep output-only options separate from the Markov state. Reject unsupported
samplers and corrupt or incompatible files. Store private, versioned files
with an integrity check and same-directory atomic replacement. Accept only
trusted local checkpoints. Do not serialize the genotype panel.

Compare uninterrupted and split production runs on small synthetic inputs,
including a new Julia process, multiple seeds, nontrivial burn-in and thinning,
posterior moments, state, saved draws and subsequent random draws. Include
negative tests. No real-data jobs or changes to an active sampler are needed.
