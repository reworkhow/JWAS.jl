# Default checkpoint and HMC continuation

Base commit `e12737c0`. JWAS now writes `checkpoint.jwas` at the end of
eligible packed HMC runs and extensions. The path follows the actual output
folder, including a suffix if a previous run used the requested name. A
fresh folder keeps the previous segment available. Set `checkpoint_file`
to a private path to choose another destination or to `nothing` to disable
writing. A positive `checkpoint_frequency` adds periodic saves at multiples
of the global outer pass number. The default of zero saves only at the end.

The first fit uses the same restrictions as the original restart feature.
Use a single continuous trait, fixed effects, packed CPU BayesC, ordered
fast blocks and the default HMC updates. Leave local and staged proposals
off. Disable EBVs, heritability and marker-effect traces. Other fits
keep their previous behavior. Explicit requests in unsupported modes fail.

## Extending a chain

Rebuild the same model on identical data and pass `resume_from` with
`additional_iterations`. Each chain has its own checkpoint. Version 2
stores four Int64 values in the checksummed payload for the completed pass,
burn-in, sampling interval and block width. The short call uses them to
compute the new cumulative target and validate the schedule. JWAS verifies
the input signature, checksum and completed pass before sampling. Supplying
both a cumulative length and an increment is an error. Version 1 files remain
readable using the explicit cumulative length and the original settings.

The posterior summary covers all saved draws. Sample traces in the new
folder cover only the new segment. The existing `MCMC continuation` table
records the pass range and both draw counts. Keep these files on persistent
storage for future extensions.

## Checks on the Mac Studio

The focused tests cover default paths, opt-out, periodic saves, supported
settings, conflicting options, changed data and thinning across a boundary.
The separate process test uses 500 warm-up passes and 210 inner sweeps.
Adding 4,000 outer passes to a 4,000-draw run matched the 8,000-draw
reference on synthetic data. The tests check marker summaries by ID,
all annotation and variance traces, model state and subsequent sampling
draws. The initial checkpoint remains unchanged.

The two manual examples ran as written on a synthetic packed panel with
automatic block width. Four chains each produced their own file. Extending
the first produced 4,000 new draws covering passes 4,501–8,500. A prior
version 1 test file at pass 100 resumed with the explicit schedule, reproduced
the original post-burn-in traces and produced a version 2 checkpoint.

With a 500-pass interval, a separate run produced checkpoints at passes
5,000, 5,500, 6,000, 6,500, 7,000, 7,500, 8,000 and 8,500. Resuming a copy
of the first of these with saving disabled reproduced the remaining 3,500
draws. The upstream files and prior segment were preserved.

Julia 1.13.5 on the Mac Studio passed the regular suite (20,137 checks,
including 101 focused restart checks), the separate process test (21 checks)
and the local documentation build. No cattle analyses were run.
