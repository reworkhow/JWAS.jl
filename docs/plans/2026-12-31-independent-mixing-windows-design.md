# Independent fast blocks and local exchanges in annotated BayesC

## Public behavior

Build on PR #230 at `0109ff3e`. Preserve its IG(3, 0.08) default for the
improved sampler, its explicit prior overrides and its fixed-SD behavior.

Keep ordinary JWAS fits unchanged. For the opt-in better_mixing sampler, expose
better_mixing_window (384 markers) and better_mixing_rounds (8 exchanges per
window). Preserve the 16/384/8 recipe when requested. Allow a positive integer
fast_blocks or the normal automatic square-root rule, including when omitted
with better_mixing enabled. Require ordered blocks and 500 warm-up passes.
Keep the window fixed when the number of records changes. Its default comes
from the earlier marker experiments and is a starting value for benchmarking.
Do not silently resize either partition to make it fit the other.

## Sampler

Define the exchange partitions from the window alone, with a half-window
shift rounded down to a marker. Use the existing interleaved implementation
when both origins align with the Gibbs blocks. For crossing boundaries, do
the exchanges and then a separate ordered Gibbs scan on the original block
grid. Carry the same individual residual through every operation. Only the
last partial Gibbs block uses fewer inner sweeps. Keep the staged path on the
exchange grid. Count extra workspace and cache files, release all buffers, and
record the actual settings. Leave standalone LocalBayesC behavior intact.

## Verification

Verify argument handling, schedules, the two sets of window boundaries,
memory accounting, syntax and the documentation without sampling. Include
regression tests for saved diagnostics, seeded draws, residual consistency,
cache replay and a dense reference for later execution. Defer all model fits,
including synthetic fits, and leave Farm jobs and archived analyses unchanged.
