# Opt-in better mixing in runMCMC

Build on the private evaluation with production dispatch and a separate workspace
per fit. Keep the default false. Both omission and explicit false must retain
the v3.6.0 algorithms, RNG stream, output and trace metadata for ordinary calls.
Do not change the user's prior, select fast blocks implicitly or install global
method overrides. Keep other explicit experimental options separate.

First support the studied single continuous trait with one packed, centered
CPU BayesC term, ordered 16-marker blocks, binary nonconstant annotations and
an explicit proper intercept and fixed slope prior. Reject conflicting options
and unsupported configurations before sampling. Require 500 warm-up passes
and at least one retained draw. Build a centered grouped HMC workspace, add
eight local exchanges per 384-marker window and choose one staged joint
transition per eligible pass. Learn offsets, scales and selection probabilities
during warm-up and freeze at 500. Return diagnostics only on opt-in.

Compare omitted and false to a clean checkout using multiple seeds and both
ordinary and fast paths. Compare true against the original research driver
on identical inputs, including draws after tuning freezes. Test analytical
targets, state consistency, errors, reproducibility, the full suite and docs.
Record the test scope, computational cost and any unverified claims. Do not
publish data, private hooks or a general convergence guarantee.
