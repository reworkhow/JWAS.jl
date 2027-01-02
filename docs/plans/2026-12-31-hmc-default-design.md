# Centered HMC by default for opt-in annotated BayesC

Keep ordinary fits unchanged. With `better_mixing=true`, use the ordered
packed Gibbs sweep, grouped centered probit intercept slice and joint
Hamiltonian slope update. Retain the current prior configuration and traces.
Make `staged_proposals` and `local_exchanges` independent, opt-in Boolean
keywords. Both enabled reproduce the v3.8.0 combination. Issue one informational
log per fit using either optional move. Explain the cost and uncertain
time-to-convergence benefit without promising an improvement.

Use an exchange workspace only for optional moves. The 384-SNP default
window applies to both, and eight rounds apply only to Local. Reject
inapplicable explicit controls before output creation. Preserve the existing
fast-block sizing and prior checks. Keep 500 passes of adaptation specific
to Staged. Record enabled moves and observed counts separately. Retain
the legacy standalone LocalBayesC interface outside better mixing.

Exercise all four combinations on synthetic data, check counts, messages,
input errors, ordinary fits and reproducibility of the full path. Update
historical reproduction calls, user documentation and release notes.
Verify with regular tests and the documentation build.
