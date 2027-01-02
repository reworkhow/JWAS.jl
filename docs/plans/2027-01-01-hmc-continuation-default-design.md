# Final checkpoints and extra outer iterations

A completed eligible packed BayesC HMC run should leave one private, complete
checkpoint in its actual JWAS output directory. Save again at the end of a
continuation, in the new directory. A positive checkpoint frequency opts into
periodic replacement of that file. Explicit paths and a way to opt out should
remain available. Leave unsupported methods and output configurations alone.

For an extension, a user should be able to rebuild the model on the same data,
supply the previous file to `resume_from`, and request `additional_iterations`
in outer passes. Store the completed pass, original burn-in, thinning and block
width in a small versioned header. Validate the full state and compatibility
before the next transition. Keep the existing cumulative schedule interface
and support existing v1 files with that interface. Do not silently mix an
additional length with a cumulative target.

Check an uninterrupted fit against two separate Julia processes with 500
burn-in passes, 4,000 retained draws, then 4,000 additional passes at width
210. Also cover thinning, periodic saves, opting out, invalid combinations,
and independent output folders. Use synthetic fixtures only.
