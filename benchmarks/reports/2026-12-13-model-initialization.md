# Memory check for two BayesC models sharing one genotype panel

On an Apple M2 Ultra with Julia 1.12.3, two models built from a single
50,000 × 1,024 Float32 panel shared one 204,800,000-byte genotype matrix.
After warm-up, each additional `build_model` call allocated 430,192 bytes
in each of five trials for each prior specification. The models had
independent marker covariance settings and joint probability dictionaries.

This measures Julia allocations during model construction. A chain also
allocates sampler workspaces and outputs. The check uses an in-memory panel
with no disk-backed matrix and does not estimate peak RAM during sampling.

## Reproduction

Run in the JWAS project. The covariance stored at construction depends on
whether the input is a genomic or marker covariance.

```julia
using JWAS, Random

function check_panel(n, p)
    panel = rand(MersenneTwister(193), Float32[0, 1, 2], n, p)
    for explicit in (false, true)
        global reuse_panel = get_genotypes(panel, [1.0 0.1; 0.1 1.0];
            method="BayesC", G_is_marker_variance=explicit,
            Pi=Dict([0,0]=>0.7, [0,1]=>0.1, [1,0]=>0.1, [1,1]=>0.1),
            quality_control=false, center=false)
        build() = build_model("y1 = intercept + reuse_panel; y2 = intercept + reuse_panel",
                              [1.0 0.0; 0.0 1.0])
        a = only(build().M)
        allocations = [@allocated(build()) for _ in 1:5]
        b = only(build().M)
        @assert a.genotypes === b.genotypes === reuse_panel.genotypes === panel
        @assert a.G !== b.G && a.π !== b.π
        key = explicit ? :G : :genetic_variance
        @assert getproperty(a, key).val !== getproperty(b, key).val
        @show explicit sizeof(panel) allocations
    end
end

check_panel(50_000, 1_024)
```
