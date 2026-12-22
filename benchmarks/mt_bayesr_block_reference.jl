# Check the marker transition against an enumerated conditional posterior.
# The separate mt_bayesr_fast_blocks.jl benchmark runs the full fitted model.
using JWAS, Random, LinearAlgebra, Distributions, DataFrames, CSV, Statistics

const R = [1.0 0.23; 0.23 0.8]
const G = [0.5 -0.16; -0.16 0.4]
const WEIGHTS = [1., 1., 2., 2., 0.5, 0.5]
const PRIORS = let raw = 0.2 .+ rand(MersenneTwister(104), 3, 16)
    raw ./ sum(raw, dims=2)
end
const Y = [0.9 0.6; 0.1 -0.2; 0.5 1.1; -1.0 0.2; 0.4 -1.1; -0.6 0.4]
const KEYS = [:Trait, :Marker_ID]

function exact(X)
    # Stack observations by trait and latent effects by marker, then trait.
    Z = hcat([kron(I(2), X[:, j:j]) for j in 1:3]...)
    V = kron(R, Diagonal(1 ./ WEIGHTS))
    effects, inclusion, products = zeros(6), zeros(6), zeros(6)
    mass = 0.0
    for ids in Iterators.product(1:16, 1:16, 1:16)
        classes = vcat([collect(JWAS.ANNOTATED_BAYESR_MT_STATES[k]) for k in ids]...)
        D = Diagonal(sqrt.(JWAS.BAYESR_GAMMA[classes]))
        C = D * kron(I(3), G) * D
        A = V + Z * C * Z'
        p = prod(PRIORS[j, ids[j]] for j in 1:3) * pdf(MvNormal(Symmetric(A)), vec(Y))
        mu = C * Z' * (A \ vec(Y))
        moment = C - C * Z' * (A \ (Z * C)) + mu * mu'
        mass += p
        effects .+= p .* mu
        inclusion .+= p .* (classes .> 1)
        # Cross-block dependence can change even if the marginal means agree.
        for i in 1:6
            products[i] += p * moment[i, isodd(i) ? 5 : 6]
        end
    end
    return DataFrame([(Trait=mod1(i, 2), Marker_ID=cld(i, 2), exact_effect=effects[i]/mass,
                       exact_inclusion=inclusion[i]/mass, exact_product_snp3=products[i]/mass)
                      for i in 1:6])
end

function empirical(X, mode, seed)
    g = JWAS.GibbsMats(X, WEIGHTS; fast_blocks=[1, 3], use_views=true)
    s = JWAS.mt_bayesr_sweep_state(g.xpRinvx, [zeros(3) for _ in 1:2], [ones(Int, 3) for _ in 1:2],
                                  [zeros(3) for _ in 1:2], R, G, PRIORS, JWAS.BAYESR_GAMMA)
    residuals = [Y[:, t] for t in 1:2]
    effects, inclusion, products = zeros(3, 2), zeros(3, 2), zeros(3, 2)
    burnin, retained = 1000, 20_000
    Random.seed!(seed)
    for i in 1:(burnin + retained)
        if mode == :ordinary
            JWAS.MTBayesR!(g.xArray, g.xRinvArray, g.xpRinvx, residuals, s.beta, s.delta,
                           s.alpha, R, G, PRIORS, JWAS.BAYESR_GAMMA)
        else
            JWAS.mt_bayesr_block_sweep!(s, g.XArray, g.XpRinvX, residuals, WEIGHTS, mode == :independent)
        end
        i <= burnin && continue
        for t in 1:2, j in 1:3
            effects[j, t] += s.alpha[t][j]
            inclusion[j, t] += s.delta[t][j] > 1
            products[j, t] += s.alpha[t][j] * s.alpha[t][3]
        end
    end
    @assert all(isapprox(residuals[t], Y[:, t] - X * s.alpha[t]; atol=1e-10) for t in 1:2)
    return DataFrame([(Trait=t, Marker_ID=j, effect=effects[j, t]/retained,
                       inclusion=inclusion[j, t]/retained, product_snp3=products[j, t]/retained)
                      for j in 1:3 for t in 1:2])
end

function check_keys!(df)
    # Both calculations use one-based integer SNP indices.
    df.Marker_ID = [parse(Int, strip(string(id), ['"', Char(39)])) for id in df.Marker_ID]
    @assert nrow(df) == 6 && !any(nonunique(df, KEYS))
    @assert Set(zip(df.Trait, df.Marker_ID)) == Set((t, j) for t in 1:2 for j in 1:3)
    return df
end

function main(dest)
    BLAS.set_num_threads(1)
    mkpath(dest)
    results = DataFrame[]
    for linked in (false, true)
        X = [1.0 1 1; -1 -1 1; 1 0 -1; -1 0 -1; 0 1 1; 0 -1 1]
        linked && (X[:, 3] .+= 0.6 .* X[:, 1])
        @assert iszero(X[:, 1:2]' * (WEIGHTS .* X[:, 3])) == !linked
        target = check_keys!(exact(X))
        for mode in (:ordinary, :sequential, :independent)
            tables = map((44, 70, 71)) do seed
                draws = check_keys!(empirical(X, mode, seed))
                df = check_keys!(innerjoin(target, draws; on=KEYS, validate=(true, true)))
                df.seed .= seed
                df.mode .= mode
                df.linked .= linked
                df
            end
            out = vcat(tables...)
            push!(results, out)
            show(stdout, first(out, 2); allcols=true)
            println()
            summary = check_keys!(combine(groupby(out, KEYS),
                [:effect, :exact_effect] => ((a, b) -> mean(a - b)) => :effect_diff,
                [:inclusion, :exact_inclusion] => ((a, b) -> mean(a - b)) => :incl_diff,
                [:product_snp3, :exact_product_snp3] => ((a, b) -> mean(a - b)) => :product_diff))
            println((; linked, mode, max_abs_effect=maximum(abs, summary.effect_diff),
                     max_abs_inclusion=maximum(abs, summary.incl_diff),
                     max_abs_cross_product=maximum(abs, summary.product_diff[summary.Marker_ID .!= 3])))
        end
    end
    CSV.write(joinpath(dest, "reference.csv"), vcat(results...))
end

main(abspath(only(ARGS)))
