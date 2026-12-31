# julia --project=. --startup-file=no test/extended/better_mixing_exact.jl
module BetterMixingExact
using JWAS, Test, Random, Statistics, LinearAlgebra, Distributions

# Four SNPs let us enumerate all supports. Identical columns 1 and 4 span
# two windows. Fix R and the phenotype mean for this kernel-level check.
const X = Float64[-1 -1 1 -1; 1 0 -1 1; 0 -1 1 0; -1 1 0 -1; 1 1 -1 1; 0 0 0 0; 0 0 0 0]
const Y = [-1.1,1.4,0.2,-0.3,0.9,-0.4,0.6]
const R = 0.85
const D = hcat(ones(4),[1.,0.,1.,0.])
const SUPPORTS = [findall(j -> isodd(mask >> (j-1)),1:4) for mask in 0:15]

function reference(n, cfg)
    estimated = isnothing(cfg.slope_sd)
    # Gauss-Hermite for the Gaussian priors. The first row of the eigenvectors
    # supplies square roots of the normalized quadrature weights.
    h = eigen(SymTridiagonal(zeros(n),sqrt.(1.:n-1)))
    # With v ~ IG(1,1), b | v ~ N(0,v), the marginal b is Student t(2).
    # Hence t = b/sqrt(2+b²) is uniform on [-1,1] (Gauss-Legendre).
    # Integrate v analytically using E[1/v | b] = 3/(2+b²). Use bounded
    # slope summaries because the marginal slope has no second moment.
    k = 1.:n-1
    slope = estimated ? eigen(SymTridiagonal(zeros(n),k ./ sqrt.(4 .* k.^2 .- 1))) : h
    prior = zeros(16,estimated ? 5 : 3)
    for i in 1:n, j in 1:n
        a, t = cfg.intercept_mean + cfg.intercept_sd*h.values[i], slope.values[j]
        b = estimated ? sqrt(2)*t/sqrt(1-t^2) : cfg.slope_sd*t
        stats = estimated ? [1,a,t,3/(2+b^2),3*t^2/(2+b^2)] : [1,a,b]
        q = clamp.(ccdf.(Normal(),D*[a,b]),eps(),1-eps())
        for (k,S) in enumerate(SUPPORTS)
            prob = prod(l in S ? 1-q[l] : q[l] for l in 1:4)
            prior[k,:] .+= prob*h.vectors[1,i]^2*slope.vectors[1,j]^2 .* stats
        end
    end
    # V = 8*0.4/χ²(8), so 1.6/V ~ Gamma(4,1). Use generalized Laguerre
    # quadrature for V and integrate active marker effects analytically.
    g = eigen(SymTridiagonal(collect(4.:2:2n+2),sqrt.((1.:n-1).*(4.:n+2))))
    joint = zeros(16,size(prior,2)+2)
    for (k,S) in enumerate(SUPPORTS), i in 1:n
        v = 1.6/g.values[i]
        likelihood = pdf(MvNormal(zeros(7),Symmetric(R*I+v*X[:,S]*X[:,S]')),Y)
        joint[k,:] .+= g.vectors[1,i]^2*likelihood .*
            [prior[k,:];prior[k,1]*log(v);prior[k,1]*length(S)]
    end
    joint ./= sum(joint[:,1])
    return [vec(sum(joint[:,2:end],dims=1));joint[:,1]]
end

function check_chain(w,seed,target,cfg)
    Random.seed!(seed)
    estimated = isnothing(cfg.slope_sd)
    ann = JWAS.MarkerAnnotations(D;probit=cfg)
    ann.coefficients .= [-0.5,0.35]
    mix = JWAS.BetterMixing(w,ann)
    G = JWAS.Variance(0.5,8.,0.4,true,false,false)
    b,d = Float32[0.3,0.4,-0.2,0.22],Float32[1,0,1,0]
    a,q = b.*d,zeros(4)
    geno = (;annotations=ann,G,α=[a],β=[b],δ=[d],π=q,method="BayesC",ntraits=1)
    JWAS._group_response!(ann.groups,d)
    JWAS._mean_predictors!(ann.groups,ann.coefficients)
    JWAS._scatter_probit!(ann.groups,ann.mu,q)
    r = Float32.(Y-X*a)
    nmoments = length(target)-16
    batches = zeros(length(target),100)
    for i in -999:50000
        JWAS.cpu_local_bayesc_sweep!(w,r,Float32(R),Float32(G.val),a,b,d,w.plain.backend.xpRinvx,q)
        old, hits, oldv = copy(r), sum(mix.accepted), ann.variance
        JWAS.mixing_path!(mix,w,geno,r,R)
        ann.variance == oldv || error("Staged move changed the slope variance.")
        sum(mix.accepted) == hits && r != old && error("Rejected path changed the residual.")
        JWAS.centered_probit!(mix.coefficients,geno,ann)
        JWAS.sample_marker_effect_variance(geno)
        if i > 0
            k = cld(i,500)
            if estimated
                intercept, slope = ann.coefficients
                t = slope/sqrt(2+slope^2)
                batches[1:6,k] .+= [intercept,t,inv(ann.variance),t^2/ann.variance,log(G.val),sum(d)]
            else
                batches[1:4,k] .+= [ann.coefficients;log(G.val);sum(d)]
            end
            mask = sum(Int(d[j]) << (j-1) for j in 1:4)
            batches[nmoments+1+mask,k] += 1
        end
        if i % 250 == 0
            exact = Y-X*a
            maximum(abs,r.-exact) < 0.0004 || error("Packed residual drifted.")
            r .= exact
        end
    end
    # Check each chain separately. Combine a batch-means error criterion
    # with absolute tolerances so that excessive noise cannot hide bias.
    batches ./= 500
    err = abs.(vec(mean(batches,dims=2)).-target)
    z = maximum(err ./ max.(vec(std(batches,dims=2))./sqrt(size(batches,2)),0.0005))
    support = maximum(err[nmoments+1:end])
    moment = maximum(err[1:nmoments])
    println((;estimated,seed,accepted=mix.accepted,z,support,moment))
    @test mix.tuning.frozen && mix.tuning.observations == 400
    @test sum(mix.attempts) == 50999 && all(0 .< mix.accepted .< mix.attempts)
    @test z < 5
    @test support < 0.015
    @test moment < 0.035
end

const PRIORS = (BayesCProbit(intercept_mean=-0.6, intercept_sd=0.7, slope_sd=0.5),
                BayesCProbit(intercept_mean=-0.6, intercept_sd=0.7),
                BayesCProbit())
@testset "Adaptive BayesC vs. 16 enumerated supports and moments, $cfg" for cfg in PRIORS
    target = reference(128, cfg)
    @test maximum(abs,target.-reference(64, cfg)) < 1e-5
    mktempdir() do dir
        packed = zeros(UInt8,2,4)
        for j in 1:4, i in 1:7
            packed[cld(i,4),j] |= UInt8(X[i,j]+1) << (2*((i-1)%4))
        end
        file = joinpath(dir,"tiny.bin")
        write(file,packed)
        open(file,"r") do io
            backend = JWAS.Packed2BitBackend("",file,io,7,4,4,2,true,ones(Float32,4),
                Float32.(diag(X'*X)),fill(0.5f0,4),2.,string.(1:7),string.(1:4),
                collect(1:4),true,zeros(UInt8,2))
            for seed in (14,27,40,53)
                w = JWAS.PackedLocalBayesC(backend,LocalBayesC(width=2,rounds=8),1,nothing)
                try
                    check_chain(w,seed,target,cfg)
                finally
                    JWAS.release_cpu_buffers!(w)
                end
            end
        end
    end
end
end
