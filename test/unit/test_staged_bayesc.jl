using Test, JWAS, Random, LinearAlgebra, Distributions

# Independent Metropolis ratio. Simulate each conditional from the dense
# partial response and evaluate BOTH proposal densities, including auxiliary
# inactive effects. No grouped probabilities or packed scores enter here.
function staged_dense_reference(rng,X,y,R,design,geno,w,axis,center,step,L)
    G, ann = geno.G, geno.annotations
    cfg = ann.probit
    norm2 = vec(sum(abs2,X,dims=1))
    c0 = copy(ann.coefficients)
    jump = step*(0.25+1.5*rand(rng))*(rand(rng,Bool) ? 1.0 : -1.0)
    dc = zero(c0)
    dc[axis] = jump
    axis == 1 || (dc[1] = -center*jump)
    c = [c0+(l/L)*dc for l in 0:L]
    p = [cdf.(Normal(),design*cl) for cl in c]
    V = [G.val*dot(norm2,p[1])/dot(norm2,pl) for pl in p]
    a,b,d = copy(only(geno.α)),copy(only(geno.β)),copy(only(geno.δ))
    function target(l)
        logpdf(Normal(cfg.intercept_mean,cfg.intercept_sd),c[l][1]) +
        sum(logpdf.(Normal(0,sqrt(ann.variance)),c[l][2:end])) +
        logpdf(InverseGamma(G.df/2,G.df*G.scale/2),V[l]) + log(V[l]) +
        sum(logpdf.(Bernoulli.(p[l]),d)) + sum(logpdf.(Normal(0,sqrt(V[l])),b)) -
        sum(abs2,y-X*a)/(2R)
    end
    function conditional(j,l,t)
        noise = R/norm2[j]
        active = p[l][j]*pdf(Normal(0,sqrt(noise+V[l])),t)
        inactive = (1-p[l][j])*pdf(Normal(0,sqrt(noise)),t)
        v = inv(inv(noise)+inv(V[l]))
        return active/(active+inactive), Normal(t*v/noise,sqrt(v)), Normal(0,sqrt(V[l]))
    end
    logproposal((pr,on,off),d,b) = logpdf(Bernoulli(pr),d)+logpdf(isone(d) ? on : off,b)
    forward, plain = rand(rng,Bool),rand(rng,Bool)
    starts = [(plain ? w.plain : w.shifted).block_starts; length(a)+1]
    order(idx) = forward ? idx : reverse(idx)
    ratio = -target(1)
    for i in order(1:length(starts)-1), l in 1:L, j in order(starts[i]:starts[i+1]-1)
        # The reverse path traverses all visits in reverse order. At each
        # visit the partial response excluding j is identical either way.
        a[j] = 0
        t = dot(X[:,j],y-X*a)/norm2[j]
        ratio += logproposal(conditional(j,l,t),d[j],b[j])
        law = conditional(j,l+1,t)
        d[j] = rand(rng)<law[1]
        dist = isone(d[j]) ? law[2] : law[3]
        b[j] = mean(dist)+std(dist)*randn(rng)
        a[j] = b[j]*d[j]
        ratio -= logproposal(law,d[j],b[j])
    end
    ratio += target(L+1)
    return (;ratio,accepted=log(rand(rng))<ratio,forward,plain,a,b,d,c,p,V,jump)
end

@testset "Staged BayesC dense forward and reverse proposal densities" begin
    for q in (eps(Float64),0.8,1-eps(Float64)), z in (-800.,-1.,0.,1.,50.,800.)
        ref = log(BigFloat(q)+(1-BigFloat(q))*exp(BigFloat(z)))
        @test JWAS._staged_logz(q,z) ≈ Float64(ref) atol=1e-13
    end
    # Markers 1 and 4 are identical and in different windows. Two markers
    # share the same annotation row, and the shifted partition has short ends.
    X = Float64[-1 -1 1 -1; 1 0 -1 1; 0 -1 1 0; -1 1 0 -1; 1 1 -1 1; 0 0 0 0; 0 0 0 0]
    y = [-1.1,1.4,0.2,-0.3,0.9,-0.4,0.6]
    D = Float64[1 1 0; 1 0 1; 1 1 0; 1 1 1]
    cfg = BayesCProbit(intercept_mean=-0.6,intercept_sd=0.7,slope_sd=0.5)
    ann = JWAS.MarkerAnnotations(D;probit=cfg)
    ann.coefficients .= [-0.5,0.35,-0.2]
    ann.groups = JWAS.ProbitGroups(D)
    G = JWAS.Variance(0.5,8.,0.4,true,false,false)
    b,d = Float32[0.3,0.4,-0.2,0.22],Float32[1,0,1,0]
    base = (;annotations=ann,G,α=[b.*d],β=[b],δ=[d],π=zeros(4))
    JWAS._group_response!(ann.groups,d)
    JWAS._mean_predictors!(ann.groups,ann.coefficients)
    JWAS._scatter_probit!(ann.groups,ann.mu,base.π)
    r0 = Float32.(y-X*only(base.α))
    packed = zeros(UInt8,2,4)
    for j in 1:4, i in 1:7
        packed[cld(i,4),j] |= UInt8(X[i,j]+1)<<(2*((i-1)%4))
    end
    mktempdir() do dir
        f = joinpath(dir,"test.bin")
        write(f,packed)
        open(f,"r") do io
            backend = JWAS.Packed2BitBackend("",f,io,7,4,4,2,true,ones(Float32,4),
                Float32.(diag(X'*X)),fill(0.5f0,4),2.,string.(1:7),string.(1:4),
                collect(1:4),true,zeros(UInt8,2))
            w = JWAS.PackedLocalBayesC(backend,LocalBayesC(width=2),1,nothing)
            try
                s = JWAS.StagedBayesC(w,ann.groups)
                payload = sum(k->sizeof(getfield(s,k)),fieldnames(typeof(s)))
                @test payload == JWAS.staged_bayesc_bytes(7,4,3,2)
                seen = Set{Tuple{Bool,Bool}}()
                decisions = Set{Tuple{Bool,Bool}}()
                seek(io,3)
                rng = MersenneTwister(14232)
                for ktrial in 1:24, axis in 1:3, L in (1,8,24)
                    geno,r = deepcopy(base),copy(r0)
                    if ktrial > 12
                        geno.annotations.probit = BayesCProbit(intercept_mean=-0.6,intercept_sd=0.7)
                        geno.annotations.variance = isodd(ktrial) ? 0.06 : 1.7
                    end
                    v = geno.annotations.variance
                    ref_rng = copy(rng)
                    ref = staged_dense_reference(ref_rng,X,y,0.85,D,geno,w,axis,0.31,0.55,L)
                    res = JWAS.staged_bayesc!(rng,w,geno,r,0.85,axis,0.31,0.55,L,s)
                    @test geno.annotations.variance == v
                    @test res.ratio ≈ ref.ratio atol=1e-5
                    @test res.accepted == ref.accepted
                    @test res.shift == ref.jump
                    @test res.change == sum(ref.d)-sum(d)
                    @test rand(rng) == rand(ref_rng)
                    @test position(io) == 3
                    @test s.variance[1:L+1] ≈ ref.V
                    @test s.delta == ref.d
                    @test s.alpha ≈ ref.a atol=2e-6
                    @test s.beta ≈ ref.b atol=2e-6
                    @test s.residual ≈ y-X*ref.a atol=2e-6
                    push!(seen,(ref.forward,ref.plain))
                    push!(decisions,(axis==1,res.accepted))
                    k = res.accepted ? L+1 : 1
                    @test geno.annotations.coefficients ≈ ref.c[k]
                    @test geno.G.val ≈ ref.V[k]
                    @test geno.π ≈ 1 .- ref.p[k]
                    @test geno.annotations.mu ≈ D*ref.c[k]
                    g = geno.annotations.groups
                    @test g.exclusion[g.group] == geno.π
                    @test g.eta[g.group] == geno.annotations.mu
                    @test sum(g.selected) == sum(only(geno.δ))
                    @test r == (res.accepted ? s.residual : r0)
                    @test only(geno.α) == (res.accepted ? s.alpha : only(base.α))
                    @test only(geno.β) == (res.accepted ? s.beta : b)
                    @test only(geno.δ) == (res.accepted ? s.delta : d)
                end
                @test length(seen) == length(decisions) == 4
                @test_throws ArgumentError JWAS.staged_bayesc!(rng,w,base,r0,0.85,2,0.3,0.55,25,s)
            finally
                JWAS.release_cpu_buffers!(w)
            end
        end
    end
end
