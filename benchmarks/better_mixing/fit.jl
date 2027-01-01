# One independent process per chain, no external data.
# julia -t1 --project=. --startup-file=no benchmarks/better_mixing/fit.jl OUTPUT SEED [DRAWS] [--automatic]
using JWAS, Random, Statistics, LinearAlgebra, CSV, DataFrames, Distributions
BLAS.set_num_threads(1)

function synthetic_panel(dir)
    n, m, p = 155, 392, 36
    rng = MersenneTwister(81349)
    ids = ["obs$i" for i in 1:n]
    X = rand(rng, 0:2, n, m)
    X[:,4] = X[:,2]                       # indistinguishable genotype columns
    X[end,10] = 9                          # missing call
    A = Float64.(rand(rng,m,p) .< range(.05,.60,length=p)')
    A[:,4] = A[:,1]
    A[1:9,4] .= 1 .- A[1:9,4]            # strongly overlapping binary features
    y = DataFrame(ID=ids, y=0.36.*X[:,2] .- 0.24.*X[:,3] .+ randn(rng,n))
    labels = ["rs$j" for j in 1:m]
    file = joinpath(dir,"calls.csv")
    CSV.write(file,hcat(DataFrame(ID=ids),DataFrame(X,labels)))
    prefix = prepare_packed_genotypes(file; quality_control=false, output_prefix=joinpath(dir,"panel"))
    return prefix, y, A
end

function fit(dir, folder, seed, draws, automatic)
    prefix, y, A = synthetic_panel(dir)
    options = automatic ? (;) : (; annotation_sampler=BayesCProbit(
        intercept_mean=quantile(Normal(),0.01),intercept_sd=0.5,slope_sd=0.2))
    global genotypes = get_genotypes(prefix; storage=:packed,method="BayesC",
        Pi=0.99,estimatePi=true,estimate_variance=true,annotations=A,
        shuffle_annotations=true,options...)
    model = nothing
    try
        model = build_model("y = intercept + genotypes")
        result = @timed runMCMC(model, y; seed, fast_blocks=16, better_mixing=true,
            staged_proposals=true, local_exchanges=true,
            chain_length=16*(draws+500),burnin=500,output_samples_frequency=1,
            printout_model_info=false,output_folder=folder,outputEBV=false,
            output_heritability=false,output_marker_effect_samples=false)
        out = result.value
        @assert only(out["MCMC metadata"].retained_draws) == draws
        @assert only(out["Better mixing"].hmc_attempts) == draws+500
        @assert only(out["Local BayesC"].local_passes) == draws+499
        if automatic
            settings = only(eachrow(out["Better mixing prior"]))
            @assert settings.intercept_mean == 0 && settings.intercept_sd == 1
            @assert settings.slope_variance_prior == "InverseGamma(3, 0.08)"
        end
        println(out["Better mixing"])
        println((;seed,draws,seconds=result.time,peak_process_bytes=Sys.maxrss()))
    finally
        isnothing(model) || close(model)
        close(genotypes)
    end
end

automatic = !isempty(ARGS) && last(ARGS) == "--automatic"
args = automatic ? ARGS[1:end-1] : ARGS
length(args) in (2,3) || error("Supply a new output directory, a seed and optionally a draw count.")
folder = abspath(args[1])
ispath(folder) && error("Choose an unused output directory.")
mkpath(dirname(folder))
mktempdir() do dir
    fit(dir, folder, parse(Int,args[2]), length(args)==3 ? parse(Int,args[3]) : 24_000, automatic)
end
