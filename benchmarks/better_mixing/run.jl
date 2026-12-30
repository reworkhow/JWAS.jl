# Run from a fresh process for each source checkout. All model inputs are synthetic.
using JWAS, DataFrames, CSV, Random, LinearAlgebra, SHA
BLAS.set_num_threads(1)
@assert Threads.nthreads() == 1
arm, root_arg = ARGS
const root = abspath(root_arg)
@assert arm in ("release","candidate")
@assert realpath(dirname(Base.active_project())) == realpath(pkgdir(JWAS))
println("Source ",pathof(JWAS)," Julia ",VERSION," BLAS ", BLAS.get_config())
@assert !ispath(root)
mkpath(root)
const seeds = (3179, 86137)
const cases = [
    ("packed16_annotation", :packed, 16, "BayesC", :binary, :text),
    ("packed_annotation", :packed, false, "BayesC", :binary, :off),
    ("dense_annotation", :dense, false, "BayesC", :mixed, :text),
    ("packed16_simple", :packed, 16, "BayesC", :none, :binary),
    ("dense_simple", :dense, false, "BayesC", :none, :text),
    ("packed16_BayesR", :packed, 16, "BayesR", :binary, :off),
    ("packed16_BayesB", :packed, 16, "BayesB", :none, :text),
    ("dense16_BLUP", :dense, 16, "RR-BLUP", :none, :off),
]
function example()
    rng = MersenneTwister(3432817)
    n, m = 129, 401
    ids = ["animal_$i" for i in 1:n]
    labels = shuffle!(rng, [j % 2 == 0 ? string(j) : "snp_$j" for j in 1:m])
    calls = rand(rng,0:2,n,m)
    calls[n,9] = 9
    calls[:,23] .= calls[:,18]
    y = randn(rng,Float32,n) .+ 0.5f0 .* calls[:,18] .- 0.3f0 .* calls[:,101]
    df = DataFrame(ID=ids,y=y)
    input = joinpath(root,"input.csv")
    CSV.write(input,hcat(DataFrame(ID=ids),DataFrame(calls,labels)))
    prefix = JWAS.prepare_packed_genotypes(input;output_prefix=joinpath(root,"panel"),quality_control=false)
    binary = Float64.(rand(rng,m,6) .< reshape([.02,.10,.25,.42,.34,.06],1,:))
    mixed = hcat(binary, randn(rng,m))
    CSV.write(joinpath(root,"response.csv"),df)
    CSV.write(joinpath(root,"annotation.csv"),hcat(DataFrame(Marker_ID=labels),DataFrame(mixed,:auto)))
    (;labels,df,input,prefix,binary,mixed)
end
function fit(d, mode, seed, case)
    label,storage,blocks,method,anns,trace = case
    path = joinpath(root,mode,"$(label)__$(seed)")
    mkpath(path)
    anno = anns === :none ? false : (anns === :mixed ? copy(d.mixed) : copy(d.binary))
    source = storage === :packed ? d.prefix : d.input
    pi0 = method == "BayesR" ? [0.90,0.05,0.03,0.02] : 0.90
    Random.seed!(seed+11)
    global genotypes = get_genotypes(source,0.02; method,Pi=pi0,estimatePi=method!="RR-BLUP", annotations=anno,
        shuffle_annotations=anns !== :none, storage, G_is_marker_variance=true,
        center=true, quality_control=(storage === :dense),MAF=0.0)
    model = nothing
    try
        model = build_model("y = intercept + genotypes",1.0)
        extra = mode == "false" ? (;better_mixing=false) : (;)
        timing = @timed runMCMC(model, copy(d.df); chain_length=48*(blocks === false ? 1 : blocks), burnin=12,
                               seed,fast_blocks=blocks, compute=:cpu, packed_gram_cache=nothing,
                               output_folder=joinpath(path,"out"), output_samples_frequency=2,
                               output_marker_effect_samples=trace !== :off, marker_trace_frequency=3,
                               marker_trace_format=trace === :binary ? :binary : :text, outputEBV=false,
                               output_heritability=false, printout_model_info=false, extra...)
        # Record the next 256 bits of the RNG immediately after runMCMC returns.
        write(joinpath(path,"rng.bin"),rand(UInt64,4))
        result = timing.value
        @assert only(result["MCMC metadata"].effective_passes)==48
        @assert only(result["MCMC metadata"].retained_draws)==18
        @assert nrow(result["marker effects genotypes"])==length(d.labels)
        @assert all(isfinite,result["marker effects genotypes"].Estimate)
        plan = model.MCMCinfo.marker_trace
        @assert plan.draws == (trace === :off ? 0 : 12)
        open(joinpath(path,"plan.txt"),"w") do io
            for (k,v) in pairs(plan)
                println(io,k,"\t",typeof(v),"\t",v isa Vector{UInt8} ? bytes2hex(sha256(v)) : repr(v))
            end
        end
        write(joinpath(path,"outputs.txt"),join(sort(collect(keys(result))),"\n"))
        println("Completed ",mode," ",label," ",seed," seconds ",timing.time)
        flush(stdout)
    finally
        isnothing(model) || close(model)
        close(genotypes)
        global genotypes = nothing
    end
end
panel=example()
for mode in (arm=="release" ? ("release",) : ("omitted","false")), case in cases, seed in seeds
    fit(panel,mode,seed,case)
end
write(joinpath(root,"complete"),"ok")
