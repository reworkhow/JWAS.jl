# Standalone integration test, run with:
# julia --project=. --startup-file=no test/integration/test_hmc_restart_process.jl
using JWAS, Test, Random, CSV, DataFrames

function run_segment(root, part)
    rng = MersenneTwister(72)
    n, m = 57, 227
    ids = ["row$i" for i in 1:n]
    snps = ["snp$i" for i in 1:m]
    data = DataFrame(ID=ids, y=randn(rng, n))
    x = rand(rng, 0:2, n, m)
    prefix = joinpath(root, "panel")
    if part == "first"
        csv = prefix * ".csv"
        CSV.write(csv, hcat(DataFrame(ID=ids), DataFrame(x, snps)))
        prepare_packed_genotypes(csv; quality_control=false, output_prefix=prefix)
    end
    A = Float64[isodd(i ÷ k) for i in 1:m, k in (1, 3, 7)]
    cfg = BayesCProbit(intercept_mean=-2.3263478740408408, intercept_sd=0.5,
                      slope_variance_prior=(shape=3.0, scale=0.08))
    global process_term = get_genotypes(prefix; method="BayesC", storage=:packed,
        annotations=A, Pi=0.99, estimatePi=true, estimate_variance=true,
        shuffle_annotations=true, annotation_sampler=cfg)
    model = build_model("y = intercept + process_term")
    try
        folder = joinpath(root, part)
        total = part == "first" ? 4500 : 8500
        out = if part == "resume"
            # The short form restores the original sampling configuration.
            runMCMC(model, copy(data); resume_from=joinpath(root, "first", "checkpoint.jwas"),
                    additional_iterations=4_000, output_folder=folder)
        else
            runMCMC(model, copy(data); chain_length=210 * total, fast_blocks=210,
                burnin=500, seed=133001, output_samples_frequency=1, output_folder=folder,
                outputEBV=false, output_heritability=false, output_marker_effect_samples=false,
                better_mixing=true, packed_gram_cache=nothing, printout_model_info=false)
        end
        write(joinpath(root, part * ".rng"), rand(UInt64, 8))
        @test isfile(joinpath(folder, "checkpoint.jwas"))
        @test only(out["Better mixing"].hmc_attempts) == total
        @test only(out["MCMC metadata"].retained_draws) == total - 500
        segment = only(eachrow(out["MCMC continuation"]))
        @test segment.first_pass == (part == "resume" ? 4501 : 1)
        @test segment.last_pass == total
        @test segment.previous_draws == (part == "resume" ? 4000 : 0)
        @test segment.new_draws == (part == "reference" ? 8000 : 4000)
        mi = only(model.M)
        @test length(mi.markerID) == m && allunique(mi.markerID) && Set(mi.markerID) == Set(snps)
        CSV.write(joinpath(root, part * ".csv"), DataFrame(
            Marker_ID=mi.markerID, last=only(mi.α), posterior=only(mi.meanAlpha)))
    finally
        close(model)
        close(process_term)
    end
end

if isempty(ARGS)
    @testset "HMC continuation across independent Julia processes" begin
        mktempdir() do root
            cmd = Base.julia_cmd()
            project = dirname(Base.active_project())
            script = abspath(@__FILE__)
            runpart(part) = run(`$cmd --startup-file=no --project=$project --threads=2 $script $root $part`)
            saved(part) = joinpath(root, part, "checkpoint.jwas")
            runpart("first")
            original = read(saved("first"))
            runpart("resume")
            @test read(saved("first")) == original
            runpart("reference")
            @test read(joinpath(root,"reference.rng")) == read(joinpath(root,"resume.rng"))
            # Julia uses an additional internal counter when spawning child
            # tasks. The packed workers never draw random numbers. Compare
            # the *sampling* stream and every other state field exactly.
            signature = open(saved("reference")) do io
                seek(io, sizeof(JWAS._HMC_FORMAT))
                read(io, 32)
            end
            a = JWAS._read_checkpoint(saved("reference"), signature)
            b = JWAS._read_checkpoint(saved("resume"), signature)
            @test keys(a) == keys(b)
            for key in keys(a)
                if key == :rng
                    @test [rand(a.rng, UInt64) for _ in 1:1024] == [rand(b.rng, UInt64) for _ in 1:1024]
                else
                    @test isequal(a[key], b[key])
                end
            end
            effects(part) = CSV.read(joinpath(root,part*".csv"), DataFrame; types=Dict(:Marker_ID=>String))
            full, resumed = effects("reference"), effects("resume")
            @test nrow(full) == nrow(resumed) == 227 && Set(full.Marker_ID) == Set(resumed.Marker_ID)
            aligned = innerjoin(full, resumed; on=:Marker_ID, validate=(true,true), makeunique=true)
            @test nrow(aligned) == 227
            @test aligned.last == aligned.last_1 && aligned.posterior == aligned.posterior_1
            for (name, headers) in (("residual_variance",1), ("annotation_process_term",1),
                                    ("marker_effects_variances_process_term",0))
                lines(part) = readlines(joinpath(root, part, "MCMC_samples_$name.txt"))[1+headers:end]
                @test length(lines("first")) == length(lines("resume")) == 4000
                @test vcat(lines("first"), lines("resume")) == lines("reference")
            end
        end
    end
else
    run_segment(ARGS...)
end
