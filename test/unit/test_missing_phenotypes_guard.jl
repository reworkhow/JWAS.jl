using Test, JWAS, DataFrames, CSV

@testset "Partial trait records without imputation (#194)" begin
    mktempdir() do dir
        complete = DataFrame(ID=string.(1:6), y=[0.3, 0.8, 1.5, 0.2, 0.6, 1.4],
                             z=[3.2, 3.1, 3.3, 3.4, 4.0, 3.6])
        partial = allowmissing(complete)
        partial.z[3] = missing
        path = joinpath(dir, "geno.csv")
        CSV.write(path, DataFrame(ID=complete.ID, snp1=[0, 1, 2, 0, 1, 2], snp2=[1, 0, 2, 2, 1, 0]))
        packed = prepare_streaming_genotypes(path; output_prefix=joinpath(dir, "packed"),
                                             quality_control=false)

        function fit(data, storage; output_folder=tempname(dir), kwargs...)
            V = [1.0 0.0; 0.0 1.0]
            terms = "intercept"
            if storage !== nothing
                global partial_guard_geno = get_genotypes(storage == :dense ? path : packed, V;
                    storage, method="BayesC", Pi=0.0, quality_control=false,
                    G_is_marker_variance=true, estimatePi=false, estimate_variance=false)
                terms *= " + partial_guard_geno"
            end
            model = nothing
            try
                model = build_model("y = $terms; z = $terms", V; estimate_variance=false)
                runMCMC(model, copy(data); chain_length=4, seed=52, output_folder,
                        outputEBV=false, output_heritability=false, printout_model_info=false,
                        output_marker_effect_samples=false, kwargs...)
                return model.obsID
            finally
                model === nothing || close(model)
                if storage !== nothing
                    close(partial_guard_geno)
                    global partial_guard_geno = nothing
                end
            end
        end

        for storage in (:dense, :stream)
            folder = tempname(dir)
            @test_throws r"ID 3 .*missing_phenotypes=false.*missing_phenotypes=true" fit(
                partial, storage; missing_phenotypes=false, output_folder=folder)
            @test !ispath(folder)
            @test fit(complete, storage; missing_phenotypes=false) == complete.ID
            @test fit(partial, storage) == complete.ID
        end

        # Fully missing rows are excluded first. A non-genomic location model
        # can still use the observed-data precision for partial records.
        excluded = allowmissing(complete)
        excluded.y[end] = excluded.z[end] = missing
        @test fit(excluded, :dense; missing_phenotypes=false) == complete.ID[1:end-1]
        @test fit(partial, nothing; missing_phenotypes=false) == complete.ID

        # SEM disables imputation even when the keyword is left at its default.
        for storage in (:dense, nothing)
            @test_throws r"SEM requires complete phenotypes" fit(
                partial, storage; causal_structure=[0.0 0.0; 1.0 0.0])
        end
    end
end
