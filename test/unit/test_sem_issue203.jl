using Test, JWAS, DataFrames, CSV, JWAS.Datasets

@testset "SEM uses each genotype term's name (#203)" begin
    mktempdir() do dir
        cd(dir) do
            pheno = dropmissing(CSV.read(Datasets.dataset("phenotypes.txt", dataset_name="demo_7animals"),
                                         DataFrame; missingstring=["NA"]), [:y1, :y2])
            file = Datasets.dataset("genotypes.txt", dataset_name="demo_7animals")
            G = [1.0 0.2; 0.2 1.0]
            global genotypes = get_genotypes(file, G; method="BayesC")
            global geno = genotypes
            second = CSV.read(file, DataFrame)[:, [:ID, :m3, :m1]]
            rename!(second, ["ID", "rs,10", "002"])
            global other_panel = get_genotypes(second, G; method="BayesC")

            function fit(terms, folder, fmt, seed)
                model = build_model("y1 = intercept + $terms\ny2 = intercept + $terms", copy(G))
                return runMCMC(model, copy(pheno); causal_structure=[0.0 0.0; 1.0 0.0],
                    chain_length=35, burnin=5, output_samples_frequency=2, marker_trace_format=fmt,
                    printout_model_info=false, outputEBV=false, output_heritability=false,
                    output_folder=folder, seed)
            end

            function check_term(output, folder, name, ids, fmt)
                for trait in ("y1", "y2")
                    ext = fmt === :binary ? "jwas" : "txt"
                    direct = joinpath(folder, "MCMC_samples_marker_effects_$(name)_$trait.$ext")
                    @test isfile(direct)
                    if fmt === :binary
                        @test marker_trace_info(direct).genotype == name
                    end
                    for kind in ("indirect", "overall")
                        path = joinpath(folder, "MCMC_samples_$(kind)_marker_effects_$(name)_$trait.txt")
                        draws = CSV.read(path, DataFrame; delim=',')
                        @test names(draws) == ids
                        @test nrow(draws) == 15
                    end
                end

                expected = Set((t, id) for t in ("y1", "y2") for id in ids)
                @test length(expected) == 2 * length(ids)
                function keyed(table, column)
                    # CSV has decoded quoting. Keep IDs as strings, including leading zeros.
                    data = select(table, :Trait => ByRow(string) => :Trait,
                                  :Marker_ID => ByRow(string) => :Marker_ID, :Estimate => column)
                    @test nrow(data) == length(expected)
                    @test Set(zip(data.Trait, data.Marker_ID)) == expected
                    return data
                end
                joined = keyed(output["marker effects $name"], :sampled)
                for kind in ("direct", "indirect", "overall")
                    path = joinpath(folder, "$(kind)_marker_effects_$name.txt")
                    summary = CSV.read(path, DataFrame; types=Dict(:Marker_ID => String))
                    joined = innerjoin(joined, keyed(summary, Symbol(kind));
                                       on=[:Trait, :Marker_ID], validate=(true, true))
                    @test nrow(joined) == length(expected)
                end
                @test Set(zip(joined.Trait, joined.Marker_ID)) == expected
                @test joined.sampled ≈ joined.direct atol=1e-6
                @test joined.overall ≈ joined.direct + joined.indirect atol=1e-10
                @test all(iszero, joined.indirect[joined.Trait .== "y1"])
                return joined
            end

            for (fmt, seed) in ((:text, 123), (:binary, 54))
                reference = fit("genotypes", "default_$fmt", fmt, seed)
                custom = fit("geno", "custom_$fmt", fmt, seed)
                a = check_term(reference, "default_$fmt", "genotypes", genotypes.markerID, fmt)
                b = check_term(custom, "custom_$fmt", "geno", geno.markerID, fmt)
                @test !any(f -> occursin("marker_effects_genotypes", f), readdir("custom_$fmt"))
                joined = innerjoin(a, b; on=[:Trait, :Marker_ID], validate=(true, true), makeunique=true)
                @test nrow(joined) == nrow(a) == nrow(b)
                for key in (:sampled, :direct, :indirect, :overall)
                    @test joined[!, key] == joined[!, Symbol(key, "_1")]
                end
            end

            combined = fit("geno + other_panel", "combined", :text, 29)
            check_term(combined, "combined", "geno", geno.markerID, :text)
            check_term(combined, "combined", "other_panel", other_panel.markerID, :text)

            # Regenerate from disk without a fitted model, including the legacy default.
            for (folder, kwargs) in (("default_text", NamedTuple()),
                                     ("combined", (; genotype_name="other_panel")))
                term = get(kwargs, :genotype_name, "genotypes")
                path = joinpath(folder, "overall_marker_effects_$term.txt")
                original = read(path)
                JWAS.generate_marker_effect([:y1, :y2], folder, [0.0 0.0; 1.0 0.0], "overall"; kwargs...)
                @test read(path) == original
            end
        end
    end
end
