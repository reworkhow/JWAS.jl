# Optional hardware test. Run in a Julia environment containing Metal and this checkout.
using JWAS, Test, Random, DataFrames, CSV, Metal
@testset "Output roundtrip for packed Metal runs" begin
    mktempdir() do tmp
        cd(tmp) do
            rng=MersenneTwister(412)
            n,p=15,41
            ids=string.(1:n)
            names=shuffle(rng,["marker$j" for j in 1:p])
            x=hcat([shuffle(rng,repeat([0,1,2],5)) for j in 1:p]...)
            phenos=DataFrame(ID=ids,y=randn(rng,n))
            CSV.write("input.csv",hcat(DataFrame(ID=ids),DataFrame(x,names)))
            prefix=prepare_streaming_genotypes("input.csv";output_prefix="panel")
            function fit(method, seed, fmt, blocks)
                Pi = method=="BayesR" ? [0.5,0.22,0.18,0.10] : 0.65
                global metal_term=get_genotypes(prefix,0.07;method,Pi,estimatePi=true,storage=:stream,G_is_marker_variance=true)
                try
                    model=build_model("y = intercept + metal_term",1.0)
                    folder=tempname(tmp)
                    runMCMC(model,copy(phenos);chain_length=blocks===false ? 18 : 72,
                        burnin=3,seed,output_marker_effect_samples=true,marker_trace_format=fmt,
                        output_folder=folder,marker_trace_frequency=3,output_samples_frequency=1,
                        packed_compute=:metal,packed_block_size=5,fast_blocks=blocks,
                        outputEBV=false,output_heritability=false,printout_model_info=false)
                    path=joinpath(folder,"MCMC_samples_marker_effects_metal_term_y."*(fmt==:text ? "txt" : "jwas"))
                    windows=GWAS(model,false,path;window_size=5,output_winVarProps=true)
                    return path,windows
                finally
                    JWAS.close_streaming_backend!(metal_term.stream_backend)
                end
            end
            for seed in (415,532), method in ("BayesC","BayesA","BayesB","BayesR","BayesL","RR-BLUP"), blocks in (false,4)
                txt,a=fit(method,seed,:text,blocks)
                bin,b=fit(method,seed,:binary,blocks)
                @test marker_trace_info(bin).draws==5
                @test read(export_marker_effects(bin,tempname(tmp)))==read(txt)
                @test isequal(a,b)
            end
        end
    end
end
