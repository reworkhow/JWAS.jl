using CSV, DataFrames, JWAS, LinearAlgebra, Random

root = abspath(only(ARGS))
BLAS.set_num_threads(1)
backend = JWAS.load_streaming_backend(joinpath(root, "panel"))
try
    @assert (backend.nObs, backend.nMarkers) == (50_000, 50_000) && backend.centered
    effects = zeros(Float32, backend.nMarkers)
    effects[1:16] .= [isodd(j) ? 0.18f0 : -0.18f0 for j in 1:16]
    response = randn(MersenneTwister(619), Float32, backend.nObs)
    marker = similar(response)
    for j in 1:16
        JWAS.decode_marker!(marker, backend, j)
        BLAS.axpy!(effects[j], marker, response)
    end

    # Each column is one individual, and writing columns gives row-major holdout data.
    rng = MersenneTwister(102610)
    heldout = Matrix{Float32}(undef, backend.nMarkers, 512)
    frequencies = (0.5, 0.125, 0.25)
    for individual in eachcol(heldout)
        for j in eachindex(individual)
            p = frequencies[mod(j, 3)+1]
            individual[j] = Float32((rand(rng) < p) + (rand(rng) < p)) - backend.marker_means[j]
        end
    end

    CSV.write(joinpath(root, "phenotypes.csv"), DataFrame(ID=backend.obsID, y=response))
    CSV.write(joinpath(root, "markers.csv"), DataFrame(Marker_ID=backend.markerID, Truth=effects))
    CSV.write(joinpath(root, "holdout.csv"), DataFrame(
        ID=["heldout_$i" for i in axes(heldout, 2)], Truth=transpose(heldout) * effects))
    open(joinpath(root, "holdout.f32"), "w") do io
        write(io, heldout)
    end
finally
    JWAS.close_streaming_backend!(backend)
end
