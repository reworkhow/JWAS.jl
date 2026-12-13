using JWAS, LinearAlgebra, Metal

root = only(ARGS)
backend = JWAS.load_streaming_backend(joinpath(root, "panel"))
try
    starts = collect(1:isqrt(backend.nObs):backend.nMarkers)
    _, entries = JWAS.fast_block_gram_shape(backend, starts)
    cpu_gram = Vector{Float32}(undef, Int(entries))
    metal_gram = similar(cpu_gram)
    header = JWAS.fast_gram_header(cpu_gram, backend, starts)
    JWAS.read_fast_gram_cache!(cpu_gram, joinpath(root, "shared.gram"), header)
    ext = Base.get_extension(JWAS, :JWASMetalExt)
    path = joinpath(root, "independent_metal.gram")
    ispath(path) && error("Please use a fresh Metal Gram test path.")
    ext.make_fast_block_workspace(backend, starts, path)
    JWAS.read_fast_gram_cache!(metal_gram, path, header)
    delta = Float64.(metal_gram) .- Float64.(cpu_gram)
    max_normalized = 0.0
    offset = 0
    for (block, first_marker) in enumerate(starts)
        count = JWAS.marker_block_width(backend, starts, block)
        for k in 1:count, j in 1:count
            scale = sqrt(Float64(backend.xpRinvx[first_marker+j-1]) * backend.xpRinvx[first_marker+k-1])
            max_normalized = max(max_normalized, abs(delta[offset+(k-1)*count+j]) / scale)
        end
        offset += count^2
    end
    println("GRAM_CHECK entries=", entries, " max_abs=", maximum(abs, delta),
            " relative_frobenius=", norm(delta)/norm(Float64.(cpu_gram)),
            " max_normalized=", max_normalized)
    @assert norm(delta)/norm(Float64.(cpu_gram)) < 1e-4
    @assert max_normalized < 1e-4
finally
    JWAS.close_streaming_backend!(backend)
end
