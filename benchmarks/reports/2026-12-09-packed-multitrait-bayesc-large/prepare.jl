using CSV, DataFrames, JWAS, Random

const LARGE_DIMENSIONS = (50_000, 50_000)
const WARMUP_DIMENSIONS = (320, 128)
const MAX_FIXTURE_BYTES = 700_000_000

function fixture_paths(directory)
    prefix = joinpath(directory, "packed")
    return (prefix=prefix,
        data=prefix * ".jgb2", meta=prefix * ".meta",
        obs=prefix * ".obsid.txt", marker=prefix * ".markerid.txt",
        selected=prefix * ".selected.i32", mean=prefix * ".mean.f32",
        norm=prefix * ".xpRinvx.f32", afreq=prefix * ".afreq.f32",
        phenotypes=joinpath(directory, "phenotypes.csv"))
end

@inline function genotype_call(word, threshold0, threshold1)
    draw = word & 0xffff
    return Int(draw >= threshold0) + Int(draw >= threshold1)
end

function generate_marker!(rng, packed, words, p)
    # Four independent uniform 16-bit draws fit in one UInt64. Quantizing the
    # Hardy–Weinberg CDF to 16 bits changes each class probability by <1e-4.
    threshold0 = round(UInt64, 65536 * (1-p)^2)
    threshold1 = round(UInt64, 65536 * (1-p^2))
    rand!(rng, words)
    total, squares = 0, 0
    @inbounds @simd for i in eachindex(packed, words)
        word = words[i]
        a = genotype_call(word, threshold0, threshold1)
        b = genotype_call(word >> 16, threshold0, threshold1)
        c = genotype_call(word >> 32, threshold0, threshold1)
        d = genotype_call(word >> 48, threshold0, threshold1)
        packed[i] = UInt8(a | (b << 2) | (c << 4) | (d << 6))
        total += a + b + c + d
        squares += a*a + b*b + c*c + d*d
    end
    return total, squares
end

function causal_effects(rng, markers)
    # Nonzero effects are spread through the file, with shared and trait-specific
    # signals. Odd markers are enriched for trait 1 and even markers for trait 2.
    n = min(144, markers)
    positions = round.(Int, range(1, markers; length=n))
    effects = Dict{Int,Tuple{Float32,Float32}}()
    for (i, marker) in enumerate(positions)
        sign = isodd(i) ? 1f0 : -1f0
        size1 = sign * (0.06f0 + 0.10f0 * rand(rng, Float32))
        size2 = sign * (0.05f0 + 0.09f0 * rand(rng, Float32))
        effects[marker] = if iszero(i % 3)
            (size1, size2)
        elseif isodd(marker)
            (size1, 0f0)
        else
            (0f0, size2)
        end
    end
    return effects
end

function add_trait_signal!(y1, y2, packed, mean, effect)
    effect1, effect2 = effect
    @inbounds @simd for row in eachindex(y1, y2)
        byte, lane = divrem(row-1, 4)
        call = (packed[byte+1] >> (2*lane)) & 0x03
        centered = Float32(call) - mean
        y1[row] += effect1 * centered
        y2[row] += effect2 * centered
    end
    return nothing
end

function write_panel_data(directory, final_directory, people, markers)
    iszero(people % 4) || error("This fixture writer requires a multiple of four individuals.")
    stride = div(people, 4)
    payload_bytes = Int128(stride) * markers
    required = payload_bytes + 8_000_000
    required <= MAX_FIXTURE_BYTES || error("Packed fixture exceeds its disk budget.")
    JWAS._check_streaming_disk_guard!(directory, directory, required, Int128(0), 0.02)

    paths = fixture_paths(directory)
    published = fixture_paths(final_directory)
    obs = ["sample-$i" for i in 1:people]
    marker_ids = ["snp-$j" for j in 1:markers]
    means = Vector{Float32}(undef, markers)
    norms = similar(means)
    allele_freq = similar(means)
    packed = Vector{UInt8}(undef, stride)
    words = Vector{UInt64}(undef, stride)
    geno_rng = Xoshiro(761465)
    pheno_rng = Xoshiro(925769)
    effects = causal_effects(pheno_rng, markers)
    y1 = randn(pheno_rng, Float32, people)
    y2 = 0.35f0 .* y1 .+ sqrt(1f0 - 0.35f0^2) .* randn(pheno_rng, Float32, people)

    open(paths.data, "w") do io
        for j in eachindex(marker_ids)
            target_freq = 0.08 + 0.40 * rand(geno_rng)
            total, squares = generate_marker!(geno_rng, packed, words, target_freq)
            write(io, packed) == stride || error("Incomplete write at marker $j.")
            mean = means[j] = Float32(total / people)
            allele_freq[j] = mean / 2f0
            n2 = div(squares - total, 2)
            n1 = total - 2*n2
            n0 = people - n1 - n2
            # Match the rounded Float32 centered dosage decoded for each state.
            norms[j] = n0 * Float64(-mean)^2 +
                       n1 * Float64(1f0-mean)^2 + n2 * Float64(2f0-mean)^2
            if haskey(effects, j)
                add_trait_signal!(y1, y2, packed, mean, effects[j])
            end
        end
    end
    filesize(paths.data) == payload_bytes || error("Incomplete packed genotype payload.")
    all(f -> 0.05f0 < f < 0.5f0, allele_freq) || error("Unexpected synthetic allele frequencies.")
    all(>(0), norms) || error("Unexpected monomorphic marker on the synthetic panel.")
    JWAS._write_string_lines(paths.obs, obs)
    JWAS._write_string_lines(paths.marker, marker_ids)
    JWAS._write_i32_vector(paths.selected, 1:markers)
    JWAS._write_f32_vector(paths.mean, means)
    JWAS._write_f32_vector(paths.norm, norms)
    JWAS._write_f32_vector(paths.afreq, allele_freq)
    sum2pq = Float64(sum(2f0 .* allele_freq .* (1f0 .- allele_freq)))
    JWAS._write_streaming_manifest(paths.meta, [
        "version" => "1", "data_path" => published.data,
        "obs_path" => published.obs, "marker_path" => published.marker,
        "selected_path" => published.selected, "mean_path" => published.mean,
        "xp_path" => published.norm, "afreq_path" => published.afreq,
        "nObs" => string(people), "nMarkers" => string(markers),
        "nMarkersAll" => string(markers), "stride_bytes" => string(stride),
        "centered" => "1", "sum2pq" => string(sum2pq),
    ])

    phenotypes = DataFrame(ID=obs, y1=Vector{Union{Missing,Float32}}(y1),
                           y2=Vector{Union{Missing,Float32}}(y2))
    phenotypes.y1[5:19:end] .= missing
    phenotypes.y2[12:19:end] .= missing
    phenotypes.y2[13:38:end] .= missing
    CSV.write(paths.phenotypes, phenotypes)
    return nothing
end

function validate_panel(directory, people, markers)
    paths = fixture_paths(directory)
    backend = JWAS.load_streaming_backend(paths.prefix)
    try
        @assert (backend.nObs, backend.nMarkers) == (people, markers)
        @assert backend.centered && backend.has_raw_marker_mapping
        @assert backend.selected_marker_indices == collect(1:markers)
        @assert backend.markerID == ["snp-$j" for j in 1:markers]
        @assert backend.obsID == ["sample-$i" for i in 1:people]

        decoded = Vector{Float32}(undef, people)
        for j in unique((1, 2, cld(markers, 2), markers))
            JWAS.decode_marker!(decoded, backend, j)
            @assert all(in((-backend.marker_means[j], 1f0-backend.marker_means[j],
                            2f0-backend.marker_means[j])), decoded)
            @assert isapprox(sum(Float64, decoded), 0.0; atol=people*eps(Float32))
            @assert isapprox(sum(x -> Float64(x)^2, decoded), backend.xpRinvx[j]; rtol=2eps(Float32))
        end
        phenotypes = CSV.read(paths.phenotypes, DataFrame; types=Dict(:ID=>String))
        @assert phenotypes.ID == backend.obsID
        @assert all((!ismissing(a) || !ismissing(b)) for (a,b) in zip(phenotypes.y1, phenotypes.y2))
        @assert any(ismissing, phenotypes.y1) && any(ismissing, phenotypes.y2)
        println(people, " individuals × ", markers, " markers verified at ", paths.prefix,
                " (", filesize(paths.data), " payload bytes, ",
                sum(filesize, readdir(directory; join=true)), " bytes including metadata and phenotypes).")
    finally
        JWAS.close_streaming_backend!(backend)
    end
end

function prepare_panel(root, name, dimensions)
    directory = joinpath(root, name)
    if !ispath(directory)
        mktempdir(root; prefix=".prepare-") do staging
            write_panel_data(staging, directory, dimensions...)
            mv(staging, directory)
        end
    end
    validate_panel(directory, dimensions...)
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("Usage: prepare.jl scratch-directory")
    root = abspath(only(ARGS))
    mkpath(root)
    prepare_panel(root, "warmup", WARMUP_DIMENSIONS)
    prepare_panel(root, "panel", LARGE_DIMENSIONS)
end
