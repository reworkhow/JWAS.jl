# Simulate 400 independent marker-effect draws at 1% nonzero with bounded RAM.
# This is a trace I/O benchmark. It does not sample genotypes or time a fit.
include("reproduce.jl")

function generate!(rng, x)
    fill!(x,0f0)
    active = 0
    while active < div(length(x),100)
        j = rand(rng,eachindex(x))
        iszero(x[j]) || continue
        x[j] = 0.005f0*randn(rng, Float32)
        iszero(x[j]) || (active += 1)
    end
    return x
end

function write_long(path, ids, n, seed, fmt)
    p = length(ids)
    x = zeros(Float32,p)
    rng = MersenneTwister(seed)
    term = (;name="panel", markerID=ids, nMarkers=p, method="BayesC", ntraits=1,
             trait_names=["y"], annotations=false, α=[x])
    info = (; output_folder=dirname(path), output_samples_frequency=1, chain_length=n,
             burnin=0, RRM=false, double_precision=false)
    elapsed = @elapsed begin
        plan = JWAS.plan_marker_traces((; M=[term], MCMCinfo=info), nothing, 1, 0.80, false; format=fmt)
        model = (; M=[term], MCMCinfo=merge(info, (; marker_trace=plan)))
        io = open(path,"w")
    end
    try
        elapsed += @elapsed begin
            streams = Dict("marker_effects_panel_y"=>io)
            if fmt == :text
                writedlm(io, JWAS.transubstrarr(ids), ',')
            else
                JWAS._write_trace_header(io, ids, "panel", "y", Float32, n, 0, 1)
            end
        end
        for i in 1:n
            generate!(rng,x)
            elapsed += @elapsed JWAS.output_marker_trace!(model, streams, i)
        end
    finally
        elapsed += @elapsed close(io)
    end
    @assert filesize(path) <= plan.estimated_bytes
    return elapsed
end

function parse_row(io, p)
    row = Vector{Float32}(undef,p)
    j = 0
    for token in eachsplit(readline(io), ',')
        j += 1
        row[j] = token == "0.0" ? 0f0 : parse(Float32,token)
    end
    @assert j == p
    return row
end

function read_long(path, ids, n, seed, fmt)
    p = length(ids)
    rng = MersenneTwister(seed)
    x = zeros(Float32,p)
    left = keyed_order(ids,p)
    elapsed = @elapsed stream = fmt == :text ? open(path) : each_marker_draw(path)
    try
        elapsed += @elapsed read_ids = fmt == :text ? split(readline(stream),',') : stream.info.marker_ids
        right = keyed_order(read_ids,p)
        @assert length(left) == length(right) == p
        for i in 1:n
            generate!(rng,x)
            elapsed += @elapsed row = fmt == :text ? parse_row(stream,p) : first(iterate(stream,i))
            @assert length(row) == p
            @assert all(j -> isequal(x[left[j]], row[right[j]]), 1:p)
            if p == 1_000_000 && i in (1, 200, 400)
                for index in findall(!iszero,x)[1:3]
                    j = key(ids[index])
                    push!(EXAMPLES, (;seed,fmt,draw=i,marker_index=j,expected=x[left[j]],actual=row[right[j]]))
                end
            end
        end
        @assert fmt == :text ? eof(stream) : length(stream) == n
    finally
        elapsed += @elapsed close(stream)
    end
    return elapsed
end

function long_main()
    mkpath(DEST)
    mktempdir() do tmp
        JWAS.trace_available_bytes(tmp) > 16*2^30 || error("Need 16 GiB of initial free space.")
        path = joinpath(tmp,"samples")
        for (p,n,seeds) in ((1000,5,(0,)), (1_000_000,400,RUNS))
            ids = ["rs"*lpad(i,7,'0') for i in 1:p]
            for seed in seeds, fmt in (iseven(seed) ? (:binary,:text) : (:text,:binary))
                println("Measuring $p markers, $n draws, seed $seed, $fmt")
                flush(stdout)
                GC.gc()
                elapsed_write = write_long(path, ids, n, seed, fmt)
                bytes = filesize(path)
                GC.gc()
                elapsed_read = read_long(path, ids, n, seed, fmt)
                rm(path)
                p == 1000 && continue
                push!(ROWS,(; test="long",p,seed,pct=1,fmt,draws=n,bytes,elapsed_write,elapsed_read))
                CSV.write(joinpath(DEST, "long_measurements.csv"), DataFrame(ROWS))
                CSV.write(joinpath(DEST, "long_aligned_sample.csv"), DataFrame(EXAMPLES))
            end
        end
    end
end
long_main()
