# Run with julia --project=. --startup-file=no --threads=1 reproduce.jl [destination]
using JWAS, DataFrames, CSV, DelimitedFiles, Random, LinearAlgebra, Statistics
BLAS.set_num_threads(1)
const RUNS = (1201, 1202, 1203)
const DEST = abspath(isempty(ARGS) ? (@__DIR__) : ARGS[1])
const ROWS = NamedTuple[]
const EXAMPLES = NamedTuple[]

# All fixtures use canonical rsNNNNNNN keys or one-based numeric marker IDs.
function key(id)
    name = strip(c -> isspace(c) || c == '"' || c == '\'', string(id))
    startswith(name, "rs") && return parse(Int, chop(name;head=2,tail=0))
    return parse(Int, replace(name, r"\.0+$" => ""))
end

function keyed_order(ids, p)
    @assert length(ids) == p
    order = zeros(Int,p)
    for (j,id) in enumerate(ids)
        i = key(id)
        @assert 1 <= i <= p && order[i] == 0
        order[i] = j
    end
    @assert all(>(0),order) && allunique(order)
    return order
end

# Use the production trace writer. Eight independent samples are enough to
# time output without generating a million-column genotype matrix.
function write_fixture(path, ids, draws, fmt)
    n, p = length(draws), length(ids)
    term = (;name="panel", markerID=ids, nMarkers=p, method="BayesC", ntraits=1,
             trait_names=["y"], annotations=false, α=[draws[1]])
    info = (; output_folder=dirname(path), output_samples_frequency=1, chain_length=n,
             burnin=0, RRM=false, double_precision=false)
    plan = JWAS.plan_marker_traces((;M=[term], MCMCinfo=info), nothing, 1, 0.80, false; format=fmt)
    model = (; M=[term], MCMCinfo=merge(info, (;marker_trace=plan)))
    open(path,"w") do io
        streams = Dict("marker_effects_panel_y"=>io)
        if fmt == :text
            writedlm(io, JWAS.transubstrarr(ids), ',')
        else
            JWAS._write_trace_header(io, ids, "panel", "y", Float32, n, 0, 1)
        end
        for j in 1:n
            term.α[1] = draws[j]
            JWAS.output_marker_trace!(model, streams, j)
        end
    end
    @assert filesize(path) <= plan.estimated_bytes
end

# Bounded CSV reader avoids a large readdlm allocation. Both readers return
# the file header and a separate Float32 vector for each saved draw.
function read_fixture(path, fmt)
    if fmt == :binary
        return each_marker_draw(path) do stream
            stream.info.marker_ids, collect(stream)
        end
    end
    open(path) do io
        ids = split(readline(io), ',')
        rows = Vector{Float32}[]
        for line in eachline(io)
            row = Vector{Float32}(undef,length(ids))
            n = 0
            for token in eachsplit(line, ',')
                n += 1
                row[n] = token == "0.0" ? 0f0 : parse(Float32,token)
            end
            @assert n == length(ids)
            push!(rows,row)
        end
        return ids, rows
    end
end

function fixture(tmp, ids, pct, seed; warmup=false)
    p = length(ids)
    rng = MersenneTwister(seed)
    draws = [zeros(Float32,p) for _ in 1:8]
    for x in draws
        order = randperm(rng,p)
        for j in 1:div(p*pct,100)
            x[order[j]] = 0.005f0 * randn(rng,Float32)
        end
    end
    left = keyed_order(ids,p)
    for fmt in (isodd(seed) ? (:text,:binary) : (:binary,:text))
        path = joinpath(tmp, fmt == :text ? "trace.txt" : "trace.jwas")
        GC.gc()
        elapsed_write = @elapsed write_fixture(path, ids, draws, fmt)
        bytes = filesize(path)
        GC.gc()
        elapsed_read = @elapsed (read_ids, data) = read_fixture(path, fmt)
        right = keyed_order(read_ids,p)
        @assert length(left) == length(right) == p && length(data) == length(draws)
        for j in eachindex(draws)
            @assert length(data[j]) == p
            @assert all(i -> isequal(draws[j][left[i]], data[j][right[i]]), 1:p)
        end
        if !warmup
            push!(ROWS,(;test="trace",p,seed,pct,fmt,draws=length(draws),bytes,elapsed_write,elapsed_read))
            for i in findall(!iszero,draws[1])[1:3]
                idx = key(ids[i])
                push!(EXAMPLES,(;test="trace",seed,pct,fmt,marker_index=idx,
                    expected=Float64(draws[1][left[idx]]),actual=Float64(data[1][right[idx]])))
            end
        end
        rm(path)
    end
end

function fit(tmp, seed, fmt, calls, y, chain_length, burnin)
    global trial = get_genotypes(copy(calls),0.0005; method="BayesC",
        Pi=0.95, estimatePi=false, estimate_variance=false, G_is_marker_variance=true, quality_control=false)
    model = build_model("y = intercept + trial",1.0; estimate_variance=false)
    data = DataFrame(ID=trial.obsID, y=y)
    folder = tempname(tmp)
    GC.gc()
    elapsed_write = @elapsed output = runMCMC(model,data; seed, chain_length, burnin,
        output_samples_frequency=1, output_heritability=false, outputEBV=false,
        marker_trace_format=fmt, output_folder=folder, printout_model_info=false)
    file = joinpath(folder, "MCMC_samples_marker_effects_trial_y." * (fmt == :text ? "txt" : "jwas"))
    bytes = filesize(file)
    GC.gc()
    elapsed_read = @elapsed gwas = GWAS(file)
    return (;output, gwas, file, folder, fmt, bytes, elapsed_write, elapsed_read)
end

function analysis(tmp, seed; warmup=false, n=128, p=8192, chain_length=75, burnin=15)
    rng = MersenneTwister(seed)
    calls = Float32.(rand(rng,0:2,n,p))
    y = randn(rng,n)
    pair = [fit(tmp, seed, fmt, calls, y, chain_length, burnin) for fmt in (isodd(seed) ? (:text,:binary) : (:binary,:text))]
    a,b = pair
    for (tables, column, fields) in (
        ((a.gwas,b.gwas),:marker_ID,[:modelfrequency]),
        ((a.output["marker effects trial"],b.output["marker effects trial"]),:Marker_ID,[:Estimate,:SD,:Model_Frequency]))
        left, right = [keyed_order(t[!,column],p) for t in tables]
        @assert length(left) == length(right) == p
        for field in fields
            @assert isequal(tables[1][left,field], tables[2][right,field])
        end
        if !warmup
            for j in (1,10,210)
                push!(EXAMPLES,(;test=string(first(fields)),seed,pct=5,fmt=:paired,marker_index=j,
                    expected=Float64(tables[1][left[j],first(fields)]),actual=Float64(tables[2][right[j],first(fields)])))
            end
        end
    end
    text, binary = a.fmt == :text ? (a,b) : (b,a)
    exported = export_marker_effects(binary.file,joinpath(tmp,"export.txt"))
    @assert read(exported) == read(text.file)
    rm(exported)
    for r in pair
        if !warmup
            push!(ROWS,(;test="fit",p,seed,pct=5,fmt=r.fmt,draws=chain_length-burnin,bytes=r.bytes,
                         elapsed_write=r.elapsed_write,elapsed_read=r.elapsed_read))
        end
        rm(r.folder;recursive=true)
    end
end

function main()
    mkpath(DEST)
    mktempdir() do tmp
        JWAS.trace_available_bytes(tmp) > 2^30 || error("Need 1 GiB free for the bounded benchmark.")
        fixture(tmp, string.(1:1000), 10, 123; warmup=true)
        analysis(tmp,123; warmup=true)
        for seed in RUNS
            analysis(tmp, seed)
        end
        ids = ["rs"*lpad(i,7,'0') for i in 1:1_000_000]
        for pct in (1,5,10,100), seed in RUNS
            println("Measuring $pct percent nonzero with seed $seed")
            flush(stdout)
            fixture(tmp, ids, pct, seed)
        end
    end
    table = DataFrame(ROWS)
    CSV.write(joinpath(DEST, "measurements.csv"), table)
    CSV.write(joinpath(DEST, "aligned_sample.csv"), DataFrame(EXAMPLES))
    result = combine(groupby(table, [:test,:pct,:fmt]), [:bytes,:elapsed_write,:elapsed_read] .=> median)
    show(stdout, "text/plain",result)
end
abspath(PROGRAM_FILE) == (@__FILE__) && main()
