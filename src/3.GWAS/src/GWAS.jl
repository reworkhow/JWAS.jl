"""
    GWAS(marker_effects_file;header=true)

Accepts a JWAS text trace or a binary trace. Binary draws are processed one at a time.

Compute the model frequency for each marker (the probability the marker is included in the model) using samples of marker effects stored in **marker_effects_file**.
"""
function GWAS(marker_effects_file;header=true)
    println("Compute the model frequency for each marker (the probability the marker is included in the model).")
    file = marker_effects_file
    if _is_binary_trace(file)
        return each_marker_draw(file) do draws
            counts = zeros(Int, draws.info.nmarkers)
            for x in draws
                counts .+= .!iszero.(x)
            end
            ids = header ? draws.info.marker_ids : collect(1:length(counts))
            DataFrame(marker_ID=ids, modelfrequency=counts ./ length(draws))
        end
    end
    if header==true
        samples,markerID =readdlm(file,',',header=true)
    else
        samples=readdlm(file,',')
        markerID = 1:size(samples,2)
    end
    modelfrequency = vec(mean(samples .!= 0.0,dims=1))
    out = DataFrame(marker_ID = vec(markerID), modelfrequency = modelfrequency)
    return out
end

# The historical text reader parses Float32 decimals into Float64.
# Match those exact values in window calculations, including threshold ties.
_gwas_value(x::Float32) = iszero(x) ? Float64(x) : parse(Float64, string(x))
_gwas_value(x::Float64) = x

function _gwas_order(ids, expected)
    ids == expected && return nothing
    lookup = Dict(id => j for (j, id) in enumerate(ids))
    length(lookup) == length(ids) == length(expected) && all(id -> haskey(lookup, id), expected) ||
        throw(ArgumentError("Marker IDs in the trace do not match the model."))
    return [lookup[id] for id in expected]
end

function _with_gwas_draws(f, path, ids)
    if _is_binary_trace(path)
        return each_marker_draw(path) do stream
            order = _gwas_order(stream.info.marker_ids, ids)
            draws = (map(_gwas_value, isnothing(order) ? x : view(x, order)) for x in stream)
            f(draws, stream.info.iterations)
        end
    end
    data, header = readdlm(path, ',', header=true)
    order = _gwas_order(vec(string.(header)), ids)
    cols = isnothing(order) ? axes(data, 2) : order
    f((data[i,cols] for i in axes(data,1)), nothing)
end

function _gwas_genotypes(model, file)
    if model isa AbstractMatrix
        ids = _is_binary_trace(file) ? marker_trace_info(file).marker_ids :
              vec(string.(readdlm(file, ',', header=true)[2]))
        return model, ids, axes(model, 1)
    end
    term = first(model.M)
    if length(model.M) > 1 && _is_binary_trace(file)
        name = marker_trace_info(file).genotype
        term = only(filter(t -> t.name == name, model.M))
    end
    if term.storage_mode === :stream
        return term.stream_backend, term.markerID, term.obsID
    elseif term.output_genotypes isa AbstractMatrix && size(term.output_genotypes, 2) > 0
        return term.output_genotypes, term.markerID, model.output_ID
    else
        return term.genotypes, term.markerID, term.obsID
    end
end

_gwas_bv(X::AbstractMatrix, effects, cols) = X[:,cols] * effects[cols]
_gwas_bv(X::AbstractMatrix, effects) = X * effects
function _gwas_bv(X::Packed2BitBackend, effects, cols=eachindex(effects))
    scores = zeros(Float64, X.nObs)
    marker = similar(scores)
    for j in cols
        iszero(effects[j]) && continue
        decode_marker!(marker, X, j)
        BLAS.axpy!(effects[j], marker, scores)
    end
    return scores
end

function _window_samples(file, ids, X, windows, local_EBV, nind)
    _with_gwas_draws(file, ids) do samples, _
        nWindows = length(windows)
        winVar = zeros(length(samples), nWindows)
        winVarProps = similar(winVar)
        localEBV = local_EBV ? zeros(nind, nWindows) : nothing
        @showprogress desc="running GWAS..." for (i, α) in enumerate(samples)
            genVar = var(_gwas_bv(X, α))
            for (j, cols) in enumerate(windows)
                values = _gwas_bv(X, α, cols)
                winVar[i,j] = var(values)
                winVarProps[i,j] = winVar[i,j] / genVar
                if local_EBV
                    localEBV[:,j] += (values - localEBV[:,j]) / i
                end
            end
        end
        return winVar, winVarProps, localEBV
    end
end

function _window_correlations(files, ids, X, windows)
    _with_gwas_draws(files[1], ids) do x, iters1
        _with_gwas_draws(files[2], ids) do y, iters2
            length(x) == length(y) || throw(ArgumentError("GWAS requires paired marker draws."))
            if iters1 !== nothing && iters2 !== nothing && iters1 != iters2
                throw(ArgumentError("GWAS requires matching marker trace iterations."))
            end
            gcov = zeros(length(x), length(windows))
            gcor = similar(gcov)
            @showprogress desc="calculating genomic correlation..." for (i, pair) in enumerate(zip(x,y))
                for (j, cols) in enumerate(windows)
                    a, b = _gwas_bv(X, pair[1], cols), _gwas_bv(X, pair[2], cols)
                    gcov[i,j], gcor[i,j] = cov(a,b), cor(a,b)
                end
            end
            return gcov, gcor
        end
    end
end

"""
    GWAS(model,map_file,marker_effects_file...;
         window_size = "1 Mb",sliding_window = false,
         GWAS = true, threshold = 0.001,
         genetic_correlation = false,
         header = true)

run genomic window-based GWAS

* MCMC samples of marker effects are stored in **marker_effects_file** as comma-separated text or JWAS binary data.
* **model** is either the model::MME used in analysis or the genotype cavariate matrix M::Array
* **map_file** has the (sorted) marker position information with delimiter ','. If the map file is not provided,
  i.e., **map_file**=`false`, a fake map file will be generated with **window_size** markers in each 1 Mb window, and
  each 1 Mb window will be tested.
* If two **marker_effects_file** are provided, and **genetic_correlation** = true, genomic correlation for each window is calculated.
* Statistics are computed for nonoverlapping windows of size *window_size* by default.
  If **sliding_window** = true, those for overlapping sliding windows are calculated.
* map file format:

```
markerID,chromosome,position
m1,1,16977
m2,1,434311
m3,1,1025513
m4,2,70350
m5,2,101135
```

"""
function GWAS(mme,map_file,marker_effects_file::AbstractString...;
              #window
              window_size = "1 Mb",sliding_window = false,
              #GWAS
              GWAS = true, threshold = 0.001,
              #genetic correlation
              genetic_correlation = false,
              #local EBV
              local_EBV = false,
              #misc
              header = true, output_winVarProps = false)

    if typeof(window_size) == String
        if split(window_size)[2] != "Mb"
            error("The format for window_size is \"1 Mb\".")
        end
    end
    X, snpID, individual_ids = _gwas_genotypes(mme, first(marker_effects_file))
    nmarkers = length(snpID)
    columns = Dict(id => j for (j,id) in enumerate(snpID))
    length(columns) == nmarkers || throw(ArgumentError("GWAS requires unique marker IDs."))
    (X isa Packed2BitBackend ? X.nMarkers : size(X,2)) == nmarkers ||
        throw(ArgumentError("The genotype matrix and marker IDs have different sizes."))
    if map_file === false && window_size isa Integer
        window_size > 0 || throw(ArgumentError("window_size must be positive."))
        mapfile = DataFrame(markerID=snpID, chromosome=fill("1", nmarkers),
                            position=[1 + div(j * 1_000_000, window_size) for j in 0:nmarkers-1])
        window_size = "1 Mb"
    else
        mapfile = CSV.read(map_file, DataFrame, header=header, types=Dict(1=>String, 2=>String, 3=>Int64))
        # Drop map markers removed by QC, then identify each genotype column by ID.
        mapfile = mapfile[map(id -> haskey(columns, id), mapfile[!,1]), :]
    end
    mapcols = [columns[id] for id in mapfile[!,1]]
    length(mapcols) == nmarkers && allunique(mapcols) ||
        throw(ArgumentError("The map must contain each model marker exactly once."))
    window_size_bp = Int64(parse(Float64,split(window_size)[1])*1_000_000)
    window_size_bp > 0 || throw(ArgumentError("window_size must be positive."))

    chr     = mapfile[:,2]
    pos     = mapfile[:,3]

    window_size_nSNPs   = Array{Int64,1}()  #save number of markers in ith window for all windows
    window_chr          = Array{String,1}() #1
    window_pos_start    = Array{Int64,1}()  #1_000_000
    window_pos_end      = Array{Int64,1}()  #2_000_000
    window_snp_start    = Array{Int64,1}()  #1_314_314
    window_snp_end      = Array{Int64,1}()  #1_999_003
    window_column_start = Array{Int64,1}()  #101
    window_column_end   = Array{Int64,1}()  #200

    # Walk each chromosome once. Window endpoints are half-open.
    first_chr = 1
    seen_chromosomes = Set{String}()
    while first_chr <= nmarkers
        chromosome = chr[first_chr]
        chromosome in seen_chromosomes && throw(ArgumentError("Chromosomes must be contiguous in the map."))
        push!(seen_chromosomes, chromosome)
        last_chr = first_chr
        while last_chr < nmarkers && chr[last_chr+1] == chromosome
            last_chr += 1
        end
        issorted(view(pos, first_chr:last_chr)) ||
            throw(ArgumentError("GWAS requires a map sorted by position within chromosome."))
        start = stop = first_chr
        while start <= last_chr
            left = sliding_window ? pos[start] : fld(pos[start], window_size_bp) * window_size_bp
            right = left + window_size_bp
            while stop <= last_chr && pos[stop] < right
                stop += 1
            end
            push!(window_snp_start,pos[start])
            push!(window_snp_end,pos[stop-1])
            push!(window_column_start,start)
            push!(window_column_end,stop-1)
            push!(window_chr, chromosome)
            push!(window_pos_start,left)
            push!(window_pos_end,right)
            push!(window_size_nSNPs,stop-start)
            if sliding_window
                # The right endpoint is excluded. A marker on that boundary
                # needs another window. Keep co-located markers together.
                stop > last_chr && break
                while start <= last_chr && pos[start] == left
                    start += 1
                end
            else
                start = stop
            end
        end
        first_chr = last_chr+1
    end
    windows = [view(mapcols, a:b) for (a,b) in zip(window_column_start, window_column_end)]

    out=[]
    winVarProps_out=[]
    if GWAS == true
        println("Compute the posterior probability of association of the genomic window that explains more than ",threshold," of the total genetic variance.")
        for i in 1:length(marker_effects_file)
            nWindows = length(windows)
            winVar, winVarProps, localEBV = _window_samples(
                marker_effects_file[i], snpID, X, windows, local_EBV, length(individual_ids))
            writedlm("MCMC_samples_local_genomic_variance"*string(i)*".txt",winVar,',')
            if local_EBV == true
                df= DataFrame(localEBV, :auto)
                rename!(df,Symbol.("w".*string.(1:nWindows)))
                CSV.write("localEBV"*string(i)*".txt",hcat(DataFrame(ID=individual_ids),df))
            end
            winVarProps[isnan.(winVarProps)] .= 0.0 #replace NaN caused by situations no markers are included in the model
            WPPA, prop_genvar = vec(mean(winVarProps .> threshold,dims=1)), vec(mean(winVarProps,dims=1))
            prop_genvar = round.(prop_genvar*100,digits=6)
            winVarmean = vec(mean(winVar,dims=1))
            winVarstd  = vec(std(winVar,dims=1))

            srtIndx = sortperm(WPPA,rev=true)

            outi = DataFrame(trait  = fill(i,length(WPPA))[srtIndx],
                            window = (1:length(WPPA))[srtIndx],
                            chr    = window_chr[srtIndx],
                            wStart = window_pos_start[srtIndx],
                            wEnd   = window_pos_end[srtIndx],
                            start_SNP = window_snp_start[srtIndx],
                            end_SNP   = window_snp_end[srtIndx],
                            numSNP  = window_size_nSNPs[srtIndx],
                            estimateGenVar  = winVarmean[srtIndx],
                            stdGenVar     = winVarstd[srtIndx],
                            prGenVar = prop_genvar[srtIndx],
                            WPPA     = WPPA[srtIndx],
                            PPA_t  = cumsum(WPPA[srtIndx]) ./ (1:length(WPPA)))
             push!(out,outi)
             outfile="GWAS_"*replace(string.(marker_effects_file[i]),"/"=>"_")
             CSV.write(endswith(outfile, ".jwas") ? outfile * ".txt" : outfile, outi)
             if output_winVarProps
                  push!(winVarProps_out,winVarProps)
             end
        end
    end
    if genetic_correlation == true && length(marker_effects_file) ==2
            gcov, gcor = _window_correlations(marker_effects_file, snpID, X, windows)
            gcov[isnan.(gcov)] .= 0.0
            gcor[isnan.(gcor)] .= 0.0
            writedlm("MCMC_samples_local_genomic_covariance"*".txt",gcov,',')

            gcovmean,gcovstd = vec(mean(gcov,dims=1)),vec(std(gcov,dims=1))
            gcormean,gcorstd = vec(mean(gcor,dims=1)),vec(std(gcor,dims=1))
            outi = DataFrame(trait  = fill("cor(t1,t2)",length(gcormean)),
                            window = (1:length(gcormean)),
                            chr    = window_chr,
                            wStart = window_pos_start,
                            wEnd   = window_pos_end,
                            start_SNP = window_snp_start,
                            end_SNP   = window_snp_end,
                            numSNP   = window_size_nSNPs,
                            estimate_cov = gcovmean,
                            std_cov      = gcovstd,
                            estimate_cor = gcormean,
                            std_cor      = gcorstd)
             push!(out,outi)
             outfile="GWAS_"*replace(string.(marker_effects_file[1]),"/"=>"_")*"_"*replace(string.(marker_effects_file[2]),"/"=>"_")
             CSV.write(endswith(outfile, ".jwas") ? outfile * ".txt" : outfile, outi)
    end
    return output_winVarProps ? (Tuple(out),Tuple(winVarProps_out)) : Tuple(out)
end

function GWAS(marker_effects_file::AbstractString,map_file::AbstractString,mme;
             header=true,
             window_size="1 Mb",
             threshold=0.001,
             sliding_window = false,
             output_winVarProps=false,
             local_EBV = false)
     GWAS(mme,map_file,marker_effects_file,
                  header=header,
                  window_size=window_size,
                  threshold=threshold,
                  sliding_window = sliding_window,
                  output_winVarProps=output_winVarProps,
                  local_EBV = local_EBV)
end


export GWAS
