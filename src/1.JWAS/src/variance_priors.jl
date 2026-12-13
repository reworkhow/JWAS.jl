# These checks operate on the small trait or effect covariance matrices only.
# Dimension zero denotes a scalar variance. A one-dimensional inverse-Wishart
# (for example, a single random term) still uses a 1-by-1 matrix.
function checked_covariance(value, dimension, name, T=Float64)
    if dimension == 0
        if value isa AbstractMatrix && size(value) == (1, 1)
            value = only(value)
        end
        value isa Real && !(value isa Bool) ||
            throw(ArgumentError("$name must be a scalar variance."))
        result = T(value)
        isfinite(result) && result > 0 ||
            throw(ArgumentError("$name must be finite and positive in $T."))
    else
        value isa AbstractMatrix && size(value) == (dimension, dimension) ||
            throw(ArgumentError("$name must be a $dimension by $dimension covariance matrix."))
        all(x -> x isa Real && isfinite(x), value) && issymmetric(value) ||
            throw(ArgumentError("$name must be real, finite and symmetric."))
        result = Matrix{T}(value)
        all(isfinite, result) && isposdef(result) ||
            throw(ArgumentError("$name must be finite and positive definite in $T."))
    end
    return result
end

# JWAS adds the covariance dimension to the user's df for an inverse-Wishart.
# Independent variances use scaled inverse chi-square priors instead.
function variance_df(df, dimension, name, estimate; constraint=false)
    df isa Real && !(df isa Bool) || throw(ArgumentError("$name df must be a real number."))
    df = Float64(df)
    minimum_df = dimension == 0 || constraint ? 2 : 1
    if estimate && !(isfinite(df) && df > minimum_df)
        throw(ArgumentError("$name requires finite df > $minimum_df for a finite prior mean."))
    end
    return df + dimension
end

function variance_scale(value, df, name, T=Float64; constraint=false)
    dimension = value isa AbstractMatrix ? size(value, 1) : 0
    if dimension == 0 || constraint
        scale = (constraint ? Diagonal(value) : value) * ((df - 2) / df)
    else
        scale = value * (df - dimension - 1)
    end
    checked = checked_covariance(scale, dimension, "$name prior scale (check df)", T)
    return constraint ? Diagonal(checked) : checked
end

function prepare_variance!(prior, dimension, name, T)
    # Automatic categorical defaults and structural equations can change the
    # estimation or constraint flag after the model was constructed.
    constraint = prior.constraint
    constraint && dimension == 0 && throw(ArgumentError("$name constraint=true requires multiple traits."))
    base_df = prior.df - dimension
    variance_df(base_df, dimension, name, prior.estimate_variance; constraint)
    df = constraint ? base_df : prior.df
    value = checked_covariance(prior.val, dimension, name, T)
    scale = prior.estimate_variance ? variance_scale(value, df, name, T; constraint) : false
    prior.val, prior.df, prior.scale = value, df, scale
    return nothing
end
