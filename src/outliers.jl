"""
    detect_outliers(vec::AbstractVector; b=2)
    detect_outliers(mat::Matrix; b=2)

Detect outliers in time-series data using a moving median approach.

For vectors, uses the interquartile range (IQR) criterion on deviations from
the moving median. For matrices, computes the residuals from the moving median
of each column, converts them to robust Mahalanobis distances with the OGK
estimator (see [`ogk`](@ref)), and flags the distances that exceed the upper
Tukey fence (Q3 + 1.5 IQR).

# Arguments
- `vec`/`mat`: Time-series data as vector or matrix
- `b`: Bandwidth for moving median (default: 2)

# Returns
- Vector of indices where outliers are detected
"""
function detect_outliers(vec::AbstractVector;
                         b::Int=2)
    n = length(vec)
    if n < 2*b+1 return Int[] end
    i = moving_median_indices(n;b=b)
    pred = moving_median(vec,i)
    d = pred .- vec
    Q1 = Statistics.quantile(d,0.25)
    Q3 = Statistics.quantile(d,0.75)
    IQR = Q3 - Q1
    ll = Q1 - 1.5 * IQR
    ul = Q3 + 1.5 * IQR
    outliers = @. d > ul || d < ll
    return findall(outliers)
end

function detect_outliers(mat::Matrix;
                         b::Int=2)
    n = size(mat,1)
    if n < 2*b+1 return Int[] end
    i = moving_median_indices(n;b=b)
    pred = moving_median(mat,i)
    d = sqrt.(ogk(pred .- mat).d2)
    return detect_outliers(d;b=b)
end
export detect_outliers

# MAD, scaled to be consistent with the standard deviation of a normal
# distribution. Quantised (low count) data can have a MAD of zero, in which
# case the scaled mean absolute deviation is used instead. If that is zero too,
# all values are equal and the scale is set to 1.
function robust_scale(x::AbstractVector)
    a = abs.(x .- Statistics.median(x))
    s = 1.4826 * Statistics.median(a)
    if s > 0
        return s
    end
    s = 1.2533 * Statistics.mean(a)
    return s > 0 ? s : 1.0
end

"""
    ogk(X)

Orthogonalised Gnanadesikan-Kettenring (OGK) estimate of location and scatter
of the rows of `X` (n observations × p variables), after Maronna, R.A. and
Zamar, R.H. (2002) "Robust estimates of location and dispersion for
high-dimensional datasets", Technometrics 44(4):307-317.

1. Scale each column by its median absolute deviation (MAD).
2. Estimate each pairwise correlation from the identity
   cov(x,y) = [s(x+y)² - s(x-y)²]/4, where s is the MAD.
3. Rotate the data onto the eigenvectors of the resulting matrix, which
   makes the estimate positive semi-definite.
4. Take the coordinatewise median and MAD of the rotated scores.

OGK is deterministic and takes O(n p²) time.

# Returns
A named tuple with the fields
- `location`: robust location vector
- `scatter`: robust covariance matrix
- `d2`: squared robust Mahalanobis distances of the rows of `X`
"""
function ogk(X::AbstractMatrix{<:Real})
    X = Matrix{Float64}(X)
    p = size(X,2)
    D = [robust_scale(c) for c in eachcol(X)]
    Y = X ./ transpose(D)
    U = Matrix{Float64}(LinearAlgebra.I,p,p)
    for j in 1:p, k in j+1:p
        U[j,k] = U[k,j] = (robust_scale(Y[:,j] .+ Y[:,k])^2 -
                           robust_scale(Y[:,j] .- Y[:,k])^2)/4
    end
    E = LinearAlgebra.eigen(LinearAlgebra.Symmetric(U)).vectors
    Z = Y * E
    m = [Statistics.median(c) for c in eachcol(Z)]
    s = [robust_scale(c) for c in eachcol(Z)]
    d2 = vec(sum(abs2, (Z .- transpose(m)) ./ transpose(s); dims=2))
    A = D .* E  # maps rotated scores back to the original variables
    return (location = A * m,
            scatter = A * LinearAlgebra.Diagonal(s.^2) * transpose(A),
            d2 = d2)
end
export ogk

"""
    detect_outliers!(run::Vector{Sample}; channels=getChannels(run), include_samples=false)
    detect_outliers!(run::Vector{Sample}, method::KJmethod; include_samples=false)

Detect and flag outliers in a run of samples (in-place modification). By
default, detection is performed only for samples whose group is not `"sample"`;
set `include_samples=true` to include those samples too.

Resets the `outlier` column in every sample's data frame, then marks detections
in the blank and signal windows of the selected samples.

# Arguments
- `run`: Vector of samples to process
- `channels`/`method`: Channels to use for outlier detection, or method from which to extract channels
- `include_samples`: If true, also detect outliers in samples (not just standards)
"""
function detect_outliers!(run::Vector{Sample};
                          channels::AbstractVector=getChannels(run),
                          include_samples::Bool=true)
    for samp in run
        samp.dat.outlier = falses(size(samp.dat,1))
        if samp.group !== "sample" || include_samples
            blk = bwinData(samp)
            win2outliers!(samp,blk[:,channels],:bwin)
            sig = swinData(samp)
            win2outliers!(samp,sig[:,channels],:swin)
        end
    end
end
function detect_outliers!(run::Vector{Sample}, 
                          method::KJmethod;
                          include_samples::Bool=true)
    ch = getChannels(method)
    detect_outliers!(run;channels=ch,include_samples=include_samples)
end
export detect_outliers!

function reject_outliers(df::AbstractDataFrame)
    return df[.!df.outlier,:]
end

function win2outliers!(samp::Sample,
                       df::AbstractDataFrame,
                       window::Symbol)
    i = []
    for win in getfield(samp,window)
        append!(i,collect(win[1]:win[2]))
    end
    M = Matrix(df)
    if all(M .> 0)
        L = log.(M)
        x = L[:,1] .- L[:,2:end]
    else
        x = sum(eachcol(M))
    end
    outliers = detect_outliers(x)
    samp.dat.outlier[i[outliers]] .= true
end

"""
    moving_median_indices(n::Int; b=2)

Generate index matrix for moving median calculation.

# Arguments
- `n`: Length of the time series
- `b`: Bandwidth (default: 2)

# Returns
- Matrix of indices where each row contains the indices for computing the moving median at that position
"""
function moving_median_indices(n::Int;b::Int=2)
    offset = [collect(-b:-1);collect(1:b)]
    i = collect(1:n)
    out = i .+ offset[1]
    for o in offset[2:end]
        out = hcat(out,i .+ o)
    end
    for j in 1:b
        out[j,1:b+1-j] .= out[j,end] .+ 1 .- out[j,1:b+1-j]
    end
    for j in n-b+1:n
        out[j,b+1+n-j:2*b] .= out[j,1] .- collect(1:b+j-n)
    end
    return out
end
export moving_median_indices

function moving_median(vec::AbstractVector, i::Matrix{Int})
    n = length(vec)
    return [Statistics.median(vec[i[j, :]]) for j in 1:n]
end
function moving_median(mat::Matrix, i::Matrix{Int})
    out = copy(mat)
    for j in 1:size(mat,2)
        out[:,j] = moving_median(mat[:,j],i)
    end
    return out
end
