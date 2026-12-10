"""
    sweepcov(net::AbstractMatrix, blank::AbstractMatrix; persweep=true)

Estimate a separate covariance matrix for every sweep (row) of the three
blank-corrected signals in the columns of `net`, given the corresponding
blank estimates in `blank`.

The noise of LA-ICP-MS signals grows with their intensity. It is modelled
as a counting term, proportional to the gross (net + blank) signal, plus a
multiplicative ("flicker") term, proportional to the square of the net
signal, which is correlated between the channels:

    var_ij = α_j ĝ_ij + R_jj m_ij²
    cov_ijk = R_jk m_ij m_ik

where ĝ and m are leave-one-out running medians of the gross and net
signals. The parameters are fitted to the second differences
`e_i = z_i - (z_{i-1}+z_{i+1})/2`, which remove locally linear trends. For
noise that is independent between sweeps, and whose covariance changes
linearly over three adjacent sweeps, `E[e_ij e_ik] = 1.5 cov_ijk`, where
`1.5 = 1² + (1/2)² + (1/2)²` is the sum of the squared weights. `α_j` and
`R_jj` are fitted by iteratively reweighted non-negative least squares, and
`R_jk` by weighted least squares of the products of the standardised second
differences. R is made positive semi-definite by eigenvalue clipping.

Positively autocorrelated noise biases the estimates downwards: with lag-k
autocorrelations `ρ_k`, `E[e_ij²] = σ_ij² (1.5 - 2ρ_1 + 0.5ρ_2)`, so that, for
example, `ρ_1 = 0.3` (with `ρ_2 = ρ_1²`) underestimates the variance by about
37%. This bias is not corrected here.

Falls back to the constant covariance matrix of `df2cov` when
`persweep` is `false`, when there are fewer than 10 sweeps, or
when the estimates are not finite or not positive.

# Returns
- Named tuple `(v1,v2,v3,s12,s13,s23)` of per-sweep variances and
  covariances
"""
function sweepcov(net::AbstractMatrix,
                  blank::AbstractMatrix;
                  persweep::Bool=true)
    ns, nc = size(net)
    fallback = () -> covmat2vectors(df2cov(Matrix(net)),ns)
    if !persweep || ns < 10 || nc != 3
        return fallback()
    end
    m = hcat([loo_runmedian(net[:,j]) for j in 1:nc]...)
    g = m .+ blank
    for j in 1:nc # gross signals must be positive
        floor = 1e-6*maximum(abs.(g[:,j]))
        g[:,j] = max.(g[:,j],floor > 0 ? floor : eps())
    end
    # second differences and the signal levels at which they are taken
    i = 2:ns-1
    e = net[i,:] .- (net[i.-1,:] .+ net[i.+1,:])./2
    gi = g[i,:]
    mi = m[i,:]
    alpha = zeros(nc)
    R = zeros(nc,nc)
    for j in 1:nc
        alpha[j], R[j,j] = fit_counting_flicker(e[:,j].^2 ./ 1.5,
                                                gi[:,j],mi[:,j].^2)
    end
    v = [alpha[j].*gi[:,j] .+ R[j,j].*mi[:,j].^2 for j in 1:nc]
    # e.g. a channel that is zero throughout
    all(all(isfinite.(x)) && all(x .> 0) for x in v) || return fallback()
    for j in 1:nc, k in j+1:nc
        # standardised products, and the fraction of the product that is
        # explained by the multiplicative noise if R_jk = 1
        y = @. e[:,j]*e[:,k]/(1.5*sqrt(v[j]*v[k]))
        f = @. mi[:,j]*mi[:,k]/sqrt(v[j]*v[k])
        den = sum(f.^2)
        R[j,k] = R[k,j] = den > 0 ? sum(f.*y)/den : 0.0
    end
    F = LinearAlgebra.eigen(LinearAlgebra.Symmetric(R))
    R = F.vectors * LinearAlgebra.Diagonal(max.(F.values,0.0)) * F.vectors'
    v = [alpha[j].*g[:,j] .+ R[j,j].*m[:,j].^2 for j in 1:nc]
    s12 = R[1,2].*m[:,1].*m[:,2]
    s13 = R[1,3].*m[:,1].*m[:,3]
    s23 = R[2,3].*m[:,2].*m[:,3]
    out = (v1=v[1],v2=v[2],v3=v[3],s12=s12,s13=s13,s23=s23)
    ok = all(all(isfinite.(x)) for x in out) && all(all(x .> 0) for x in v)
    return ok ? out : fallback()
end
export sweepcov

# fit y ≈ α·g + β·x by non-negative least squares, iteratively reweighting
# the rows by the inverse of the fitted values, because the variance of a
# squared difference is proportional to the square of its expectation
function fit_counting_flicker(y::AbstractVector,
                              g::AbstractVector,
                              x::AbstractVector;
                              niter::Int=10)
    w = 1 ./ g # first pass: rows count equally if the noise is counting noise
    alpha, beta = nnls2(y.*w,g.*w,x.*w)
    for it in 1:niter
        fitted = @. alpha*g + beta*x
        all(fitted .> 0) || break
        w = 1 ./ fitted
        alpha, beta = nnls2(y.*w,g.*w,x.*w)
    end
    return alpha, beta
end

# two-parameter non-negative least squares fit of y ≈ a·x1 + b·x2
function nnls2(y::AbstractVector,
               x1::AbstractVector,
               x2::AbstractVector)
    a, b = hcat(x1,x2) \ y
    if a >= 0 && b >= 0
        return a, b
    end
    a1 = max(sum(x1.*y)/sum(x1.^2),0.0)
    b2 = max(sum(x2.*y)/sum(x2.^2),0.0)
    ss1 = sum((y .- a1.*x1).^2)
    ss2 = sum((y .- b2.*x2).^2)
    return ss1 <= ss2 ? (a1, 0.0) : (0.0, b2)
end

# running median of the w neighbours on either side of each element,
# excluding the element itself
function loo_runmedian(x::AbstractVector;
                       w::Int=2)
    n = length(x)
    out = similar(x,Float64)
    for i in 1:n
        neighbours = [x[k] for k in max(1,i-w):min(n,i+w) if k != i]
        out[i] = Statistics.median(neighbours)
    end
    return out
end

function covmat2vectors(E::AbstractMatrix,
                        ns::Int)
    return (v1=fill(E[1,1],ns),v2=fill(E[2,2],ns),v3=fill(E[3,3],ns),
            s12=fill(E[1,2],ns),s13=fill(E[1,3],ns),s23=fill(E[2,3],ns))
end
