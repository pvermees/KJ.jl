# Written by Claude Opus 5.5 using the prompt "implement the FAST-MCD algorithm in Julia".

# Minimum Covariance Determinant (MCD) estimator, computed with the
# FAST-MCD algorithm of Rousseeuw and Van Driessen (1999, Technometrics 41:212-223),
#
# The MCD looks for the h observations (out of n) whose classical covariance
# matrix has the smallest determinant. Their mean and covariance are robust
# estimates of location and scatter, with a breakdown point of up to 50%.

"""
    fast_mcd(X; h=0, num_starts=500, nbest=10, nsub=600,
             max_c_steps=100, reweight_quantile=0.975)

Robust location and scatter of the rows of `X` (n observations × p variables)
using the FAST-MCD algorithm.

# Algorithm
1. `num_starts` initial h-subsets are built from random (p+1)-subsets, which are
   enlarged with random observations until their covariance matrix is
   non-singular.
2. Two concentration steps ("C-steps") are applied to each start. When `n > nsub`,
   this stage runs on a random subsample of `nsub` observations to save time.
3. The `nbest` candidates with the smallest determinant are iterated to
   convergence on the full data set. The best of these is the raw MCD solution.
4. The raw scatter matrix is multiplied by a consistency factor (so that it
   estimates the covariance matrix for multivariate normal data). Then a
   reweighting step recomputes the classical mean and covariance of all
   observations whose robust squared distance is below the `reweight_quantile`
   quantile of the χ²(p) distribution.

For `p == 1` the exact univariate MCD is computed instead (the contiguous
window of h sorted values with the smallest variance). For `h == n` the result
is the classical mean and covariance.

Subsets whose covariance matrix is singular (e.g. more than h observations on a
hyperplane, the "exact fit" situation) are never accepted. A C-step that would
produce one stops at the previous, non-singular subset.

# Arguments
- `X`: data matrix, rows are observations. It must contain no `NaN`/`Inf` values,
  and n must be greater than p.
- `h`: subset size, between `(n+p+1)÷2` (the default, maximum breakdown point)
  and `n`.
- `num_starts`: number of random initial subsets.
- `nbest`: number of candidates refined to convergence on the full data.
- `nsub`: maximum (sub)sample size for the initial stage.
- `max_c_steps`: maximum number of C-steps per candidate in the final stage.
- `reweight_quantile`: χ²(p) quantile used as the cutoff in the reweighting step.

# Returns
A named tuple with the fields
- `location`, `scatter_raw`: raw MCD mean and covariance of the h-subset
- `scatter`: `scatter_raw` multiplied by the consistency factor
- `location_reweighted`, `scatter_reweighted`: reweighted estimates
- `logdet`: log-determinant of `scatter_raw`
- `support`: sorted indices of the h observations in the optimal subset
- `h`: the subset size used

Random subsets are drawn from the global random number generator, so results
are reproducible after `Random.seed!`.
"""
function fast_mcd(X::AbstractMatrix{<:Real};
                  h::Int=0,
                  num_starts::Int=500,
                  nbest::Int=10,
                  nsub::Int=600,
                  max_c_steps::Int=100,
                  reweight_quantile::Real=0.975,
                  seed::Number=0)
    Random.Random.seed!(seed)
    X = Matrix{Float64}(X)
    n, p = size(X)
    if p < 1
        throw(ArgumentError("X must have at least one column"))
    end
    if n <= p
        throw(ArgumentError("FAST-MCD needs more observations (n=$n) " *
                            "than variables (p=$p)"))
    end
    if !all(isfinite, X)
        throw(ArgumentError("X contains NaN or Inf values"))
    end
    hmin = div(n + p + 1, 2)
    h = (h == 0) ? hmin : h
    if !(hmin <= h <= n)
        throw(ArgumentError("h=$h must lie between $hmin and n=$n"))
    end

    if h == n
        support = collect(1:n)
        mu, S = mcd_mean_cov(X, support)
    elseif p == 1
        mu, S, support = mcd_univariate(vec(X), h)
    else
        mu, S, support = mcd_search(X, h;
                                    num_starts=num_starts, nbest=nbest,
                                    nsub=nsub, max_c_steps=max_c_steps)
    end

    C = LinearAlgebra.cholesky(LinearAlgebra.Symmetric(S); check=false)
    if !LinearAlgebra.issuccess(C)
        error("The MCD scatter matrix is singular: at least h=$h of the " *
              "n=$n observations lie on a hyperplane, or a variable is constant.")
    end

    # consistency correction: match the median robust distance to that of χ²(p)
    chi2 = Distributions.Chisq(p)
    d2 = mahalanobis_sq(X, mu, C)
    factor = Statistics.median(d2) / Distributions.quantile(chi2, 0.5)
    scatter = factor .* S

    # reweighting step
    d2c = d2 ./ factor
    keep = findall(d2c .<= Distributions.quantile(chi2, reweight_quantile))
    mu_rw, S_rw = mu, scatter
    if length(keep) > p
        m, s = mcd_mean_cov(X, keep)
        if LinearAlgebra.isposdef(LinearAlgebra.Symmetric(s))
            mu_rw, S_rw = m, s
        end
    end

    return (location = mu,
            scatter_raw = S,
            scatter = scatter,
            location_reweighted = mu_rw,
            scatter_reweighted = S_rw,
            logdet = LinearAlgebra.logdet(C),
            support = sort(support),
            h = h)
end
export fast_mcd

"""
    mahalanobis_sq(X, mu, C)

Squared Mahalanobis distances of the rows of `X` from the location `mu`, given
the Cholesky factorisation `C` of the scatter matrix. This takes O(n p²) time
and O(n p) memory, so no n × n matrix is formed.
"""
function mahalanobis_sq(X::AbstractMatrix,
                        mu::AbstractVector,
                        C::LinearAlgebra.Cholesky)
    Z = (X .- transpose(mu)) / C.U   # row i: (x_i - mu)' U⁻¹
    return vec(sum(abs2, Z; dims=2))
end

# mean vector and covariance matrix of the rows of X selected by idx
function mcd_mean_cov(X::AbstractMatrix, idx::AbstractVector{<:Integer})
    Xi = X[idx, :]
    mu = vec(Statistics.mean(Xi; dims=1))
    S = Statistics.cov(Xi; dims=1)
    return mu, S
end

# Cholesky factor and log-determinant of a covariance matrix,
# or (nothing, Inf) if it is not positive definite
function mcd_chol(S::AbstractMatrix)
    C = LinearAlgebra.cholesky(LinearAlgebra.Symmetric(S); check=false)
    if LinearAlgebra.issuccess(C)
        return C, LinearAlgebra.logdet(C)
    else
        return nothing, Inf
    end
end

# indices of the h observations closest to mu in the metric of C
function mcd_closest(X::AbstractMatrix, mu::AbstractVector,
                     C::LinearAlgebra.Cholesky, h::Int)
    d2 = mahalanobis_sq(X, mu, C)
    return collect(partialsortperm(d2, 1:h))
end

# Exact univariate MCD: among the contiguous windows of h sorted values,
# choose the one with the smallest variance.
function mcd_univariate(x::AbstractVector, h::Int)
    n = length(x)
    order = sortperm(x)
    xs = x[order]
    s1 = cumsum([0.0; xs])        # running sums for O(n) window variances
    s2 = cumsum([0.0; xs .^ 2])
    best_j, best_ss = 1, Inf
    for j in 1:(n - h + 1)
        sum1 = s1[j + h] - s1[j]
        sum2 = s2[j + h] - s2[j]
        ss = sum2 - sum1^2 / h    # sum of squared deviations from the mean
        if ss < best_ss
            best_j, best_ss = j, ss
        end
    end
    support = order[best_j:(best_j + h - 1)]
    mu, S = mcd_mean_cov(reshape(x, n, 1), support)
    return mu, S, support
end

# Initial h-subset: start from a random (p+1)-subset and add random
# observations until its covariance matrix is non-singular. Then take the h
# observations closest to its mean. Returns nothing if no non-singular
# subset is found.
function mcd_initial_subset(X::AbstractMatrix, h::Int)
    n, p = size(X)
    perm = Distributions.sample(1:n, n; replace=false)   # random order
    k = p + 1
    while k <= n
        mu, S = mcd_mean_cov(X, view(perm, 1:k))
        C, _ = mcd_chol(S)
        if !isnothing(C)
            return mcd_closest(X, mu, C, h)
        end
        k += 1
    end
    return nothing
end

# Apply up to maxit C-steps starting from the h-subset H. Each C-step keeps the
# h observations closest to the current mean, which never increases the
# determinant. Stops when the subset no longer changes, the determinant no
# longer decreases, or the new subset would be singular.
# Returns (logdet, mu, S, H), or nothing if H itself is singular.
function mcd_csteps(X::AbstractMatrix, H::AbstractVector{<:Integer},
                    h::Int, maxit::Int)
    mu, S = mcd_mean_cov(X, H)
    C, ld = mcd_chol(S)
    if isnothing(C)
        return nothing
    end
    H = sort(H)
    for _ in 1:maxit
        Hnew = sort(mcd_closest(X, mu, C, h))
        if Hnew == H
            break
        end
        mu_new, S_new = mcd_mean_cov(X, Hnew)
        C_new, ld_new = mcd_chol(S_new)
        if isnothing(C_new) || !(ld_new < ld)
            break
        end
        mu, S, C, ld, H = mu_new, S_new, C_new, ld_new, Hnew
    end
    return (ld, mu, S, H)
end

# Multivariate FAST-MCD search (p >= 2, h < n)
function mcd_search(X::AbstractMatrix, h::Int;
                    num_starts::Int, nbest::Int, nsub::Int, max_c_steps::Int)
    n, p = size(X)

    # Stage 1: many starts with two C-steps each, on a subsample if n is large
    if n > nsub
        sub = sort(Distributions.sample(1:n, nsub; replace=false))
        Xs = X[sub, :]
        hs = clamp(ceil(Int, nsub * h / n), div(nsub + p + 1, 2), nsub)
    else
        Xs, hs = X, h
    end
    candidates = []
    for _ in 1:num_starts
        H0 = mcd_initial_subset(Xs, hs)
        if isnothing(H0)
            continue
        end
        res = mcd_csteps(Xs, H0, hs, 2)
        if !isnothing(res)
            push!(candidates, res)
        end
    end
    if isempty(candidates)
        error("FAST-MCD found no non-singular subset in $num_starts starts: " *
              "the data are (nearly) degenerate.")
    end
    sort!(candidates; by = first)
    unique!(c -> c[4], candidates)     # the same subset is often found many times

    # Stage 2: refine the best candidates to convergence on the full data set
    best = nothing
    for (_, mu, S, _) in candidates[1:min(nbest, length(candidates))]
        C, _ = mcd_chol(S)
        if isnothing(C)
            continue
        end
        res = mcd_csteps(X, mcd_closest(X, mu, C, h), h, max_c_steps)
        if !isnothing(res) && (isnothing(best) || res[1] < best[1])
            best = res
        end
    end
    if isnothing(best)
        error("FAST-MCD could not find a non-singular h-subset of the full data.")
    end
    _, mu, S, H = best
    return mu, S, H
end
