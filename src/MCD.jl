# Minimum Covariance Determinant (MCD) estimator, computed with the
# FAST-MCD algorithm of Rousseeuw, P.J. and Van Driessen, K. (1999)
# "A Fast Algorithm for the Minimum Covariance Determinant Estimator",
# Technometrics 41(3):212-223. Section numbers below refer to that paper.
#
# The MCD looks for the h observations (out of n) whose classical covariance
# matrix has the smallest determinant. Their mean and covariance are robust
# estimates of location and scatter, with a breakdown point of up to 50%.

"""
    fast_mcd(X; h=0, num_starts=500, nbest=10, nsub=300, kmax=5,
             max_c_steps=100, reweight_quantile=0.975)

Robust location and scatter of the rows of `X` (n observations × p variables)
using the FAST-MCD algorithm of Rousseeuw and Van Driessen (1999).

# Algorithm (Section 4 of the paper)
1. If `h == n`, return the classical mean and covariance.
2. If `p == 1`, compute the exact univariate MCD (the contiguous window of h
   sorted values with the smallest variance).
3. If `n <= 2*nsub` (600 by default): draw `num_starts` random (p+1)-subsets,
   enlarging each with random observations until its covariance matrix is
   non-singular, and turn it into an initial h-subset (Section 3.1). Apply two
   C-steps to each (Section 2), then iterate the `nbest` subsets with the lowest
   determinant to convergence ("selective iteration", Section 3.2).
4. Otherwise use nested extensions (Section 3.3):
   - split the data into `k = min(kmax, n ÷ nsub)` disjoint random subsets of
     about `nsub` observations (if `n >= kmax*nsub`, these are drawn from the
     data without replacement; otherwise they partition the whole data set);
   - in each subset, make `num_starts ÷ k` starts with two C-steps each, using
     `h_sub = ⌊n_sub h/n⌋`, and keep the `nbest` best solutions;
   - pool the subsets into the merged set, extend all (up to k × nbest)
     solutions to it and apply two C-steps with `h_merged = ⌊n_merged h/n⌋`,
     keeping the `nbest` best;
   - extend these to the full data set and apply C-steps until convergence
     (at most `max_c_steps`). The best one is the raw MCD solution.
5. Multiply the raw scatter matrix by the consistency factor
   `median(d²)/χ²(p, 0.5)` (step 6 of Section 4).
6. Reweight (step 7): the classical mean and covariance of all observations
   whose robust distance is below the `reweight_quantile` quantile of χ²(p).

# Exact fit (Section 5)
If an h-subset with a singular covariance matrix is found at any stage, the
algorithm checks whether h or more observations of the whole data set lie on
the corresponding hyperplane. If so, it returns the mean and (singular)
covariance of all observations on the hyperplane, sets `exact_fit = true` and
reports the hyperplane's normal vector. Otherwise that subset is used as a
starting point (the observations closest to the hyperplane) in the next stage.

# Arguments
- `X`: data matrix, rows are observations. It must contain no `NaN`/`Inf`
  values, and n must be greater than p.
- `h`: subset size, between `(n+p+1)÷2` (the default, maximum breakdown point)
  and `n`.
- `num_starts`: total number of random initial subsets.
- `nbest`: number of solutions kept at each stage.
- `nsub`: size of the subsets used for nested extensions.
- `kmax`: maximum number of subsets used for nested extensions.
- `max_c_steps`: maximum number of C-steps per solution in the final stage.
- `reweight_quantile`: χ²(p) quantile used as the cutoff in the reweighting step.

# Returns
A named tuple with the fields
- `location`, `scatter_raw`: raw MCD mean and covariance of the h-subset
- `scatter`: `scatter_raw` multiplied by the consistency factor
- `location_reweighted`, `scatter_reweighted`: reweighted estimates
- `logdet`: log-determinant of `scatter_raw` (`-Inf` for an exact fit)
- `support`: sorted indices of the observations in the optimal subset (in an
  exact fit: all observations on the hyperplane)
- `h`: the subset size used
- `exact_fit`: true if at least h observations lie on a hyperplane
- `hyperplane`: for an exact fit, the unit normal vector `a` of the hyperplane
  `a'(x - location) = 0`; otherwise `nothing`

Random subsets are drawn from the global random number generator, so results
are reproducible after `Random.seed!`.
"""
function fast_mcd(X::AbstractMatrix{<:Real};
                  h::Int=0,
                  num_starts::Int=500,
                  nbest::Int=10,
                  nsub::Int=300,
                  kmax::Int=5,
                  max_c_steps::Int=100,
                  reweight_quantile::Real=0.975)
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
        best = mcd_fit(X, collect(1:n))
    elseif p == 1
        best = mcd_univariate(X, h)
    else
        best = mcd_search(X, h;
                          num_starts=num_starts, nbest=nbest, nsub=nsub,
                          kmax=kmax, max_c_steps=max_c_steps)
    end

    if !isfinite(best.ld)
        return mcd_exact_fit_result(X, best, h)
    end
    mu, S = best.mu, best.S

    # Step 6: consistency correction
    chi2 = Distributions.Chisq(p)
    d2 = mcd_distances(X, best)
    factor = Statistics.median(d2) / Distributions.quantile(chi2, 0.5)
    scatter = factor .* S

    # Step 7: one-step reweighting
    keep = findall(d2 ./ factor .<= Distributions.quantile(chi2, reweight_quantile))
    mu_rw, S_rw = mu, scatter
    if length(keep) > p
        rw = mcd_fit(X, keep)
        if isfinite(rw.ld)
            mu_rw, S_rw = rw.mu, rw.S
        end
    end

    return (location = mu,
            scatter_raw = S,
            scatter = scatter,
            location_reweighted = mu_rw,
            scatter_reweighted = S_rw,
            logdet = best.ld,
            support = sort(best.H),
            h = h,
            exact_fit = false,
            hyperplane = nothing)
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

# Relative size of the smallest eigenvalue below which a covariance matrix
# is treated as singular.
const MCD_SINGULAR_TOL = 1e-12

# Mean, covariance and eigendecomposition of the rows of X selected by H.
# A candidate solution is the named tuple (ld, mu, S, E, H), where ld is the
# log-determinant of S (-Inf if S is singular) and E its eigendecomposition
# (eigenvalues in ascending order).
function mcd_fit(X::AbstractMatrix, H::AbstractVector{<:Integer})
    Xi = X[H, :]
    mu = vec(Statistics.mean(Xi; dims=1))
    S = Statistics.cov(Xi; dims=1)
    E = LinearAlgebra.eigen(LinearAlgebra.Symmetric(S))
    lmax = E.values[end]
    singular = lmax <= 0 || E.values[1] <= MCD_SINGULAR_TOL * lmax
    ld = singular ? -Inf : sum(log, E.values)
    return (ld=ld, mu=mu, S=S, E=E, H=sort(H))
end

# Distances of the rows of X to a candidate solution: squared Mahalanobis
# distances if its covariance matrix is non-singular, or else the absolute
# orthogonal distances to the hyperplane through mu that is perpendicular to
# the eigenvector with the smallest eigenvalue (Section 5).
function mcd_distances(X::AbstractMatrix, cand)
    Xc = X .- transpose(cand.mu)
    V = cand.E.vectors
    if isfinite(cand.ld)
        Z = (Xc * V) ./ transpose(sqrt.(cand.E.values))
        return vec(sum(abs2, Z; dims=2))
    else
        return abs.(Xc * V[:, 1])
    end
end

# Indices of the h rows of X that are closest to a candidate solution
function mcd_closest(X::AbstractMatrix, cand, h::Int)
    return collect(partialsortperm(mcd_distances(X, cand), 1:h))
end

# Extend a candidate solution (from a subset or from another stage) to the
# data X: the h-subset of X that is closest to it (Section 3.3).
function mcd_extend(X::AbstractMatrix, cand, h::Int)
    return mcd_fit(X, mcd_closest(X, cand, h))
end

# Up to maxit C-steps (Section 2). Each C-step keeps the h observations with
# the smallest distances to the current solution, which never increases the
# determinant (Theorem 1). Stops when the subset no longer changes, when the
# determinant no longer decreases, or when it reaches zero.
function mcd_csteps(X::AbstractMatrix, cand, h::Int, maxit::Int)
    for _ in 1:maxit
        if !isfinite(cand.ld)
            break
        end
        Hnew = sort(mcd_closest(X, cand, h))
        if Hnew == cand.H
            break
        end
        new = mcd_fit(X, Hnew)
        if !(new.ld < cand.ld)
            break
        end
        cand = new
    end
    return cand
end

# Initial h-subset, method 2 of Section 3.1: start from a random
# (p+1)-subset J, add random observations until cov(J) is non-singular,
# then take the h observations closest to (ave(J), cov(J)). If all of X
# lies on a hyperplane, use the h observations closest to that hyperplane.
function mcd_initial(X::AbstractMatrix, h::Int)
    n, p = size(X)
    perm = Random.randperm(n)
    k = p + 1
    J = mcd_fit(X, perm[1:k])
    while !isfinite(J.ld) && k < n
        k += 1
        J = mcd_fit(X, perm[1:k])
    end
    return mcd_extend(X, J, h)
end

# The (at most) nbest distinct candidates with the lowest determinant
function mcd_best(cands::AbstractVector, nbest::Int)
    cands = sort(cands; by = c -> c.ld)
    unique!(c -> c.H, cands)
    return cands[1:min(nbest, length(cands))]
end

# Indices of the rows of X that lie on the hyperplane of a singular candidate.
# The tolerance is large enough to include all the points of the subset that
# made the covariance matrix singular.
function mcd_on_hyperplane(X::AbstractMatrix, cand)
    d = mcd_distances(X, cand)
    lmax = max(cand.E.values[end], 0.0)
    spread = maximum(abs, X .- transpose(cand.mu))
    tol = max(sqrt(MCD_SINGULAR_TOL * lmax * size(X, 1)),
              1e-10 * spread,
              4 * eps() * maximum(abs, cand.mu))
    return findall(d .<= tol)
end

# Exact fit check (Section 5): return the first singular candidate whose
# hyperplane contains at least h observations of the full data set X,
# or nothing.
function mcd_find_exact_fit(X::AbstractMatrix, cands::AbstractVector, h::Int)
    for c in cands
        if !isfinite(c.ld) && length(mcd_on_hyperplane(X, c)) >= h
            return c
        end
    end
    return nothing
end

# Result for an exact fit: the mean and covariance of all observations on
# the hyperplane (Section 5)
function mcd_exact_fit_result(X::AbstractMatrix, cand, h::Int)
    on = mcd_on_hyperplane(X, cand)
    fit = length(on) >= h ? mcd_fit(X, on) : cand
    @warn "Exact fit: $(length(fit.H)) of the $(size(X,1)) observations " *
          "lie on a hyperplane, so the MCD scatter matrix is singular."
    return (location = fit.mu,
            scatter_raw = fit.S,
            scatter = fit.S,
            location_reweighted = fit.mu,
            scatter_reweighted = fit.S,
            logdet = -Inf,
            support = fit.H,
            h = h,
            exact_fit = true,
            hyperplane = fit.E.vectors[:, 1])
end

# Exact univariate MCD (Rousseeuw and Leroy 1987, pp. 171-172): among the
# contiguous windows of h sorted values, choose the one with the smallest
# variance.
function mcd_univariate(X::AbstractMatrix, h::Int)
    x = vec(X)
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
    return mcd_fit(X, order[best_j:(best_j + h - 1)])
end

# Multivariate FAST-MCD search for p >= 2 and h < n (Section 4).
# Returns the best candidate solution, which is singular in an exact fit.
function mcd_search(X::AbstractMatrix, h::Int;
                    num_starts::Int, nbest::Int, nsub::Int, kmax::Int,
                    max_c_steps::Int)
    n, p = size(X)
    if n <= 2 * nsub
        # small n: two C-steps for each start on the whole data set
        cands = [mcd_csteps(X, mcd_initial(X, h), h, 2) for _ in 1:num_starts]
        best = mcd_best(cands, nbest)
    else
        # nested extensions (Section 3.3): k disjoint random subsets
        k = min(kmax, div(n, nsub))
        perm = Random.randperm(n)
        merged = n >= kmax * nsub ? perm[1:(kmax * nsub)] : perm
        groups = [merged[i:k:end] for i in 1:k]
        cands = []
        for g in groups
            Xg = X[g, :]
            hg = max(floor(Int, length(g) * h / n), p + 1)
            sc = [mcd_csteps(Xg, mcd_initial(Xg, hg), hg, 2)
                  for _ in 1:div(num_starts, k)]
            append!(cands, mcd_best(sc, nbest))
        end
        exact = mcd_find_exact_fit(X, cands, h)
        if !isnothing(exact)
            return exact
        end
        # the merged set
        Xm = X[merged, :]
        hm = floor(Int, length(merged) * h / n)
        mc = [mcd_csteps(Xm, mcd_extend(Xm, c, hm), hm, 2) for c in cands]
        best = mcd_best(mc, nbest)
    end
    exact = mcd_find_exact_fit(X, best, h)
    if !isnothing(exact)
        return exact
    end
    # the full data set: C-steps until convergence
    final = [mcd_csteps(X, mcd_extend(X, c, h), h, max_c_steps) for c in best]
    return mcd_best(final, 1)[1]
end
