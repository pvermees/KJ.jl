"""
    fractionation!(fit::Gfit, method::Gmethod, run::Vector{Sample}; verbose=false)
    fractionation!(fit::Cfit, method::Cmethod, run::Vector{Sample}; kwargs...)

Fit drift and downhole fractionation corrections.

For geochronology methods (Gmethod), fits polynomial time-dependent drift and
downhole corrections using reference materials. For concentration methods (Cmethod),
fits sensitivity factors using internal standards.

# Arguments
- `fit`: Fit object to populate with fractionation parameters
- `method`: Method definition
- `run`: Vector of samples
- `verbose`: Print detailed optimization information (default: false)
"""
function fractionation!(fit::Gfit,
                        method::Gmethod,
                        run::Vector{Sample};
                        verbose::Bool=false)

    # extract the grouped data for the SS function from the run
    cruncher_groups = Dict()
    for group in method.standards
        standard = method.groups[group]
        anchor = getAnchor(method.name,standard)
        selection = group2selection(run,group)
        ns = length(selection)
        crunchers = Vector{NamedTuple}(undef,ns)
        for i in eachindex(selection)
            crunchers[i] = FCruncher(run[selection[i]],method,fit)
        end
        if haskey(cruncher_groups, standard)
            append!(cruncher_groups[standard].crunchers, crunchers)
        else
            cruncher_groups[standard] = (anchor=anchor, crunchers=crunchers)
        end
    end

    # initialise the parameters
    if method.ndrift>0
        init = init_drift(cruncher_groups,method)
    else
        @error "ndrift must be >0"
    end
    if (method.ndown>0)
        init = vcat(init,zeros(method.ndown))
    end
    if isfinite(method.PAcutoff)
        init = vcat(init,init[1:method.ndrift])
    end
    y0names, y0priors = y0setup(method,cruncher_groups)
    init = vcat(init,[log(prior.y0) for prior in y0priors])

    # define the objective function
    objective = (par) -> SS(par,method,cruncher_groups;
                            y0names=y0names,
                            y0priors=y0priors,
                            verbose=verbose)

    # fit the model
    optimum = Optim.optimize(objective,init)

    if verbose
        println("Drift and downhole fractionation correction:\n")
        println(optimum)
    else
        if Optim.iteration_limit_reached(optimum)
            @warn "Reached the maximum number of iterations " *
                "before achieving convergence. " *
                "Reduce the order of the polynomials or fix " *
                "the mass fractionation and try again."
        end
        if hasproperty(optimum.stopped_by,:ls_failed) &&
            optimum.stopped_by.ls_failed
            @warn "Least squares algorithm did not converge."
        end
    end
    # update the fit
    solution = Optim.minimizer(optimum)
    par2Gfit!(fit,method,solution;y0names=y0names)
    fractionation_error!(fit,objective,solution;
                         nfrac=nfracpar(method))
end
function fractionation_error!(fit::Gfit,
                              objective::Function,
                              solution::AbstractVector;
                              nfrac::Int=length(solution))
    H = FiniteDiff.finite_difference_hessian(objective, solution)
    fullrank = rank(H)==size(H,1)
    fit.covmat = fullrank ? inv(H/2) : pinv(H/2)
    if length(solution) > nfrac &&
        (!fullrank || any(diag(fit.covmat) .<= 0))
        @warn "The isochron intercepts (y0) of the age standards " *
            "are poorly constrained by the data. Fitting them requires " *
            "spots with different P/D ratios within each standard. " *
            "Provide a finite s[y0] for the standards, or set fity0=false."
    end
end

function init_drift(cruncher_groups::AbstractDict,
                    method::Gmethod)
    d1 = Float64[]
    Pp = iratio(method.P.ion,method.P.proxy)
    db = iratio(method.d.ion,method.d.proxy)
    for v in values(cruncher_groups)
        a = v.anchor
        for c in v.crunchers
            xm = Pp .* c.pmb ./ c.Dmb
            if a isa IsochronAnchor
                ym = db .* c.bmb ./ c.Dmb
                xt = @. a.x0 - ym * a.x0 / a.y0
            elseif a isa PointAnchor
                xt = xm
            end
            if any(xt .<= 0)
                Main.@infiltrate
            end
            fract = @. log(xt) - log(xm)
            d1 = vcat(d1,fract)
        end
    end
    return vcat(Statistics.mean(d1),zeros(method.ndrift-1))
end

"""
    y0setup(method::Gmethod, cruncher_groups::AbstractDict)

Select the isochron standards whose y-intercept is to be fitted
(only if `method.fity0` is `true`), in a fixed (sorted) order.
Returns their names and their reference values and uncertainties,
which serve as initial values and (if s[y0] is finite and positive)
as Gaussian priors.
"""
function y0setup(method::Gmethod,
                 cruncher_groups::AbstractDict)
    y0names = String[]
    y0priors = NamedTuple{(:y0,:sy0),Tuple{Float64,Float64}}[]
    if !method.fity0
        return y0names, y0priors
    end
    for refmat in sort(collect(keys(cruncher_groups)))
        a = cruncher_groups[refmat].anchor
        if a isa IsochronAnchor
            if a.y0 > 0
                standard = get(_KJ["refmat"][method.name],refmat)
                push!(y0names,refmat)
                push!(y0priors,(y0=a.y0,sy0=standard.sy0))
            else
                @warn "Cannot fit the isochron intercept of " * refmat *
                    " because its nominal value is not positive."
            end
        end
    end
    return y0names, y0priors
end

function y0penalty(y0::Real,
                   prior::NamedTuple)
    if isfinite(prior.y0) && isfinite(prior.sy0) && prior.sy0 > 0
        return ((y0 - prior.y0)/prior.sy0)^2
    else
        return 0.0
    end
end

"""
    fractionation!(fit::Cfit, method::Cmethod, run::Vector{Sample}; kwargs...)

Fit the sensitivity factors of a concentration method from its standards:

```
    Cs  sum(S_i X_i)
f = -- --------------
    C    sum(S_i^2)
```

with `C`, `Cs` the reference concentrations of the element and internal
standard, and `X_i`, `S_i` their blank-corrected measurements.
"""
function fractionation!(fit::Cfit,
                        method::Cmethod,
                        run::Vector{Sample};
                        kwargs...)
    channels = getChannels(run)
    num = DataFrame(zeros(1, length(channels)), channels)
    den = DataFrame(zeros(1, length(channels)), channels)
    internal = method.internal[1]
    for (group,standard) in method.groups
        selection = getIndicesInGroup(run,group)
        for samp in run[selection]
            dat = swinData(samp)
            bt = predict(samp,fit.blank;t=dat.t)
            X = getSignals(dat) .- bt
            S = X[:,internal]
            C = getConcentrations(method,standard)[:,names(X)]
            Cs = C[1,internal]
            num[1,:] = Vector(num[1,:]) + sum.(eachcol(Cs.*X.*S))
            den[1,:] = Vector(den[1,:]) + sum.(eachcol(C.*(S.^2)))
        end
    end
    fit.par = num./den
end
export fractionation!

function nfracpar(method::Gmethod)
    nadrift = isfinite(method.PAcutoff) ? method.ndrift : 0
    return method.ndrift + method.ndown + nadrift
end

function par2y0(par::AbstractVector,
                method::Gmethod,
                y0names::AbstractVector)
    n = nfracpar(method)
    return Dict{String,Float64}(name => exp(par[n+i])
                                for (i,name) in enumerate(y0names))
end

function par2Gfit!(fit::Gfit,
                   method::Gmethod,
                   par::AbstractVector;
                   y0names::AbstractVector=String[])
    nd = method.ndrift
    nh = method.ndown
    fit.drift = par[1:nd]
    fit.down = vcat(0.0,par[nd+1:nd+nh])
    fit.adrift = isfinite(method.PAcutoff) ? par[nd+nh+1:nd+nh+nd] : fit.drift
    fit.y0 = par2y0(par,method,y0names)
end
function par2fit(par::AbstractVector,
                 method::Gmethod;
                 y0names::AbstractVector=String[])
    fit = Gfit(method)
    par2Gfit!(fit,method,par;y0names=y0names)
    return fit
end

"""
    FCruncher(samp::Sample, method::Gmethod, fit::Gfit)

Prepare per-sample arrays and covariance terms used by fractionation and
prediction routines.

# Returns
- Named tuple containing blank-corrected intensities, covariance terms,
  interference corrections, and time vectors.
"""
function FCruncher(samp::Sample,
                   method::Gmethod,
                   fit::Gfit)

    dat = swinData(samp)
    
    pm = dat[:,method.P.channel]
    Dm = dat[:,method.D.channel]
    bm = dat[:,method.d.channel]

    t = dat.t
    T = dat.T

    blk = predict(samp,fit.blank;t=t)
    bpt = blk[:,method.P.channel]
    bDt = blk[:,method.D.channel]
    bbt = blk[:,method.d.channel]

    pmb = pm - bpt
    Dmb = Dm - bDt
    bmb = bm - bbt

    Ip = interference_correction(dat,method.P.interferences;
                                 bias=fit.bias,blk=blk)
    ID = interference_correction(dat,method.D.interferences;
                                 bias=fit.bias,blk=blk)
    Ib = interference_correction(dat,method.d.interferences,
                                 bias=fit.bias,blk=blk)

    Delement = channel2element(method.D.ion)
    if haskey(fit.bias,Delement)
        mf = bias_correction(fit.bias[Delement],
                             method.d.proxy,method.D.proxy,t)
    else
        mf = ones(length(t))
    end
    sig = hcat(pmb,Dmb,bmb)
    covmat = df2cov(sig)
    vp = covmat[1,1]
    vD = covmat[2,2]
    vb = covmat[3,3]
    spD = covmat[1,2]
    spb = covmat[1,3]
    sDb = covmat[2,3]
    
    bd = iratio(method.d.proxy,method.d.ion)
    if isnothing(bd)
        bd = 1.0
    end

    return (pmb=pmb,Dmb=Dmb,bmb=bmb,
            bpt=bpt,bDt=bDt,bbt=bbt,
            vp=vp,vD=vD,vb=vb,
            spD=spD,spb=spb,sDb=sDb,
            Ip=Ip,ID=ID,Ib=Ib,
            mf=mf,bd=bd,t=t,T=T)
    
end
export FCruncher
