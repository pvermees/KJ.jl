"""
    internochron(run::Vector{Sample}, method::Gmethod, fit::Gfit; y0=NaN, sy0=Inf)
    internochron(samp::Sample, method::Gmethod, fit::Gfit; y0=NaN, sy0=Inf)

Calculate internal isochron ("internochron") coordinates for a sample or run.

For geochronology methods, this fits an isochron through the time-resolved
data of each sample. The single-sample method returns fitted intercept
coordinates `(x0, y0)` with their uncertainties and correlation. The run method
converts those coordinates to age and initial-ratio coordinates. The
intercepts are strictly positive and are fitted as logarithms. Their
uncertainties are mapped back to linear space with s[x] = x·s[log x].

# Arguments
- `run`/`samp`: Vector of samples or single sample
- `method`: Geochronology method definition
- `fit`: Fitted fractionation and blank parameters
- `y0`, `sy0`: Optional mean and standard deviation of the isochron intercept
    y0 (i.e. the initial d/D ratio). If `sy0` is finite and positive, they
    add a Gaussian prior on y0 to the isochron fit of every sample, in the
    same way that the `(y0, sy0)` values of the age standards anchor their
    intercepts in `fractionation!`. This stabilises the fit of samples with
    little spread in P/D. Default: no prior.

# Returns
- DataFrame with sample names, age and initial-ratio estimates, uncertainties,
    and correlation (for a run), or a 1-by-5 matrix
    `[x0, s[x0], y0, s[y0], ρ]` (for a single sample)
"""
function internochron(run::Vector{Sample},
                      method::Gmethod,
                      fit::Gfit;
                      y0::Real=NaN,
                      sy0::Real=Inf)
    ns = length(run)
    xlab = "x0"
    ylab = "y0"
    column_names = ["name", xlab, "s[" * xlab * "]", ylab, "s[" * ylab * "]", "rho"]
    out = DataFrame(hcat(fill("",ns),zeros(ns,5)),column_names)
    for i in 1:ns
        samp = run[i]
        out[i,:name] = samp.sname
        out[i,2:end] = internochron(samp,method,fit;y0=y0,sy0=sy0)
    end
    return x0y02t(out,method)
end

function internochron(samp::Sample,
                      method::Gmethod,
                      fit::Gfit;
                      y0::Real=NaN,
                      sy0::Real=Inf)
    a = ACruncher(samp,method,fit)
    prior = (y0=Float64(y0),sy0=Float64(sy0))
    init = init_internochron(;prior=prior,a...)
    # x0 and y0 are strictly positive, so they are fitted as logs
    linit = log.(max.(abs.(init),eps()))
    # LLinternochron returns SS/2, so the prior's SS is halved as well
    objective = (lpar) -> begin
        x0, y0 = exp(lpar[1]), exp(lpar[2])
        LLinternochron(x0,y0;a...) + y0penalty(y0,prior)/2
    end
    optimum = Optim.optimize(objective,linit)
    lhat = Optim.minimizer(optimum)
    H = ForwardDiff.hessian(objective,lhat)
    return logxyerr2xyerr(hessian2xyerr(H,lhat))
end

# convert [log(x) s[log(x)] log(y) s[log(y)] ρ] to [x s[x] y s[y] ρ]
function logxyerr2xyerr(lout::AbstractMatrix)
    x = exp(lout[1])
    y = exp(lout[3])
    return [x x*lout[2] y y*lout[4] lout[5]]
end
export internochron

function init_internochron(;Phat::Vector{Float64},
                            Dhat::Vector{Float64},
                            dhat::Vector{Float64},
                            prior::NamedTuple=(y0=NaN,sy0=Inf),
                            other...)
    x = Phat./Dhat
    y = dhat./Dhat
    if isfinite(prior.y0) && prior.sy0 > 0 && isfinite(prior.sy0)
        y0i = prior.y0
        b = Statistics.median((y.-y0i)./x)
    else
        X = [ones(length(x)) x]
        y0i, b = X \ y
    end
    if b>0 || y0i<0
        x0i = Statistics.median(x)
        y0i = Statistics.median(y)
    else
        x0i = -y0i/b
    end
    return [x0i,y0i]
end

function LLinternochron(x0::Real,
                        y0::Real;
                        Phat::Vector{Float64},
                        Dhat::Vector{Float64},
                        dhat::Vector{Float64},
                        vP::Union{Real,AbstractVector},
                        vD::Union{Real,AbstractVector},
                        vd::Union{Real,AbstractVector},
                        sPD::Union{Real,AbstractVector},
                        sPd::Union{Real,AbstractVector},
                        sDd::Union{Real,AbstractVector},
                        other...)
    P = @. (((Phat*vD-Dhat*sPD)*x0^2+(Dhat*vP-Phat*sPD)*x0)*y0^2+((Dhat*sPd+dhat*sPD-2*Phat*sDd)*x0^2+(Phat*sPd-dhat*vP)*x0)*y0+(Phat*vd-dhat*sPd)*x0^2)/((vD*x0^2-2*sPD*x0+vP)*y0^2+(2*sPd*x0-2*sDd*x0^2)*y0+vd*x0^2)
    d = @. (((dhat*vD-Dhat*sDd)*x0^2+(Dhat*sPd-2*dhat*sPD+Phat*sDd)*x0+dhat*vP-Phat*sPd)*y0^2+((Dhat*vd-dhat*sDd)*x0^2+(dhat*sPd-Phat*vd)*x0)*y0)/((vD*x0^2-2*sPD*x0+vP)*y0^2+(2*sPd*x0-2*sDd*x0^2)*y0+vd*x0^2)
    SS = @. (-(d/y0)-P/x0+Dhat)*(((vP*vd-sPd^2)*(-(d/y0)-P/x0+Dhat))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD))+((Phat-P)*(sDd*sPd-sPD*vd))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD))+((dhat-d)*(sPD*sPd-sDd*vP))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD)))+(Phat-P)*(((sDd*sPd-sPD*vd)*(-(d/y0)-P/x0+Dhat))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD))+((Phat-P)*(vD*vd-sDd^2))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD))+((dhat-d)*(sDd*sPD-sPd*vD))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD)))+(dhat-d)*(((sPD*sPd-sDd*vP)*(-(d/y0)-P/x0+Dhat))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD))+((dhat-d)*(vD*vP-sPD^2))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD))+((Phat-P)*(sDd*sPD-sPd*vD))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD)))
    return sum(@. SS/2)
end

function x0y02t(x0y0::AbstractDataFrame,
                method::Gmethod)
    column_names = ["name", "t", "s[t]" , "y₀", "s[y₀]", "ρ"]
    out = DataFrame(x0y0,column_names)
    for (i,row) in enumerate(eachrow(x0y0))
        sx0y0 = row["rho"]*row["s[x0]"]*row["s[y0]"]
        E = [ [ row["s[x0]"]^2 sx0y0 ]
              [ sx0y0 row["s[y0]"]^2 ] ]
        ty0 = x0y02t(row.x0,row.y0,E,method.name)
        out[i,2:end] = Tuple(ty0)
    end
    return out
end
function x0y02t(x0::AbstractFloat,
                y0::AbstractFloat,
                E::Matrix,
                method::AbstractString)
    if method == "U-Pb"
        L5, L8, U58 = UPb_helper()
        init = log(1+1/x0)/L8
        objective = (par) -> york2ludwig_misfit(par,x0,y0,L5,L8,U58)
        fit = Optim.optimize(objective,[init])
        t = Optim.minimizer(fit)[1]
        dfdx0 = -y0/x0^2
        dfdy0 = 1/x0 - exp(L8*t) + 1 
        dfdt = U58*L5*exp(L5*t) - L8*y0*exp(L8*t)
        dtdx0 = -dfdx0/dfdt
        dtdy0 = -dfdy0/dfdt
    else
        lambda = _KJ["lambda"][method][1]
        bratio = _KJ["lambda"][method][3]
        t = log(1+1/(bratio*x0))/lambda
        dtdx0 = -1/(lambda*x0*(1+bratio*x0))
        dtdy0 = 0.0
    end
    dy0dx0 = 0.0
    dy0dy0 = 1.0
    J = [ [ dtdx0 dtdy0 ]
          [ dy0dx0 dy0dy0 ] ]
    covmat = J * E * transpose(J)
    st = sqrt(covmat[1,1])
    sy0 = sqrt(covmat[2,2])
    rho = covmat[1,2]/(st*sy0)
    return (t=t, st=st, y0=y0, sy0=sy0, rho=rho)
end

function york2ludwig_misfit(par::AbstractVector,
                            x0::AbstractFloat,
                            y0::AbstractFloat,
                            L5::AbstractFloat,
                            L8::AbstractFloat,
                            U58::AbstractFloat)
    t = par[1]
    x = 1/(exp(L8*t)-1)
    y = U58*(exp(L5*t)-1)/(exp(L8*t)-1)
    yl = y0*(1-x/x0)
    return (yl - y)^2
end

function UPb_helper()
    L5 = _KJ["lambda"]["U235-Pb207"][1]
    L8 = _KJ["lambda"]["U238-Pb206"][1]
    U58 = _KJ["iratio"]["U"].U235/_KJ["iratio"]["U"].U238
    return L5, L8, U58
end