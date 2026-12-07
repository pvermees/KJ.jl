"""
    averat(run::Vector{Sample}, method::Gmethod, fit::Gfit; reject_outliers=false)
    averat(samp::Sample, method::Gmethod, fit::Gfit; reject_outliers=false)

Calculate average ratios for samples using a weighted mean approach.

# Arguments
- `run`/`samp`: Vector of samples or single sample
- `method`: Geochronology method definition
- `fit`: Fitted fractionation and blank parameters
- `reject_outliers`: Exclude detected outliers from each sample's calculation
    (default: false)

# Returns
- DataFrame with columns: name, P/D ratio, uncertainty, d/D ratio, uncertainty,
    and rho (for a run), or a 1-by-5 matrix `[P/D, s[P/D], d/D, s[d/D], rho]`
    (for a single sample)
"""
function averat(run::Vector{Sample},
                method::Gmethod,
                fit::Gfit;
                reject_outliers::Bool=false)
    xlab = method.P.ion * "/" * method.D.ion
    ylab = method.d.ion * "/" * method.D.ion
    column_names = ["name", xlab, "s[" * xlab * "]", ylab, "s[" * ylab * "]", "rho"]
    ns = length(run)
    out = DataFrame(hcat(fill("",ns),zeros(ns,5)),column_names)
    for i in 1:ns
        samp = run[i]
        out[i,:name] = samp.sname
        out[i,2:end] = averat(samp,method,fit;
                              reject_outliers=reject_outliers)
    end
    return out
end

function averat(samp::Sample,
                method::Gmethod,
                fit::Gfit;
                reject_outliers::Bool=false)
    a = ACruncher(samp,method,fit;
                  reject_outliers=reject_outliers)
    init = [sum(a.Phat)/sum(a.Dhat),sum(a.dhat)/sum(a.Dhat)]
    objective = (par) -> LLaverat(par[1],par[2];a...)
    optimum = Optim.optimize(objective,init)
    xy = Optim.minimizer(optimum)
    H = ForwardDiff.hessian(objective,xy)
    out = hessian2xyerr(H,xy)
    return out
end
export averat

function LLaverat(x::Real,
                  y::Real;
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
    D = @. (((dhat*vD-Dhat*sDd)*vP-Phat*sPd*vD+Dhat*sPD*sPd-dhat*sPD^2+Phat*sDd*sPD)*y+((Phat*vD-Dhat*sPD)*vd-dhat*sPd*vD+Dhat*sDd*sPd+dhat*sDd*sPD-Phat*sDd^2)*x+(Dhat*vP-Phat*sPD)*vd-dhat*sDd*vP-Dhat*sPd^2+(dhat*sPD+Phat*sDd)*sPd)/((vD*vP-sPD^2)*y^2+((2*sDd*sPD-2*sPd*vD)*x-2*sDd*vP+2*sPD*sPd)*y+(vD*vd-sDd^2)*x^2+(2*sDd*sPd-2*sPD*vd)*x+vP*vd-sPd^2)
    SS = @. (D*y-dhat)*(((vD*vP-sPD^2)*(D*y-dhat))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD))+((sDd*sPD-sPd*vD)*(D*x-Phat))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD))+((D-Dhat)*(sPD*sPd-sDd*vP))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD)))+(D-Dhat)*(((sPD*sPd-sDd*vP)*(D*y-dhat))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD))+((sDd*sPd-sPD*vd)*(D*x-Phat))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD))+((D-Dhat)*(vP*vd-sPd^2))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD)))+(D*x-Phat)*(((sDd*sPD-sPd*vD)*(D*y-dhat))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD))+((vD*vd-sDd^2)*(D*x-Phat))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD))+((D-Dhat)*(sDd*sPd-sPD*vd))/(vP*(vD*vd-sDd^2)+sPD*(sDd*sPd-sPD*vd)+sPd*(sDd*sPD-sPd*vD)))
    return sum(@. SS/2)
end

function ACruncher(samp::Sample,
                   method::Gmethod,
                   fit::Gfit;
                   reject_outliers::Bool=false)
    c = FCruncher(samp,method,fit)
    ft, hT = ft_hT(fit,method.PAcutoff;c...)
    a = atomic(c,ft,hT)
    keep = trues(size(a,1))
    if reject_outliers
        keep[detect_outliers(Matrix(a))] .= false
    end
    a = a[keep,:]
    if Base.get(_KJ,"sweepcov",true)
        # propagate the per-sweep covariance matrices of the signals
        # to the atomic abundances, which are a per-sweep linear
        # transformation of them (see atomic)
        sP = @. 1/(ft*hT)
        sd = @. 1/(c.bd*c.mf)
        E = (vP = c.vp.*sP.^2,
             vD = c.vD.*ones(length(sP)),
             vd = c.vb.*sd.^2,
             sPD = c.spD.*sP,
             sPd = c.spb.*sP.*sd,
             sDd = c.sDb.*sd)
        E = map(x -> x[keep],E)
    else
        S = df2cov(a[:,[:P,:D,:d]])
        E = (vP=S[1,1],vD=S[2,2],vd=S[3,3],
             sPD=S[1,2],sPd=S[1,3],sDd=S[2,3])
    end
    return (Phat=a.P,Dhat=a.D,dhat=a.d,E...)
end