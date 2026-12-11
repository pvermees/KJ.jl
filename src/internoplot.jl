function add_concordia_line!(p::Plots.Plot)
    xmax = Plots.xlims(p)[2]
    ymax = Plots.ylims(p)[2]
    L5, L8, U58 = UPb_helper()
    tmin = log(1+1/xmax)/L8
    function Pb76misfit(par)
        t = par[1]
        ypred = U58*(exp(L5*t)-1)/(exp(L8*t)-1)
        return (ymax - ypred)^2
    end
    Pb76fit = Optim.optimize(Pb76misfit,[4000.0])
    tmax = Optim.minimizer(Pb76fit)[1]
    t = range(tmin,tmax;step=50)
    x = @. 1/(exp(L8*t)-1)
    y = @. U58*(exp(L5*t)-1)/(exp(L8*t)-1)
    Plots.plot!(p,x,y,linewidth=1.5,linecolor=:black)
end

"""
    internoplot(samp::Sample, method::Gmethod, fit::Gfit; legend=false, nsigma=2, title=..., titlefontsize=10, y0prior=NaN, sy0prior=Inf, residuals=false, plot_options...)

Create an isochron plot for internal isochron data from a single sample,
or (if `residuals=true`) a time series plot of the atomic abundances and
their isochron fit, with the same look and options as `KJ.plot`.

# Arguments
- `samp`: Sample to plot
- `method`: Geochronology method definition
- `fit`: Fitted fractionation and blank parameters
- `legend`: Show legend (default: false for the isochron, `:topleft`
  for the residuals)
- `nsigma`: Number of standard deviations for error envelope (default: 2)
- `title`: Plot title
- `titlefontsize`: Font size for title (default: 10)
- `y0prior`, `sy0prior`: Optional mean and standard deviation of a Gaussian
  prior on the isochron intercept, passed to `internochron` as `y0`, `sy0`
- `residuals`: Plot the atomic abundances of the P, D and d ions against
  time, with the isochron predictions as lines (default: false)
- `plot_options...`: Additional plotting options. If `residuals=true`, these
  are the keywords of `KJ.plot` (`num`, `den`, `transformation`, `offset`,
  `ms`, `ma`, `xlim`, `ylim`, `cpalette`, `linecolor`, `linestyle`,
  `return_offset`), where `num` and `den` refer to the ion names of
  `method.P`, `method.D` and `method.d`.

# Returns
- Plots.jl plot object (or `(plot, offset)` if `residuals=true` and
  `return_offset=true`)
"""
function internoplot(samp::Sample,
                     method::Gmethod,
                     fit::Gfit;
                     residuals::Bool=false,
                     legend = residuals ? :topleft : false,
                     nsigma::Integer = 2,
                     title = samp.sname*" ["*samp.group*"]",
                     titlefontsize::Integer=10,
                     y0prior::Real=NaN,
                     sy0prior::Real=Inf,
                     plot_options...)
    x0, sx0, y0, sy0, rx0y0 = internochron(samp,method,fit;
                                           y0=y0prior,sy0=sy0prior)
    if residuals
        return internoplot_residuals(samp,method,fit,x0,y0;
                                     legend=legend,title=title,
                                     titlefontsize=titlefontsize,
                                     plot_options...)
    end
    E = [ [sx0^2 rx0y0*sx0*sy0 ]
          [rx0y0*sx0*sy0 sy0^2 ] ]
    xlab = method.P.ion * "/" * method.D.ion
    ylab = method.d.ion * "/" * method.D.ion
    a = atomic(samp,method,fit)
    p = internoplot(x0,y0,E,a.P,a.D,a.d;
                    legend=legend,nsigma=nsigma,
                    xlab=xlab,ylab=ylab,plot_options...)
    ty0 = x0y02t(x0,y0,E,method.name)
    sdig = 2
    tdig = ceil(Int,log10(ty0.t/ty0.st)) + sdig
    tstring = "t = " *
        string(round(ty0.t,sigdigits=tdig)) * "±" *
        string(round(ty0.st,sigdigits=sdig)) * "Ma"
    Plots.annotate!(Plots.xlims(p)[2],
                    Plots.ylims(p)[2],
                    Plots.text(tstring,:right,titlefontsize))
    if method.name=="U-Pb"
        add_concordia_line!(p)
    end
    Plots.title!(title;titlefontsize=titlefontsize)
    return p
end

# Atomic abundances of P, D and d against time, with the predictions
# of the isochron (x0,y0) as lines. Same look and options as KJ.plot.
function internoplot_residuals(samp::Sample,
                               method::Gmethod,
                               fit::Gfit,
                               x0::Real,
                               y0::Real;
                               num::AbstractString="",
                               den::AbstractString="",
                               transformation::AbstractString="",
                               offset::Union{Nothing,Number}=nothing,
                               ms::Number=2,ma::Number=0.5,
                               xlim=:auto,ylim=:auto,
                               linecolor::Symbol=:black,
                               linestyle::Symbol=:solid,
                               title::AbstractString=samp.sname*" ["*samp.group*"]",
                               legend=:topleft,
                               cpalette=:viridis,
                               titlefontsize::Number=10,
                               return_offset::Bool=false)
    a = ACruncher(samp,method,fit)
    P = getP(x0,y0;a...)
    d = getd(x0,y0;a...)
    D = @. P/x0 + d/y0
    ions = [method.P.ion,method.D.ion,method.d.ion]
    meas = DataFrame([a.Phat a.Dhat a.dhat],ions)
    pred = DataFrame([P D d],ions)
    if isnothing(offset)
        offset = max(get_offset(meas;transformation=transformation,num=num,den=den),
                     get_offset(pred;transformation=transformation,num=num,den=den))
    end
    y = transformeer(meas,transformation;num=num,den=den,offset=offset)
    yfit = transformeer(pred,transformation;num=num,den=den,offset=offset)
    dat = swinData(samp)
    x = dat[:,1]
    if ylim == :auto
        ylim = get_ylim(y)
    end
    p = plot_signals(x,y;
                     xlab=names(dat)[1],
                     ylab=transformation_label(transformation,offset;
                                               num=num,den=den),
                     ms=ms,ma=ma,xlim=xlim,ylim=ylim,
                     title=title,legend=legend,cpalette=cpalette,
                     titlefontsize=titlefontsize)
    plot_lines!(p,x,yfit;linecolor=linecolor,linestyle=linestyle)
    return return_offset ? (p, offset) : p
end

function internoplot(x0::AbstractFloat,
                     y0::AbstractFloat,
                     E::Matrix,
                     Phat::AbstractVector,
                     Dhat::AbstractVector,
                     dhat::AbstractVector;
                     xlim::AbstractVector = [0,1.05*maximum([Phat./Dhat;x0+sqrt(E[1,1])])],
                     ylim::AbstractVector = [0,1.05*maximum([dhat./Dhat;y0+sqrt(E[2,2])])],
                     legend::Bool = false,
                     nsigma::Integer = 2,
                     xlab::AbstractString = "P/D",
                     ylab::AbstractString = "d/D",
                     plot_options...)
    nstep = 50
    x = range(xlim[1],xlim[2],nstep)
    y = @. y0 - x*y0/x0
    J = zeros(nstep,2)
    J[:,1] = x.*y0/x0^2
    J[:,2] = 1 .- x/x0
    covmat = J * E * transpose(J)
    sy = sqrt.(diag(covmat))
    p = Plots.plot(x,y,ribbon=nsigma*sy;legend=legend,xlim=xlim,ylim=ylim,plot_options...)
    Plots.plot!(p,[0,x0],[y0,0];seriescolor=:black,legend=legend)
    Plots.scatter!(p,Phat./Dhat,dhat./Dhat;legend=legend,plot_options...)
    Plots.xlabel!(xlab)
    Plots.ylabel!(ylab)
    return p
end
export internoplot