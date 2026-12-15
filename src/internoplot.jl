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
    internoplot(samp::Sample, method::Gmethod, fit::Gfit; nsigma=2, title=samp.sname, titlefontsize=10, y0prior=NaN, sy0prior=Inf, plot_options...)

Create an isochron plot for internal isochron data from a single sample.
See `internoplot_residuals` for a time series plot of the atomic
abundances and their isochron fit.

# Arguments
- `samp`: Sample to plot
- `method`: Geochronology method definition
- `fit`: Fitted fractionation and blank parameters
- `legend`: Show legend (default: false)
- `nsigma`: Number of standard deviations for error envelope (default: 2)
- `title`: Plot title
- `titlefontsize`: Font size for title (default: 10)
- `ms`, `ma`: Marker size and opacity of the data points (default: 2 and
  0.5, as in the signal plots)
- `y0prior`, `sy0prior`: Optional mean and standard deviation of a Gaussian
  prior on the isochron intercept, passed to `internochron` as `y0`, `sy0`
- `plot_options...`: Additional plotting options passed to Plots.jl

# Returns
- Plots.jl plot object
"""
function internoplot(samp::Sample,
                     method::Gmethod,
                     fit::Gfit;
                     nsigma::Integer = 2,
                     title = samp.sname,
                     titlefontsize::Integer=10,
                     y0prior::Real=NaN,
                     sy0prior::Real=Inf,
                     plot_options...)
    a = ACruncher(samp,method,fit)
    x0y0 = internochron(a;y0=y0prior,sy0=sy0prior)
    mswd = internochron_mswd(a,x0y0[1],x0y0[3];
                             y0prior=y0prior,sy0prior=sy0prior)
    return internoplot(x0y0,a.Phat,a.Dhat,a.dhat,method;
                       mswd=mswd,nsigma=nsigma,title=title,
                       titlefontsize=titlefontsize,plot_options...)
end

"""
    internoplot(run::Vector{Sample}, method::Gmethod, fit::Gfit, selection; nsigma=2, title, titlefontsize=10, y0prior=NaN, sy0prior=Inf, plot_options...)

Create an isochron plot for the pooled internal isochron of several samples,
as computed by `internochron(run,method,fit,selection)`.

# Arguments
- `run`, `method`, `fit`: as for the single-sample method
- `selection`: either a vector of sample indices, or a string. In the latter
  case, all samples whose names contain `selection` are pooled.
- `title`: Plot title (default: the prefix, or the joined sample names)
- other arguments: as for the single-sample method

# Returns
- Plots.jl plot object
"""
function internoplot(run::Vector{Sample},
                     method::Gmethod,
                     fit::Gfit,
                     selection::Union{AbstractVector{<:Integer},AbstractString};
                     nsigma::Integer = 2,
                     title = nothing,
                     titlefontsize::Integer=10,
                     y0prior::Real=NaN,
                     sy0prior::Real=Inf,
                     plot_options...)
    i, name = selection2indices(run,selection)
    a = pool_crunchers([ACruncher(samp,method,fit) for samp in run[i]])
    x0y0 = internochron(a;y0=y0prior,sy0=sy0prior)
    mswd = internochron_mswd(a,x0y0[1],x0y0[3];
                             y0prior=y0prior,sy0prior=sy0prior)
    return internoplot(x0y0,a.Phat,a.Dhat,a.dhat,method;
                       mswd=mswd,nsigma=nsigma,
                       title=isnothing(title) ? name : title,
                       titlefontsize=titlefontsize,plot_options...)
end

# plot the output [x0 s[x0] y0 s[y0] rho] of internochron
# together with the atomic abundances it was fitted to
function internoplot(x0y0::AbstractMatrix,
                     Phat::AbstractVector,
                     Dhat::AbstractVector,
                     dhat::AbstractVector,
                     method::Gmethod;
                     mswd::Real = NaN,
                     nsigma::Integer = 2,
                     title = "",
                     titlefontsize::Integer=10,
                     plot_options...)
    x0, sx0, y0, sy0, rx0y0 = x0y0
    E = [ [sx0^2 rx0y0*sx0*sy0 ]
          [rx0y0*sx0*sy0 sy0^2 ] ]
    xlab = method.P.ion * "/" * method.D.ion
    ylab = method.d.ion * "/" * method.D.ion
    p = internoplot(x0,y0,E,Phat,Dhat,dhat;
                    nsigma=nsigma,xlab=xlab,ylab=ylab,plot_options...)
    ty0 = x0y02t(x0,y0,E,method.name)
    tstring = "t = " * pm_string(ty0.t,ty0.st) * "Ma (1σ)\n" *
              "y0 = " * pm_string(y0,sy0) * " (1σ)"
    if isfinite(mswd)
        tstring *= "\nMSWD = " * mswd_string(mswd)
    end
    # use the same font as the axis labels
    f = Plots.guidefont(p.subplots[1][:yaxis])
    Plots.annotate!(p,Plots.xlims(p)[2],
                    Plots.ylims(p)[2],
                    Plots.text(tstring,Plots.font(f.family,f.pointsize,
                                                  f.color,:right,:top)))
    if method.name=="U-Pb"
        add_concordia_line!(p)
    end
    Plots.title!(title;titlefontsize=titlefontsize)
    return p
end

# "x ± sx", with sx rounded to two significant digits and x
# rounded to the same number of decimal places
function pm_string(x::Real,sx::Real;sdig::Integer=2)
    if !(isfinite(sx) && sx > 0 && x != 0)
        return string(round(x,sigdigits=3)) * " ± " * string(sx)
    end
    xdig = max(ceil(Int,log10(abs(x)/sx)),0) + sdig
    return string(round(x,sigdigits=xdig)) * " ± " *
        string(round(sx,sigdigits=sdig))
end

# MSWD rounded to two significant digits, without a trailing ".0"
# for values of 10 or more
function mswd_string(mswd::Real)
    r = round(mswd,sigdigits=2)
    return (r >= 10 && isinteger(r)) ? string(Int(r)) : string(r)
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
                     ms::Number = 2,
                     ma::Number = 0.5,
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
    # semi-transparent symbols, as in the signal plots (see plot_signals)
    Plots.scatter!(p,Phat./Dhat,dhat./Dhat;legend=legend,ms=ms,ma=ma,
                   plot_options...)
    Plots.xlabel!(xlab)
    Plots.ylabel!(ylab)
    return p
end
export internoplot

"""
    internoplot_residuals(samp::Sample, method::Gmethod, fit::Gfit; y0prior=NaN, sy0prior=Inf, plot_options...)

Plot the atomic abundances of the P, D and d ions of a sample against
time, with the predictions of its internal isochron fit as lines.

# Arguments
- `samp`, `method`, `fit`: as for `internoplot`
- `y0prior`, `sy0prior`: Optional mean and standard deviation of a Gaussian
  prior on the isochron intercept, passed to `internochron` as `y0`, `sy0`
- `plot_options...`: the keywords of `KJ.plot` (`num`, `den`,
  `transformation`, `offset`, `ms`, `ma`, `xlim`, `ylim`, `title`,
  `legend`, `cpalette`, `titlefontsize`, `linecolor`, `linestyle`,
  `return_offset`), where `num` and `den` refer to the ion names of
  `method.P`, `method.D` and `method.d`.

# Returns
- Plots.jl plot object (or `(plot, offset)` if `return_offset=true`)
"""
function internoplot_residuals(samp::Sample,
                               method::Gmethod,
                               fit::Gfit;
                               y0prior::Real=NaN,
                               sy0prior::Real=Inf,
                               plot_options...)
    x0, _, y0, _, _ = internochron(samp,method,fit;
                                   y0=y0prior,sy0=sy0prior)
    a = ACruncher(samp,method,fit)
    P = getP(x0,y0;a...)
    d = getd(x0,y0;a...)
    D = @. P/x0 + d/y0
    return plot_atomic_fit(samp,method,a,P,D,d;plot_options...)
end
export internoplot_residuals
