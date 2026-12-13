function plot_blanks(blk::AbstractDataFrame,
                     run::Vector{Sample};
                     plot_options...)
    ns = length(run)
    spot = collect(1:ns)
    ymean, yfit, ymin, ymax = zeros(ns), zeros(ns), zeros(ns), zeros(ns)
    polyBlank =  isPolyBlank(blk)
    for i in eachindex(run)
        df = bwinData(run[i])
        sig = getSignals(df)
        if polyBlank
            fit = polyVal(blk,df.t)
            yfit[i] = Statistics.mean(sum.(eachrow(fit)))
        else
            yfit[i] = sum(blk[i,Not(:sample)])
        end
        sigsum = sum.(eachrow(sig))
        ymean[i] = Statistics.mean(sigsum)
        ymin[i] = Statistics.minimum(sigsum)
        ymax[i] = Statistics.maximum(sigsum)
    end
    p = Plots.scatter(spot, ymean, yerror=(ymean-ymin, ymax-ymean);
                      label=false, markershape=:none, markersize=0, 
                      plot_options...)
    xlabel!("Spot number")
    ylabel!("Total blank")
    o = detect_outliers(ymean)
    annotate!(p, spot[o], ymax[o], text.(o,7,:center,:bottom))
    Plots.plot!(p, spot, yfit, label=nothing, color=:red)
    return p
end

"""
    plot_mswd_drift(run::Vector{Sample}, method::Gmethod, fit::Gfit; plot_options...)

Plot the MSWD of each reference material spot used for the
fractionation correction, against the spot number in the run. The
MSWD of a spot is the mean of the squared Mahalanobis distances
between its sweeps and the anchor (the distances whose sum is
minimised by `fractionation!`), divided by the degrees of freedom per
sweep: one for isochron anchors (three measured signals, two fitted
nuisance parameters `P` and `D`) and two for point anchors (three
measured signals, one nuisance parameter `D`).

# Arguments
- `run`: Vector of samples
- `method`: Geochronology method definition
- `fit`: Fitted blank, fractionation and bias parameters
- `plot_options...`: Additional keyword arguments for `Plots.plot`

# Returns
- Plots.jl plot object
"""
function plot_mswd_drift(run::Vector{Sample},
                          method::Gmethod,
                          fit::Gfit;
                          plot_options...)
    spot = Int[]
    mswd = Float64[]
    for group in method.standards
        a = getAnchor(method,method.groups[group],fit)
        df = a isa IsochronAnchor ? 1 : 2 # degrees of freedom per sweep
        for i in group2selection(run,group)
            c = FCruncher(run[i],method,fit)
            ft, hT = ft_hT(fit,method.PAcutoff;c...)
            maha = mahalanobis(a,ft,hT;c...)
            push!(spot,i)
            push!(mswd,Statistics.mean(maha)/df)
        end
    end
    return plot_misfit(run,spot,mswd;plot_options...)
end
"""
    plot_mswd_drift(run::Vector{Sample}, method::Cmethod, fit::Cfit; plot_options...)

Plot the MSWD of each reference material spot used to fit the
sensitivity factors, against the spot number in the run. For each sweep `i` and channel `c`, the residual `r_ic` is
the difference between the measured signal and its prediction by
`predict(samp,method,fit)`, i.e. the residual of the least squares
fit done by `fractionation!`:

```
r_ic = X_ic - f_c C_c S_i / Cs
```

with `X` the blank-corrected signal, `S` the blank-corrected signal
of the internal standard, `C` and `Cs` their reference concentrations
and `f` the fitted sensitivity factor. The misfit of a sweep is the
squared Mahalanobis distance `sum_c r_ic^2 / s_c^2`, where the
variance `s_c^2` of each channel is estimated from the pooled
residuals of all the standards. The internal standard channel, whose
residuals are zero by construction, is omitted. The MSWD of a spot
is the mean misfit of its sweeps divided by the number of channels.

# Arguments
- `run`: Vector of samples
- `method`: Concentration method definition
- `fit`: Fitted blank and sensitivity factors
- `plot_options...`: Additional keyword arguments for `Plots.plot`

# Returns
- Plots.jl plot object
"""
function plot_mswd_drift(run::Vector{Sample},
                          method::Cmethod,
                          fit::Cfit;
                          plot_options...)
    internal = method.internal[1]
    channels = setdiff(names(fit.par),[internal])
    spot = Int[]
    res = Matrix{Float64}[] # one matrix of residuals per spot
    for group in keys(method.groups)
        for i in getIndicesInGroup(run,group)
            sig = getSignals(swinData(run[i]))
            r = sig[:,channels] .- predict(run[i],method,fit)[:,channels]
            push!(spot,i)
            push!(res,Matrix(r))
        end
    end
    allres = reduce(vcat,res)
    ns = size(allres,1)
    s2 = vec(sum(allres.^2;dims=1))./(ns-1) # one sensitivity factor per channel
    keep = s2 .> 0
    maha = [vec(sum(r[:,keep].^2 ./ s2[keep]';dims=2)) for r in res]
    mswd = Statistics.mean.(maha) ./ count(keep)
    return plot_misfit(run,spot,mswd;plot_options...)
end
export plot_mswd_drift

"""
    plot_mswd_bias(run::Vector{Sample}, method::Gmethod, fit::Gfit; plot_options...)

Plot the MSWD of each mass bias standard spot, against the spot
number in the run. The MSWD of a spot is the mean of the squared
Mahalanobis distances between its sweeps and the reference ratio (the
distances whose sum is minimised by `fit_bias`), divided by one degree
of freedom per sweep (two measured signals, one nuisance parameter
`D`). All the mass bias corrections in `fit.bias` are shown on
the same panel, in different colours: that of the method itself
(`method.bias`), and those of its interference corrections
(`Interference` calibrations and `MonoInterference` corrections).

# Arguments
- `run`: Vector of samples
- `method`: Geochronology method definition
- `fit`: Fitted blank, fractionation and bias parameters
- `plot_options...`: Additional keyword arguments for `Plots.plot`

# Returns
- Plots.jl plot object, or `nothing` if the method has no mass bias
  correction
"""
function plot_mswd_bias(run::Vector{Sample},
                   method::Gmethod,
                   fit::Gfit;
                   plot_options...)
    misfits = []
    for pairing in (method.P,method.D,method.d)
        for (key,interference) in pairing.interferences
            push!(misfits,bias_misfits(run,method,fit,key,interference))
        end
    end
    push!(misfits,bias_misfits(run,method,fit,method.bias))
    filter!(!isnothing,misfits)
    if isempty(misfits)
        @warn "This method does not include any mass bias corrections."
        return nothing
    end
    spot = reduce(vcat,[m.spot for m in misfits])
    mswd = reduce(vcat,[m.mswd for m in misfits])
    group = reduce(vcat,[fill(m.label,length(m.spot)) for m in misfits])
    return plot_misfit(run,spot,mswd;group=group,plot_options...)
end
export plot_mswd_bias

# Per-spot MSWDs of the standards of one mass bias correction, or
# nothing if that correction was not fitted. Each sweep has two
# measured signals and one nuisance parameter (D), i.e. one degree of
# freedom, so the MSWD is the mean squared Mahalanobis distance.
function bias_misfits(run::Vector{Sample},
                      method::Gmethod,
                      fit::Gfit,
                      key::AbstractString,
                      interference::Interference)
    return bias_misfits(run,method,fit,interference.bias)
end
function bias_misfits(run::Vector{Sample},
                      method::Gmethod,
                      fit::Gfit,
                      c::Calibration)
    bias_key = channel2element(c.num.ion)
    if isempty(c.standards) || !haskey(fit.bias,bias_key)
        return nothing
    end
    bias = fit.bias[bias_key]
    bd = calibration2bd(method,c) # as in fit_bias
    spot = Int[]
    mswd = Float64[]
    for group in c.standards
        y = get_bias_truth(method,c,method.groups[group])
        for i in group2selection(run,group)
            cruncher = BCruncher(run[i],c,fit.blank)
            push!(spot,i)
            push!(mswd,Statistics.mean(mahalanobis(bias,y,bd;cruncher...)))
        end
    end
    return (label=c.num.ion*"/"*c.den.ion,spot=spot,mswd=mswd)
end
function bias_misfits(run::Vector{Sample},
                      method::Gmethod,
                      fit::Gfit,
                      key::AbstractString,
                      interference::MonoInterference)
    if isempty(interference.standards) || !haskey(fit.bias,key)
        return nothing
    end
    bias = fit.bias[key]
    spot = Int[]
    mswd = Float64[]
    for group in interference.standards
        for i in group2selection(run,group)
            cruncher = BCruncher(run[i],interference,fit.blank)
            push!(spot,i)
            push!(mswd,Statistics.mean(mahalanobis(bias;cruncher...)))
        end
    end
    return (label=interference.oxide*" vs. "*interference.metal,
            spot=spot,mswd=mswd)
end

# Shared by plot_mswd_drift and plot_mswd_bias: plot the MSWD of each
# spot, evenly spaced along the x-axis, labelled with the spot
# numbers and names, with a dashed reference line at MSWD = 1.
function plot_misfit(run::Vector{Sample},
                     spot::AbstractVector,
                     mswd::AbstractVector;
                     group::AbstractVector=fill("",length(spot)),
                     legend=:bottomright,
                     plot_options...)
    order = sortperm(collect(zip(spot,group)))
    spot, mswd, group = spot[order], mswd[order], group[order]
    x = 1:length(spot)
    # leave room above the points for the vertical sample names
    hi = max(maximum(mswd),1.0)
    ylim = (0.0, 1.4*hi)
    p = Plots.plot(;xticks=(x, string.(spot)), xrotation=90,
                   ylims=ylim, plot_options...)
    Plots.hline!(p, [1.0]; color=:gray, linestyle=:dash, label=false)
    # one series of points per group, in its own colour; black and
    # without a legend if there are no groups
    for (k,label) in enumerate(unique(group))
        j = findall(==(label),group)
        col = label=="" ? :black : Plots.palette(:default)[k]
        Plots.scatter!(p, x[j], mswd[j];
                       label=(label=="" ? false : label),
                       color=col, markerstrokecolor=col, 
                       legend=legend, plot_options...)
    end
    xlabel!("Spot number")
    ylabel!("MSWD")
    snames = [" " * run[i].sname for i in spot]
    annotate!(p, x, mswd, Plots.text.(snames, 6, :left, rotation=90))
    return p
end
