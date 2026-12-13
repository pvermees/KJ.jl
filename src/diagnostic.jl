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
    plot_mahalanobis(run::Vector{Sample}, method::Gmethod, fit::Gfit; plot_options...)

Plot the range of the squared Mahalanobis distances between the
sweeps of each reference material spot used for the fractionation
correction and its anchor, against the spot number in the run. These
are the distances whose sum is minimised by `fractionation!`.

# Arguments
- `run`: Vector of samples
- `method`: Geochronology method definition
- `fit`: Fitted blank, fractionation and bias parameters
- `plot_options...`: Additional keyword arguments for `Plots.plot`

# Returns
- Plots.jl plot object
"""
function plot_mahalanobis(run::Vector{Sample},
                          method::Gmethod,
                          fit::Gfit;
                          plot_options...)
    spot = Int[]
    ymean, ymin, ymax = Float64[], Float64[], Float64[]
    for group in method.standards
        a = getAnchor(method,method.groups[group],fit)
        for i in group2selection(run,group)
            c = FCruncher(run[i],method,fit)
            ft, hT = ft_hT(fit,method.PAcutoff;c...)
            maha = mahalanobis(a,ft,hT;c...)
            push!(spot,i)
            push!(ymean,Statistics.mean(maha))
            push!(ymin,Statistics.minimum(maha))
            push!(ymax,Statistics.maximum(maha))
        end
    end
    return plot_misfit(run,spot,ymean,ymin,ymax;plot_options...)
end
"""
    plot_mahalanobis(run::Vector{Sample}, method::Cmethod, fit::Cfit; plot_options...)

Plot the range of the per-sweep misfits of each reference material
spot used to fit the sensitivity factors, against the spot number in
the run. For each sweep `i` and channel `c`, the residual `r_ic` is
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
residuals are zero by construction, is omitted.

# Arguments
- `run`: Vector of samples
- `method`: Concentration method definition
- `fit`: Fitted blank and sensitivity factors
- `plot_options...`: Additional keyword arguments for `Plots.plot`

# Returns
- Plots.jl plot object
"""
function plot_mahalanobis(run::Vector{Sample},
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
    ymean = Statistics.mean.(maha)
    ymin = Statistics.minimum.(maha)
    ymax = Statistics.maximum.(maha)
    return plot_misfit(run,spot,ymean,ymin,ymax;plot_options...)
end
export plot_mahalanobis

"""
    plot_bias(run::Vector{Sample}, method::Gmethod, fit::Gfit; plot_options...)

Plot the range of the squared Mahalanobis distances between the sweeps
of each mass bias standard and its reference ratio, against the spot
number in the run. These are the distances whose sum is minimised by
`fit_bias`. All the mass bias corrections in `fit.bias` are shown on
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
function plot_bias(run::Vector{Sample},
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
    maha = reduce(vcat,[m.maha for m in misfits])
    group = reduce(vcat,[fill(m.label,length(m.spot)) for m in misfits])
    return plot_misfit(run,spot,maha;group=group,plot_options...)
end
export plot_bias

# Per-spot Mahalanobis distances of the standards of one mass bias
# correction, or nothing if that correction was not fitted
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
    bd = iratio(method.d.proxy,method.d.ion) # as in fit_bias
    spot = Int[]
    maha = Vector{Float64}[]
    for group in c.standards
        y = get_bias_truth(method,c,method.groups[group])
        for i in group2selection(run,group)
            cruncher = BCruncher(run[i],c,fit.blank)
            push!(spot,i)
            push!(maha,mahalanobis(bias,y,bd;cruncher...))
        end
    end
    return (label=c.num.ion*"/"*c.den.ion,spot=spot,maha=maha)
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
    maha = Vector{Float64}[]
    for group in interference.standards
        for i in group2selection(run,group)
            cruncher = BCruncher(run[i],interference,fit.blank)
            push!(spot,i)
            push!(maha,mahalanobis(bias;cruncher...))
        end
    end
    return (label=interference.oxide*" vs. "*interference.metal,
            spot=spot,maha=maha)
end

# Shared by plot_mahalanobis and plot_bias: plot the misfit range of
# each spot, evenly spaced along the x-axis, labelled with the spot
# numbers and names.
function plot_misfit(run::Vector{Sample},
                     spot::AbstractVector,
                     maha::AbstractVector{<:AbstractVector};
                     plot_options...)
    return plot_misfit(run,spot,
                       Statistics.mean.(maha),
                       Statistics.minimum.(maha),
                       Statistics.maximum.(maha);
                       plot_options...)
end
function plot_misfit(run::Vector{Sample},
                     spot::AbstractVector,
                     ymean::AbstractVector,
                     ymin::AbstractVector,
                     ymax::AbstractVector;
                     group::AbstractVector=fill("",length(spot)),
                     plot_options...)
    order = sortperm(collect(zip(spot,group)))
    spot, ymean, ymin, ymax, group =
        spot[order], ymean[order], ymin[order], ymax[order], group[order]
    x = 1:length(spot)
    # leave room above the bars for the vertical sample names
    lo, hi = minimum(ymin), maximum(ymax)
    ylim = (lo, hi + 0.4*(hi-lo))
    p = Plots.plot(;xticks=(x, string.(spot)), xrotation=90,
                   ylims=ylim, plot_options...)
    # one series of vertical bars from ymin to ymax per group, in its
    # own colour; black and without a legend if there are no groups
    for (k,label) in enumerate(unique(group))
        j = findall(==(label),group)
        col = label=="" ? :black : Plots.palette(:default)[k]
        xs = vcat([[x[i],x[i],NaN] for i in j]...)
        ys = vcat([[ymin[i],ymax[i],NaN] for i in j]...)
        Plots.plot!(p, xs, ys;
                    label=(label=="" ? false : label),
                    color=col, plot_options...)
    end
    xlabel!("Spot number")
    ylabel!("Misfit")
    snames = [" " * run[i].sname for i in spot]
    annotate!(p, x, ymax, Plots.text.(snames, 6, :left, rotation=90))
    return p
end
