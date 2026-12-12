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
are the distances whose sum is minimised by `fractionation!`. Spots
whose mean distance is an outlier are labelled with their spot number.

# Arguments
- `run`: Vector of samples
- `method`: Geochronology method definition
- `fit`: Fitted blank, fractionation and bias parameters
- `plot_options...`: Additional keyword arguments for `Plots.scatter`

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
    order = sortperm(spot)
    spot, ymean, ymin, ymax = spot[order], ymean[order], ymin[order], ymax[order]
    x = 1:length(spot)
    # leave room above the bars for the vertical sample names
    lo, hi = minimum(ymin), maximum(ymax)
    ylim = (lo, hi + 0.4*(hi-lo))
    p = Plots.scatter(x, ymean, yerror=(ymean-ymin, ymax-ymean);
                      label=false, markershape=:none, markersize=0,
                      xticks=(x, string.(spot)), xrotation=90,
                      ylims=ylim, plot_options...)
    xlabel!("Spot number")
    ylabel!("Misfit")
    snames = [" " * run[i].sname for i in spot]
    annotate!(p, x, ymax, Plots.text.(snames, 6, :left, rotation=90))
    return p
end
export plot_mahalanobis
