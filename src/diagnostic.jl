function plot(blk::AbstractDataFrame,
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