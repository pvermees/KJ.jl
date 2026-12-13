"""
    concentrations(samp::Sample, method::Cmethod, fit::Cfit; internal=method.internal)
    concentrations(run::Vector{Sample}, method::Cmethod, fit::Cfit)

Calculate element concentrations from calibrated LA-ICP-MS data.

For single samples, returns time-resolved concentrations for each element.
For runs, returns summary statistics (mean ± standard error) for each sample.

# Arguments
- `samp`/`run`: Sample or vector of samples
- `method`: Concentration method with element definitions and internal standard
- `fit`: Fitted sensitivity factors
- `internal`: Internal standard as (channel, concentration) tuple.

# Returns
- DataFrame with concentration values. For single samples, includes time-resolved
  data and optional x,y coordinates. For runs, includes sample names, means, and
  standard errors.
"""
function concentrations(samp::Sample,
                        method::Cmethod,
                        fit::Cfit;
                        internal::Tuple=method.internal)
    X, dat = blankCorrectedSignals(samp,fit;add_xy=true)
    Cs = internal[2]
    Xs = X[:,internal[1]]
    out = (X .* Cs) ./ (Xs .* fit.par)
    els = [string(method.elements[Symbol(ch)]) for ch in names(X)]
    nms = "ppm[" .* els .* "] from " .* names(X)
    if "x" in names(dat) && "y" in names(dat)
        out.x = dat.x
        out.y = dat.y
        append!(nms,["x","y"])
    end
    rename!(out,Symbol.(nms))
    return out
end
function concentrations(run::Vector{Sample},
                        method::Cmethod,
                        fit::Cfit)
    nr = length(run)
    ne = length(method.elements)
    nc = 2*ne
    mat = zeros(nr,nc)
    conc = nothing
    for i in eachindex(run)
        samp = run[i]
        conc = concentrations(samp,method,fit;
                              internal=getInternal(samp,method))[:,1:ne]
        mu = Statistics.mean.(eachcol(conc))
        sigma = Statistics.std.(eachcol(conc))
        nt = size(conc,1)
        mat[i,1:2:nc-1] .= mu
        mat[i,2:2:nc] .= sigma./sqrt(nt)
    end
    nms = fill("",nc)
    nms[1:2:nc-1] .= names(conc)
    nms[2:2:nc] .= "s[" .* names(conc) .* "]"
    out = hcat(DataFrame(name=getSnames(run)),DataFrame(mat,Symbol.(nms)))
    return out
end
export concentrations

# Blank-corrected signals of a sample, and the selection window data
# they were taken from. kwargs are passed on to swinData.
function blankCorrectedSignals(samp::Sample,
                               fit::KJfit;
                               kwargs...)
    dat = swinData(samp;kwargs...)
    bt = predict(samp,fit.blank;t=dat.t)
    return getSignals(dat) .- bt, dat
end

"""
    getInternal(samp::Sample, method::Cmethod)

Get the internal standard of a sample as a (channel, concentration)
tuple. This is `method.internal` for unknowns and, for samples that
belong to a standard group of `method`, the reference concentration
of the internal standard channel in that standard.
"""
function getInternal(samp::Sample,
                     method::Cmethod)
    if haskey(method.groups,samp.group)
        standard = method.groups[samp.group]
        refconcs = getConcentrations(method,standard)
        ich = method.internal[1] # ich = internal channel
        return (ich,refconcs[1,ich])
    else
        return method.internal
    end
end

"""
    plot_concentration_residuals(samp::Sample, method::Cmethod, fit::Cfit; internal=..., plot_options...)

Plot the time-resolved atomic abundances of the elements of a sample,
with the predictions of their average concentrations as lines.

The atomic abundances are the blank-corrected signals of the elements,
divided by their sensitivity factors and multiplied by the
concentration of the internal standard, so that their ratio to the
blank-corrected internal standard signal equals the concentration
(as returned by `concentrations`). The predictions are the mean
concentrations multiplied by the internal standard signal.

# Arguments
- `samp`: Sample to plot
- `method`: Concentration method definition
- `fit`: Fitted blank and sensitivity factors
- `internal`: Internal standard as (channel, concentration) tuple.
  Defaults to `method.internal`, or to the reference concentration of
  the internal standard channel if `samp` is a standard.
- `plot_options...`: the keywords of `KJ.plot` (`num`, `den`,
  `transformation`, `offset`, `ms`, `ma`, `xlim`, `ylim`, `title`,
  `legend`, `cpalette`, `titlefontsize`, `linecolor`, `linestyle`,
  `return_offset`), where `num` and `den` refer to channel names.

# Returns
- Plots.jl plot object (or `(plot, offset)` if `return_offset=true`)
"""
function plot_concentration_residuals(samp::Sample,
                                      method::Cmethod,
                                      fit::Cfit;
                                      internal::Tuple=getInternal(samp,method),
                                      plot_options...)
    X, _ = blankCorrectedSignals(samp,fit)
    Cs = internal[2]
    Xs = X[:,internal[1]]
    meas = (X .* Cs) ./ fit.par
    conc = meas ./ Xs
    mu = Statistics.mean.(eachcol(conc))
    pred = DataFrame(Xs .* permutedims(mu),names(meas))
    return plot_atomic_fit(samp,meas,pred;plot_options...)
end
export plot_concentration_residuals
