"""
    blank!(fit::KJfit, method::KJmethod, run::Vector{Sample})

Fit blank corrections for a run.

Extracts data from blank windows and fits polynomial background models
for each channel.

# Arguments
- `fit`: Fit object to populate with blank parameters
- `method`: Method definition
- `run`: Vector of samples
"""
function blank!(fit::KJfit,
                method::KJmethod,
                run::Vector{Sample})
    fit.blank = fitBlanks(run;nblank=method.nblank)
end
export blank!

"""
    fitBlanks(run::Vector{Sample}; nblank=0)

Fit polynomial blank models to blank window data.

# Arguments
- `run`: Vector of samples
- `nblank`: Number of polynomial coefficients to fit 
            (default: 0, giving piecewise-constant blank model); 
            1 gives a linear model, 2 gives a quadratic.

# Returns
- DataFrame of polynomial coefficients for each channel
"""
function fitBlanks(run::Vector{Sample};
                   nblank::Int = 0)
    if nblank < 1
        return fitPiecewiseBlanks(run)
    else
        return fitPolyBlanks(run, nblank)
    end
end
export fitBlanks

function fitPiecewiseBlanks(run::Vector{Sample})
    ns = length(run)
    channels = getChannels(run)
    out = hcat(DataFrame(:sample => fill("",ns)),
               DataFrame([name => zeros(ns) for name in channels]))
    for i in eachindex(run)
        samp = run[i]
        blk = bwinData(samp)
        out[i,:sample] = samp.sname
        out[i,channels] = Statistics.mean.(eachcol(blk[:,channels]))
    end
    return out
end

function fitPolyBlanks(run::Vector{Sample},nblank::Int)
    blk = reduce(vcat, bwinData(samp) for samp in run)
    channels = getChannels(run)
    nc = length(channels)
    bpar = DataFrame(zeros(nblank,nc),channels)
    for channel in channels
        bpar[:,channel] = polyFit(blk.t,blk[:,channel],nblank)
    end
    return bpar
end

function isPolyBlank(blank::AbstractDataFrame)
    return names(blank)[1] !== "sample"
end