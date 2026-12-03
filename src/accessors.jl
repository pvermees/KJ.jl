export getKJctrl
"""
    getKJctrl()

Access the control parameters of a TUI session.

# Returns
- Dictionary containing TUI control parameters
"""
function getKJctrl()
    return _KJ["ctrl"]
end

export setKJctrl!
"""
    setKJctrl!(ctrl::AbstractDict)

Set the control parameters of a TUI session.

# Arguments
- `ctrl`: Dictionary of control parameters to set
"""
function setKJctrl!(ctrl::AbstractDict)
    _KJ["ctrl"] = ctrl
end

function getExt(format)
    if contains(lowercase.(format), "agile") || contains(lowercase.(format), "thermo")
        return ".csv"
    elseif contains(lowercase.(format), "fin")
        return  ".FIN2"
    else
        return format
    end
end

"""
    getChannels(run::Vector{Sample})
    getChannels(samp::Sample)
    getChannels(interference::Interference)
    getChannels(method::Gmethod)
    getChannels(method::Cmethod)

Get channel names from a sample, the first sample in a run, a method, or an
interference. Samples in a run are expected to have the same channels.
"""
function getChannels(run::Vector{Sample}) :: AbstractVector
    return getChannels(run[1])
end
function getChannels(samp::Sample) :: AbstractVector
    return names(getSignals(samp))
end
function getChannels(interference::Interference) :: AbstractVector
    out = [interference.channel]
    bias = interference.bias
    if length(bias.standards) > 0
        push!(out,bias.num.channel,bias.den.channel)
    end
    return unique(out)
end
function getChannels(interference::MonoInterference) :: AbstractVector
    return [interference.metal,interference.oxide]
end
function getChannels(method::Gmethod) :: AbstractVector
    out = String[]
    for pairing in [method.P, method.D, method.d]
        push!(out,pairing.channel)
        for interference in values(pairing.interferences)
            append!(out,getChannels(interference))
        end
    end
    return unique(out)
end
function getChannels(method::Cmethod) :: AbstractVector
    return collect(string.(keys(method.elements)))
end
export getChannels

"""
    getSnames(run::Vector{Sample})

Get sample names for all entries in a run.

# Returns
- Vector of sample names in run order.
"""
function getSnames(run::Vector{Sample})
    return getAttr(run,:sname)
end
export getSnames

"""
    getGroups(run::Vector{Sample})

Get a vector of group labels from a run.
"""
function getGroups(run::Vector{Sample})
    return getAttr(run,:group)
end
export getGroups

"""
    getIndicesInGroup(run::Vector{Sample}, group::AbstractString)


Find the indices of all samples in a run that belong to a specific group.
"""
function getIndicesInGroup(run::Vector{Sample},
                           group::AbstractString)
    return findall(getGroups(run) .== group)
end
export getIndicesInGroup

function getAttr(run::Vector{Sample},
                 attr::Symbol)
    ns = length(run)
    first = getproperty(run[1],attr)
    out = fill(first,ns)
    for i in eachindex(run)
        out[i] = getproperty(run[i],attr)
    end
    return out
end

"""
    setGroup!(run::Vector{Sample}, method::KJmethod)
    setGroup!(run::Vector{Sample}, selection, group::AbstractString)
    setGroup!(run::Vector{Sample}, prefixes::Vector{String})

Set the group labels for samples in a run, either from a method definition,
by selecting specific sample indices, or by matching prefixes in sample names.
"""
function setGroup!(run::Vector{Sample},
                   method::KJmethod)
    groups = collect(keys(method.groups))
    setGroup!(run,groups)
end
function setGroup!(run::Vector{Sample},
                   selection=eachindex(run),
                   group::AbstractString="sample")
    for i in selection
        run[i].group = group
    end
end
function setGroup!(run::Vector{Sample},
                   prefixes::Vector{String})
    snames = getSnames(run)
    for prefix in sort(prefixes, by = length, rev = false)
        setGroup!(run,
                  findall(s -> contains(s,prefix), snames),
                  prefix)
    end
end
export setGroup!

"""
geti0(signals::AbstractDataFrame)

Get the index of 'time zero', i.e. the onset of laser ablation.
The onset is estimated for each column (channel) of `signals`
separately using `geti0(signal::AbstractVector)`, and the median of
these estimates is returned, rounded to the nearest integer. Columns
for which no onset can be determined are ignored. Returns 2 if no
column yields an estimate. The returned index is never less than 2.
"""
function geti0(signals::AbstractDataFrame)
    i0s = Int[]
    for col in eachcol(signals)
        i0 = geti0(col)
        if !isnothing(i0)
            push!(i0s,i0)
        end
    end
    if isempty(i0s)
        return 2
    end
    return max(2,round(Int,Statistics.median(i0s)))
end
"""
geti0(signal::AbstractVector)

Get the index of 'time zero' for a single signal. Negative values are
set to zero, and the signal is log-transformed after adding its
smallest positive value. The onset is the end of the first run of
values below the midpoint between the 5th and 95th percentiles of
the transformed signal. Returns `nothing` if the signal contains no
positive values or no value below this midpoint; otherwise returns
an index of at least 2.
"""
function geti0(signal::AbstractVector)
    pos = signal[signal .> 0]
    if isempty(pos)
        return nothing
    end
    m = minimum(pos)
    total = log.(m .+ max.(signal,0))
    q = Statistics.quantile(total,[0.05,0.95])
    mid = (q[2]+q[1])/2
    (lovals,lens) = rle(total.<mid)
    i = findfirst(lovals)
    if isnothing(i)
        return nothing
    end
    return max(2,sum(lens[1:i]))
end
export geti0

"""
sett0!(run::Vector{Sample})

Automatically set time zero, i.e. the onset of laser ablation.
"""
function sett0!(run::Vector{Sample})
    for samp in run
        sett0!(samp)
    end
end

"""
sett0!(run::Vector{Sample},
       t0::Number)

Manually set time zero for an entire run.
"""
function sett0!(run::Vector{Sample},
                t0::Number)
    for samp in run
        sett0!(samp,t0)
    end
end

"""
sett0!(samp::Sample)

Automatically set time zero for a single sample, using `geti0`.
"""
function sett0!(samp::Sample)
    dat = getSignals(samp)
    i0 = geti0(dat)
    sett0!(samp,samp.dat[i0,1])
end

"""
sett0!(samp::Sample,
       t0::Number)

Manually set time zero for a single sample
"""
function sett0!(samp::Sample,
                t0::Number)
    samp.t0 = t0
end
export sett0!

function getSignals(dat::AbstractDataFrame)
    tail = count(x -> x in ["outlier","t","T","x","y"], names(dat))
    return dat[:,2:end-tail]
end

"""
getSignals(samp::Sample)

Returns a dataframe with signals (no time, coordinates or outliers)
"""
function getSignals(samp::Sample)
    return getSignals(samp.dat)
end
export getSignals

"""
getPDd(method::AbstractString)

Get the names of the parent, daughter and sister channel
"""
function getPDd(method::AbstractString)
    PDd = get(_KJ["methods"],method)
    return PDd.P, PDd.D, PDd.d
end
export getPDd

"""
getInternal(mineral::AbstractString,
            channel::AbstractString)

Get a tuple with the channel and its reference concentration
"""
function getInternal(mineral::AbstractString,
                     channel::AbstractString)
    element = channel2element(channel)
    concentration = get(_KJ["stoichiometry"],mineral)[element] * 1e4
    return (channel,concentration)
end
export getInternal
