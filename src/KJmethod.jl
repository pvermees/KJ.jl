function default_ions(name)
    m = get(_KJ["methods"],name)
    return (P=String(m.P),D=String(m.D),d=String(m.d))
end

function channel2proxy(channel::AbstractString;
                       elements::AbstractVector = string.(keys(_KJ["nuclides"])))
    matching_elements = filter(x -> occursin(x, channel), elements)
    if length(matching_elements) < 1
        return nothing
    end
    matching_element = argmax(length,matching_elements)
    matching_isotope = get_proxy_isotope(channel;element=matching_element)
    if isnothing(matching_isotope)
        return nothing
    else
        return matching_element * string(matching_isotope)
    end
end

function get_proxy_isotope(channel::AbstractString;
                           element::AbstractString=channel2element(channel))
    all_isotopes = _KJ["nuclides"][element]
    matching_isotope = filter(x -> occursin(string(x), channel), all_isotopes)
    if length(matching_isotope) > 0
        return matching_isotope[1]
    else
        return nothing
    end
end

"""
    Cmethod(run::Vector{Sample}; groups=Dict{String,String}(), internal=(nothing, nothing), nblank=0)

Build a concentration method from sample channels by inferring the element
for each channel, then delegating to the typed `Cmethod` constructor.
"""
function Cmethod(run::Vector{Sample};
                 groups::AbstractDict=Dict{String,String}(),
                 internal::Tuple=(nothing,nothing),
                 nblank::Int=0)
    ch = getChannels(run)
    el = channel2element.(ch)
    elements = NamedTuple{Tuple(Symbol.(ch))}(Tuple(el))
    return Cmethod(elements,groups,internal,nblank)
end

"""
    getConcentrations(method::Cmethod, refmat::AbstractString)

Return the reference concentrations of the channels of `method` in the
reference material `refmat` as a one-row data frame. Elements for which
`refmat` has no value are set to `NaN`, with a warning.
"""
function getConcentrations(method::Cmethod,
                           refmat::AbstractString)
    all_concs = get(_KJ["glass"],refmat)
    channels = getChannels(method)
    out = DataFrame(zeros(1, length(channels)), channels)
    for (ch,el) in pairs(method.elements)
        out[1,ch] = all_concs[el]
    end
    return out
end