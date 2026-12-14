OrderedDict() = OrderedDict(Vector{String}(),Dict())

function add2od!(od::OrderedDict,
                 key::AbstractString,
                 value::Any)
    if key in keys(od.dict) @warn "$key already exists. Overwriting." end
    push!(od.names,String(key))
    push!(od.dict,String(key) => value)
end

function get(od::OrderedDict,
             i::Integer)
    n = length(od.names)
    if i>n @warn "Index $i exceeds the number of keys." end
    key = od.names[mod1(i,n)]
    return get(od,key)
end
function get(od::OrderedDict,
             key::AbstractString)
    return od.dict[string(key)]
end

# Dict-like interface, which iterates in insertion order
Base.getindex(od::OrderedDict,key::AbstractString) = get(od,key)
function Base.setindex!(od::OrderedDict,value,key::AbstractString)
    if !haskey(od,key) push!(od.names,String(key)) end
    od.dict[String(key)] = value
    return od
end
Base.haskey(od::OrderedDict,key::AbstractString) = haskey(od.dict,String(key))
Base.keys(od::OrderedDict) = od.names
Base.values(od::OrderedDict) = [od.dict[key] for key in od.names]
Base.pairs(od::OrderedDict) = [key => od.dict[key] for key in od.names]
Base.length(od::OrderedDict) = length(od.names)
Base.iterate(od::OrderedDict,state...) = iterate(pairs(od),state...)
