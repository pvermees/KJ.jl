function TUIinit!()
    _KJ["ctrl"] = TUIinit()
    return nothing
end

function TUIinit()
    return Dict(
        "priority" => Dict("load" => true, 
                           "method" => true,
                           "fractionation" => true,
                           "process" => true),
        "history" => DataFrame(task=String[],action=String[]),
        "chain" => ["top"],
        "template" => false,
        "multifile" => true,
        "nblocks" => 1,
        "head2name" => true,
        "day_first" => false,
        "reject_outliers" => true,
        "format" => "",
        "ICPpath" => "",
        "LApath" => "",
        "run" => nothing,
        "method" => nothing,
        "fit" => nothing,
        "i" => 1,
        "den" => "",
        "atomic" => "",
        "transformation" => "sqrt",
        "mapcolumn" => 2,
        "clims" => (),
        "log" => false,
        "y0prior" => (y0=NaN,sy0=Inf),
        "cache" => nothing
    )
end

function TUIwelcome()
    version = string(pkgversion(@__MODULE__))
    title = " KJ "*version*" \n"
    width = Base.length(title)-1
    println('-'^width*"\n"*title*'-'^width)
end

function TUIcheck(ctrl::AbstractDict,action::AbstractString)
    return ctrl["priority"][action] ? "[*]" : ""
end

function TUIread(ctrl::AbstractDict)
    ctrl["i"] = 1
    ctrl["fit"] = nothing
    ctrl["atomic"] = ""
    ctrl["priority"]["process"] = true
    if ctrl["template"]
        if ctrl["multifile"]
            return "loadICPdir"
        else
            return "loadICPfile"
        end
    else
        return "format"
    end
end

function TUIformat!(ctrl::AbstractDict,
                    response::AbstractString)
    if response=="a"
        ctrl["format"] = "Agilent"
    elseif response=="t"
        ctrl["format"] = "ThermoFisher"
    elseif response=="f"
        ctrl["format"] = "FIN2"
    else
        @warn "Unsupported format"
        return "x"
    end
    return "dir|file"
end

function TUIloadICPdir!(ctrl::AbstractDict,
                        response::AbstractString)
    ctrl["run"] = load(response;
                       format=ctrl["format"],
                       head2name=ctrl["head2name"],
                       day_first=ctrl["day_first"],
                       nblocks=ctrl["nblocks"])
    ctrl["priority"]["load"] = false
    ctrl["multifile"] = true
    ctrl["ICPpath"] = response
    if !isnothing(ctrl["method"])
         TUIsetGroups!(ctrl)
    end
    if ctrl["template"]
        return "x"
    else
        return "xxx"
    end
end

function TUItoggleBlocks!(ctrl::AbstractDict)
    if ctrl["nblocks"] == 1
        ctrl["nblocks"] = 3
    else
        ctrl["nblocks"] = 1
    end
    return nothing
end

function TUIsetGroups!(ctrl::AbstractDict)
    if !isnothing(ctrl["method"])
        setGroup!(ctrl["run"],ctrl["method"])
    end
end

function TUIloadICPfile!(ctrl::AbstractDict,
                         response::AbstractString)
    ctrl["ICPpath"] = response
    return "loadLAfile"
end

function TUIloadLAfile!(ctrl::AbstractDict,
                        response::AbstractString)
    ctrl["LApath"] = response
    TUIloadICPLAdata!(ctrl::AbstractDict)
end

function TUIloadICPLAdata!(ctrl::AbstractDict)
    ctrl["run"] = load(ctrl["ICPpath"],ctrl["LApath"];
                       format=ctrl["format"],
                       day_first=ctrl["day_first"])
    ctrl["priority"]["load"] = false
    ctrl["multifile"] = false
    if !isnothing(ctrl["method"])
        TUIsetGroups!(ctrl)
    end
    if ctrl["template"]
        return "xx"
    else
        return "xxxx"
    end
end

function TUIchoosedir!(ctrl::AbstractDict,
                       response::AbstractString)
    ctrl["ICPpath"] = response
    files = readdir(response)
    for (i, file) in enumerate(files)
        @printf "%2d. %s\n" i file
    end
    return "pickICPLAfiles"
end

function TUIpickICPLAfiles!(ctrl::AbstractDict,
                            response::AbstractString)
    selection = split(response,',')
    ICPnum = parse(Int,selection[1])
    LAnum = parse(Int,selection[2])
    files = readdir(ctrl["ICPpath"];join=true)
    ctrl["ICPpath"] = files[ICPnum]
    ctrl["LApath"] = files[LAnum]
    return TUIloadICPLAdata!(ctrl)
end

function TUImethod!(ctrl::AbstractDict,
                    response::AbstractString)
    ctrl["i"] = 1
    ctrl["atomic"] = ""
    ctrl["priority"]["process"] = true
    if response=="c"
        ctrl["method"] = Cmethod(ctrl["run"])
        ctrl["fit"] = Cfit()
        return "internal"
    else
        i = parse(Int,response)
        methodname = _KJ["methods"].names[i]
        ctrl["method"] = Gmethod(name=methodname)
        ctrl["fit"] = Gfit(ctrl["method"])
        return "columns"
    end
end

function TUItabulate(ctrl::AbstractDict)
    summarise(ctrl["run"])
    return nothing
end

function TUIinternal!(ctrl::AbstractDict,
                      response::AbstractString)
    i = parse(Int,response)
    ctrl["cache"] = getChannels(ctrl["run"])[i]
    return "mineral"
end

function TUIstoichiometry!(ctrl::AbstractDict,
                           response::AbstractString)
    channel = ctrl["cache"]
    concentration = parse(Float64,response) * 1e4
    ctrl["method"].internal = (channel,concentration)
    ctrl["priority"]["method"] = false
    return "xxxx"
end

function TUIchooseMineral!(ctrl::AbstractDict,
                           response::AbstractString)
    if response == "m"
        return "stoichiometry"
    else
        i = parse(Int,response)
        mineral = _KJ["stoichiometry"].names[i]
        channel = ctrl["cache"]
        ctrl["method"].internal = getInternal(mineral,channel)
        ctrl["priority"]["method"] = false
        return "xxx"
    end
end

function TUIsetChannels!(ctrl::AbstractDict,
                         response::AbstractString)
    labels = getChannels(ctrl["run"])
    selected = parse.(Int,split(response,","))
    channels = labels[selected[1:3]]
    m = ctrl["method"]
    m.P.channel = channels[1]
    m.D.channel = channels[2]
    m.d.channel = channels[3]
    ions = [m.P.ion,m.D.ion,m.d.ion]
    elements = unique(channel2element.(ions))
    proxies = channel2proxy.(channels;
                             elements=elements)
    if any(isnothing.(proxies))
        ctrl["cache"] = ProxySelectionCache(ions=ions,channels=channels)
        return "setProxies"
    else
        m.P.proxy = proxies[1]
        m.D.proxy = proxies[2]
        m.d.proxy = proxies[3]
        ctrl["priority"]["method"] = false
        return "xx"
    end
end

function TUIgetChannels(ctrl::AbstractDict)
    if isnothing(ctrl["method"])
        channels = getChannels(ctrl["run"])
    else
        channels = getChannels(ctrl["method"])
    end
    return channels
end

function TUIsetProxies!(ctrl::AbstractDict,
                        response::AbstractString)
    parts = split(response,['(',')',','])
    if length(parts) < 12
        @warn "Invalid input format. Expected format: (1,2),(2,1),(3,3)"
        return nothing
    end
    c1, p1, c2, p2, c3, p3 = parse.(Int,parts[[2,3,6,7,10,11]])
    channels = ctrl["cache"].channels
    isotopes = ctrl["cache"].isotopes
    channel2proxy = Dict{String,String}(
        channels[c1] => isotopes[p1],
        channels[c2] => isotopes[p2],
        channels[c3] => isotopes[p3]
    )
    m = ctrl["method"]
    m.P.proxy = channel2proxy[m.P.channel]
    m.D.proxy = channel2proxy[m.D.channel]
    m.d.proxy = channel2proxy[m.d.channel]
    ctrl["priority"]["method"] = false
    return "xxx"
end

function TUIsetInterferenceProxy!(ctrl::AbstractDict,
                                  response::AbstractString)
    i = parse(Int,response)
    isotopes = TUIions2isotopes([ctrl["cache"].key])
    proxy = isotopes[i]
    interference = ctrl["cache"].interference
    interference.proxy = proxy
    key = ctrl["cache"].key
    ctrl["cache"].target.interferences[key] = interference
    return "xxxxx"
end

function TUIgetPairings(ctrl::AbstractDict)
    m = ctrl["method"]
    targets = [m.P, m.D, m.d]
    return targets
end

function TUIchooseInterferenceTarget!(ctrl::AbstractDict,
                                      response::AbstractString)
    m = ctrl["method"]
    i = parse(Int,response)
    pairings = [m.P, m.D, m.d]
    ctrl["cache"] = InterferenceCache(target=pairings[i])
    return "interferenceType"
end

function TUIgetInterferences(proxy::AbstractString)
    isotope = parse(Int, match(r"\d+", proxy).match)
    nuclides = _KJ["nuclides"]
    out = String[]
    for (element, isotopes) in pairs(nuclides)
        if isotope in isotopes
            interference = element * string(isotope)
            if interference != proxy
                push!(out,interference)
            end
        end
    end
    return out
end

function TUIchooseInterferenceIon!(ctrl::AbstractDict,
                                   response::AbstractString)
    i = parse(Int,response)
    interferences = TUIgetInterferences(ctrl["cache"].target.proxy)
    key = interferences[i]
    ctrl["cache"].key = key
    if haskey(ctrl["cache"].target.interferences,key)
        ctrl["cache"].interference = ctrl["cache"].target.interferences[key]
    else
        ctrl["cache"].interference = Interference()
    end
    return "interferenceProxyChannel"
end

function TUIchooseInterferenceProxyChannel!(ctrl::AbstractDict,
                                            response::AbstractString)
    selection = parse(Int,response)
    channels = getChannels(ctrl["run"])
    channel = channels[selection]
    proxy = channel2proxy(channel)
    interference = ctrl["cache"].interference
    interference.channel = channel
    if isnothing(proxy)
        return "setInterferenceProxy"
    else
        interferences = ctrl["cache"].target.interferences
        interference.proxy = proxy
        key = ctrl["cache"].key
        interferences[key] = interference
        return "xxxx"
    end
end

function TUIchooseMonoInterferenceProxyChannels!(ctrl::AbstractDict,
                                                 response::AbstractString)
    selection = parse.(Int,split(response,","))
    channels = getChannels(ctrl["run"])
    key = channels[selection[1]]
    interferences = ctrl["cache"].target.interferences
    if haskey(interferences,key)
        interference = interferences[key]
    else
        interference = MonoInterference(;metal=channels[selection[2]],
                                        oxide=channels[selection[3]])
    end
    ctrl["cache"].key = key
    ctrl["cache"].interference  = interference
    return "glass"
end

function TUIlistInterferences(ctrl::AbstractDict)
    msg = "Current interferences:\n"
    i = 0
    for pairing in TUIgetPairings(ctrl)
        for (key,interference) in pairing.interferences
            msg *= string(i+=1) * TUIprintInterference(pairing,key,interference) * "\n"
        end
    end
    if i>0
        print(msg)
    else
        println("No interferences added yet.")
    end
    return nothing
end

function TUIprintInterference(pairing::Pairing, 
                              ion::AbstractString,
                              interference::Interference)
    return ". target=" * pairing.proxy * 
           "; interference=" * ion * 
           "; proxy=" * interference.proxy *
           "; channel=\"" * interference.channel * "\""
end

function TUIprintInterference(pairing::Pairing,
                              proxy_channel::AbstractString,
                              interference::MonoInterference)
    return ". target=" * pairing.proxy * 
           "; proxy=\"" * proxy_channel * "\"" * 
           "; metal=\"" * interference.metal * "\"" *
           "; oxide=\"" * interference.oxide * "\"" *
           "; standards=[" * join(interference.standards,",") * "]"
end

function TUIremoveInterferences!(ctrl::AbstractDict)
    interference_groups = String[]
    for pairing in TUIgetPairings(ctrl)
        for interference in values(pairing.interferences)
            groups = TUIgetInterferenceStandards(interference)
            append!(interference_groups,groups)
        end
        pairing.interferences = Dict{String,AbstractInterference}()
    end
    TUIremoveGroups!(ctrl,interference_groups)
    TUIclearMissingGroups!(ctrl)
    return "x"
end

function TUIremoveGroups!(ctrl::AbstractDict,
                          groups::AbstractVector)
    selection = findall(in(groups), getGroups(ctrl["run"]))
    setGroup!(ctrl["run"],selection,"sample")
end

function TUIgetInterferenceStandards(interference::Interference)
    return collect(interference.bias.standards)
end
function TUIgetInterferenceStandards(interference::MonoInterference)
    return collect(interference.standards)
end

function TUIchooseStandard!(ctrl::AbstractDict,
                            response::AbstractString)
    i = parse(Int,response)
    ctrl["cache"] = TUIgetRefmatName(ctrl["method"],i)
    return "addStandardGroup"
end

function TUIgetRefmatName(method::Gmethod,i::Int)
    return TUIgetStandards(method).names[i]
end

function TUIgetRefmatName(method::Cmethod,i::Int)
    return _KJ["glass"].names[i]
end

function TUIaddBias2interferences!(ctrl::AbstractDict,
                                   bias::Calibration,
                                   element::AbstractString)
    for pairing in TUIgetPairings(ctrl)
        for interference in values(pairing.interferences)
            if interference isa Interference && channel2element(interference.proxy) == element
                interference.bias = bias
            end
        end
    end
end

function TUIaddBias2method!(ctrl::AbstractDict)
    method = ctrl["method"]
    bias = ctrl["cache"].bias
    element = ctrl["cache"].element
    if element == channel2element(method.D.proxy)
        method.bias = bias
    else
        TUIaddBias2interferences!(ctrl,bias,element)
    end
    return "xxxx"
end

function TUIaddStandardsByPrefix!(ctrl::AbstractDict,
                                  response::AbstractString)
    return push_standard_to_cache!(ctrl["cache"],response,ctrl)
end

function TUIaddStandardsByNumber!(ctrl::AbstractDict,
                                  response::AbstractString)
    selection = parse.(Int,split(response,","))
    return push_standard_to_cache!(ctrl["cache"],selection,ctrl)
end

function TUIremoveAllStandards!(ctrl::AbstractDict)
    for group in ctrl["method"].standards
        delete!(ctrl["method"].groups,group)
    end
    setGroup!(ctrl["run"])
    setGroup!(ctrl["run"],ctrl["method"])
    ctrl["method"].standards = Set{String}()
    ctrl["priority"]["fractionation"] = true
    return "x"
end

function TUIremoveStandardsByNumber!(ctrl::AbstractDict,
                                     response::AbstractString)
    selection = parse.(Int,split(response,","))
    setGroup!(ctrl["run"],selection)
    groups = unique(getGroups(ctrl["run"]))
    standards = ctrl["method"].standards
    for standard in collect(standards)
        if !in(standard,groups)
            delete!(ctrl["method"].groups,standard)
            delete!(standards,standard)
        end
    end
    ctrl["priority"]["fractionation"] = length(standards) < 1
    return "xx"
end

function TUIstandardsTab(ctrl::AbstractDict)
    return TUIstandardsTab(ctrl["method"])
end
function TUIstandardsTab(method::Cmethod)
    refmats = TUIgetStandards(method)
    for name in refmats.names
        print(name * "\n")
    end
    return nothing
end
function TUIstandardsTab(method::Gmethod)
    refmats = TUIgetStandards(method)
    for name in refmats.names
        refmat = get(refmats,name)
        print(name)
        print(" (")
        print(refmat.material)
        print("): ")
        print_refmat(refmat)
        print("\n")
    end
    return nothing
end
function print_refmat(entry::IsochronRefmat)
        print("t=")
        print(entry.t)
        print("Ma, ")
        print("y0=")
        print(entry.y0)
end
function print_refmat(entry::PointRefmat)
        print("x=")
        print(entry.x)
        print(", ")
        print("y=")
        print(entry.y)
end

function TUIchooseGlass!(ctrl::AbstractDict,
                         response::AbstractString)
    i = parse(Int,response)
    glass = _KJ["glass"].names[i]
    ctrl["cache"] = add_glass_to_cache(ctrl["cache"],glass)
    return "addGlassGroup"
end

function TUIaddGlassByPrefix!(ctrl::AbstractDict,
                              response::AbstractString)
    setGroup!(ctrl["run"],[response])
    ctrl["method"].groups[response] = get_glass_from_cache(ctrl["cache"])
    if ctrl["method"] isa Cmethod
        ctrl["priority"]["fractionation"] = false
        ctrl["cache"] = response
        return "xxx"
    else
        push_glass_to_cache!(ctrl["cache"],response;ctrl=ctrl)
        return "xxxxxx"
    end
end

function TUIaddGlassByNumber!(ctrl::AbstractDict,
                              response::AbstractString)
    selection = parse.(Int,split(response,","))
    glass = get_glass_from_cache(ctrl["cache"])
    ctrl["method"].groups[glass] = glass
    setGroup!(ctrl["run"],selection,glass)
    push_glass_to_cache!(ctrl["cache"],glass;ctrl=ctrl)
    if ctrl["method"] isa Cmethod
        ctrl["priority"]["fractionation"] = false
        return "xxx"
    else
        return "xxxxxx"
    end
end

function TUIremoveAllGlass!(ctrl::AbstractDict)
    SRMs = _KJ["glass"].names
    for (key,value) in collect(ctrl["method"].groups)
        if in(value,SRMs)
            selection = getIndicesInGroup(ctrl["run"],key)
            setGroup!(ctrl["run"],selection,"sample")
            delete!(ctrl["method"].groups,key)
        end
    end
    TUIclearMissingGroups!(ctrl)
    return "x"
end

function TUIremoveGlassByNumber!(ctrl::AbstractDict,
                                 response::AbstractString)
    selection = parse.(Int,split(response,","))
    setGroup!(ctrl["run"],selection,"sample")
    TUIclearMissingGroups!(ctrl)
    return "xx"
end

function TUIclearMissingGroups!(ctrl::AbstractDict)
    groups = unique(getGroups(ctrl["run"]))
    for group in collect(keys(ctrl["method"].groups))
        if !in(group,groups)
            delete!(ctrl["method"].groups, group)
        end
    end
    glasses = _KJ["glass"].names
    if (length(intersect(glasses,groups)) == 0) && ctrl["method"] isa Cmethod
        ctrl["priority"]["fractionation"] = true
    end
end

function TUIglassTab(ctrl::AbstractDict)
    for name in _KJ["glass"].names
        println(name)
    end
    return nothing
end

function TUIprintBias(ctrl::AbstractDict, 
                      calibration::Calibration)
    msg = "num = " * calibration.num.ion * " (" * calibration.num.channel * ")"
    msg *= "; den = " * calibration.den.ion * " (" * calibration.den.channel * ")"
    msg *= "; mass shift = " * string(calibration.mass_shift)
    for standard in calibration.standards
        msg *= "; prefix = " * standard
        msg *= "; standard = " * ctrl["method"].groups[standard] * "\n"
    end
    return msg
end

function TUIlistBiases(ctrl::AbstractDict)
    msg = "Current bias corrections:\n"
    i = 0
    for pairing in TUIgetPairings(ctrl)
        for interference in values(pairing.interferences)
            if interference isa Interference && length(interference.bias.standards)>0
                msg *= string(i+=1) * ". "
                msg *= TUIprintBias(ctrl,interference.bias)
            end
        end
    end
    if length(ctrl["method"].bias.standards) > 0
        msg *= string(i+=1) * ". "
        msg *= TUIprintBias(ctrl,ctrl["method"].bias)
    end
    if i>0
        print(msg)
    else
        println("No bias corrections fitted yet.")
    end
    return nothing
end

function TUIremoveBiases!(ctrl::AbstractDict)
    biasgroups = String[]
    for pairing in TUIgetPairings(ctrl)
        for interference in values(pairing.interferences)
            if interference isa Interference
                append!(biasgroups,TUIgetInterferenceStandards(interference))
                interference.bias = Calibration()
            end
        end
    end
    if ctrl["method"] isa Gmethod
        append!(biasgroups,ctrl["method"].bias.standards)
        ctrl["method"].bias = Calibration()
    end
    TUIremoveGroups!(ctrl,biasgroups)
    TUIclearMissingGroups!(ctrl)
    return nothing
end

function TUIchooseBiasElement!(ctrl::AbstractDict,
                               response::AbstractString)
    i = parse(Int,response)
    m = ctrl["method"]
    elements = TUIgetBiasElements(m)
    ctrl["cache"] = BiasCache(element = elements[i])
    return "calibration"
end

function TUIcalibration!(ctrl::AbstractDict,
                         response::AbstractString)
    parts = split(response,['(',')',','])
    if length(parts) < 8
        @warn "Invalid input format. Expected format: (1,2),(3,4)"
        return nothing
    end
    element = ctrl["cache"].element
    isotopes = getIsotopes(element)
    channels = getChannels(ctrl["run"])
    i1 = parse(Int,parts[2])
    i2 = parse(Int,parts[3])
    i3 = parse(Int,parts[6])
    i4 = parse(Int,parts[7])
    bias = Calibration(num=(ion=isotopes[i1],channel=channels[i2]),
                       den=(ion=isotopes[i3],channel=channels[i4]))
    ctrl["cache"].bias = bias
    return "massShift"
end

function TUIsetMassShift!(ctrl::AbstractDict,
                          response::AbstractString)
    shift = tryparse(Int,response)
    ctrl["cache"].bias.mass_shift = ifelse(isnothing(shift),0,shift)
    pop!(ctrl["chain"]) # replace "massShift" with the next step instead of nesting
    return TUIbiasStandardDispatch(ctrl)
end

function TUIbiasStandardDispatch(ctrl::AbstractDict)
    bias = ctrl["cache"].bias
    ratio = iratio(bias.num.ion,bias.den.ion)
    if isnothing(ratio)
        return "biasStandards"
    else
        return "glass"
    end
end

function TUIchooseBiasStandard!(ctrl::AbstractDict,
                                response::AbstractString)
    i = parse(Int,response)
    m = ctrl["method"]
    refmats = TUIgetBiasStandards(m)
    ctrl["cache"].standard = refmats.names[i]
    return "addStandardGroup"
end

function TUIviewer(ctrl::AbstractDict)
    TUIplotter(ctrl)
    return "view"
end

function TUItitle(ctrl::AbstractDict)
    samp = ctrl["run"][ctrl["i"]]
    return string(ctrl["i"]) * ". " * samp.sname * " [" * samp.group * "]"
end

function TUIplotter(ctrl::AbstractDict)
    if Base.get(ctrl,"atomic","") != "" && !emptyFit(ctrl["fit"])
        return TUIatomicPlotter(ctrl)
    end
    if isnothing(ctrl["method"])
        p = plot(ctrl["run"][ctrl["i"]];
                 den=ctrl["den"],
                 transformation=ctrl["transformation"],
                 title=TUItitle(ctrl))
    else 
        p, offset = plot(ctrl["run"][ctrl["i"]],
                         ctrl["method"];
                         fit=ctrl["fit"],
                         den=ctrl["den"],
                         transformation=ctrl["transformation"],
                         title=TUItitle(ctrl),
                         return_offset=true)
        # the P/A cutoff refers to signals, not to ratios
        if ctrl["method"] isa Gmethod &&
            isfinite(ctrl["method"].PAcutoff) &&
            ctrl["den"] == ""
            TUIaddPAline!(p,ctrl["method"].PAcutoff;
                          transformation=ctrl["transformation"],
                          offset=offset)
        end
    end
    display(p)
    return nothing
end

# Switch between the signal plot and the atomic abundance estimates.
# For geochronology methods, this opens a menu offering a choice
# between average ratio and internal isochron fits.
function TUIatomic(ctrl::AbstractDict)
    if emptyFit(ctrl["fit"])
        println("You must process the data first before you can " *
                "view the atomic abundance estimates.")
        return nothing
    end
    if ctrl["method"] isa Gmethod
        return "atomic"
    end
    ctrl["atomic"] = Base.get(ctrl,"atomic","") == "" ? "concentrations" : ""
    return TUIplotter(ctrl)
end

function TUIdiagnosticBlanks(ctrl::AbstractDict)
    p = plot_blanks(ctrl["fit"].blank,ctrl["run"])
    display(p)
    return nothing
end
function TUImswdDrift(ctrl::AbstractDict)
    p = plot_mswd_drift(ctrl["run"],ctrl["method"],ctrl["fit"])
    display(p)
    return nothing
end
function TUImswdBias(ctrl::AbstractDict)
    if !(ctrl["method"] isa Gmethod)
        println("Mass fractionation does not apply to concentration data.")
        return nothing
    end
    if emptyFit(ctrl["fit"])
        println("You must process the data first before you can " *
                "assess the mass fractionation correction.")
        return nothing
    end
    p = plot_mswd_bias(ctrl["run"],ctrl["method"],ctrl["fit"])
    if !isnothing(p) # plot_mswd_bias warns if there is no bias correction
        display(p)
    end
    return nothing
end

# Actions of the "atomic" menu
function TUIatomicSignals!(ctrl::AbstractDict)
    ctrl["atomic"] = ""
    TUIplotter(ctrl)
    return "x"
end
function TUIatomicAverat!(ctrl::AbstractDict)
    ctrl["atomic"] = "averat"
    TUIplotter(ctrl)
    return "x"
end
# The internal isochron views are cached until the user has
# answered the y0 prompt (see TUIsetInternoY0!)
function TUIinternochronFit!(ctrl::AbstractDict)
    ctrl["cache"] = "internochron"
    return "internoy0"
end
function TUIinternochronPlot!(ctrl::AbstractDict)
    ctrl["cache"] = "isochron"
    return "internoy0"
end

function TUIatomicPlotter(ctrl::AbstractDict)
    if ctrl["atomic"] == "isochron"
        return TUInternochron(ctrl)
    end
    fit = ctrl["fit"]
    samp = ctrl["run"][ctrl["i"]]
    opts = (den=TUIatomicDen(ctrl),
            transformation=ctrl["transformation"],
            title=TUItitle(ctrl))
    if fit isa Cfit
        p = plot_concentration_residuals(samp,ctrl["method"],fit;opts...)
    elseif ctrl["atomic"] == "internochron"
        prior = ctrl["y0prior"]
        p = internoplot_residuals(samp,ctrl["method"],fit;
                                  y0prior=prior.y0,sy0prior=prior.sy0,
                                  opts...)
    else
        p = plot_averat_residuals(samp,ctrl["method"],fit;opts...)
    end
    display(p)
    return nothing
end

# Translate the denominator channel of the TUI into a column name
# of the atomic abundance plot
function TUIatomicDen(ctrl::AbstractDict)
    den = ctrl["den"]
    method = ctrl["method"]
    if den == "" || !(method isa Gmethod)
        return den
    end
    for pairing in (method.P,method.D,method.d)
        if pairing.channel == den
            return pairing.ion
        end
    end
    println(den * " has no atomic equivalent; " *
            "plotting without denominator.")
    return ""
end

# Add the P/A cutoff to a signal plot, applying the same offset and
# transformation as the plotted signals (see transformeer)
function TUIaddPAline!(p,
                       cutoff::AbstractFloat;
                       transformation::AbstractString="",
                       offset::Number=0.0)
    y = cutoff + offset
    if transformation != ""
        y = eval(Symbol(transformation))(y)
    end
    ylim = Plots.ylims(p)
    if  y < ylim[2] + 0.1*(ylim[2]-ylim[1])
        Plots.plot!(p,collect(Plots.xlims(p)),
                    fill(y,2),
                    seriestype=:line,label="",
                    linewidth=1,linestyle=:dash,
                    linecolor="black",
                    labels="P/A cutoff")
    end
    return nothing
end

function TUInext!(ctrl::AbstractDict)
    ctrl["i"] += 1
    if ctrl["i"]>length(ctrl["run"]) ctrl["i"] = 1 end
    return TUIplotter(ctrl)
end

function TUIprevious!(ctrl::AbstractDict)
    ctrl["i"] -= 1
    if ctrl["i"]<1 ctrl["i"] = length(ctrl["run"]) end
    return TUIplotter(ctrl)
end

function TUIgoto!(ctrl::AbstractDict,
                  response::AbstractString)
    ctrl["i"] = parse(Int,response)
    if ctrl["i"]>length(ctrl["run"]) ctrl["i"] = 1 end
    if ctrl["i"]<1 ctrl["i"] = length(ctrl["run"]) end
    TUIplotter(ctrl)
    return "x"
end

function TUIratios!(ctrl::AbstractDict,
                    response::AbstractString)
    if response=="n"
        ctrl["den"] = ""
    else
        i = parse(Int,response)
        channels = TUIgetChannels(ctrl)
        ctrl["den"] = channels[i]
    end
    TUIplotter(ctrl)
    return "x"
end

function TUIt0AutoOne!(ctrl::AbstractDict)
    samp = ctrl["run"][ctrl["i"]]
    sett0!(samp)
    setBwin!(samp)
    setSwin!(samp)
    TUIplotter(ctrl)
    return "x"
end

function TUIt0One!(ctrl::AbstractDict,
                   response::AbstractString)
    t0 = parse(Float64,response)
    samp = ctrl["run"][ctrl["i"]]
    sett0!(samp,t0)
    setBwin!(samp)
    setSwin!(samp)
    TUIplotter(ctrl)
    return "xx"
end

function TUIt0AutoAll!(ctrl::AbstractDict)
    sett0!(ctrl["run"])
    setBwin!(ctrl["run"])
    setSwin!(ctrl["run"])
    TUIplotter(ctrl)
    return "x"
end

function TUIt0All!(ctrl::AbstractDict,
                   response::AbstractString)
    t0 = parse(Float64,response)
    sett0!(ctrl["run"],t0)
    setBwin!(ctrl["run"])
    setSwin!(ctrl["run"])
    TUIplotter(ctrl)
    return "xx"
end

function TUIoneAutoBlankWindow!(ctrl::AbstractDict)
    TUIwindowHandler!(ctrl;all=false,single=true,blank=true)
end
function TUIallAutoBlankWindows!(ctrl::AbstractDict)
    TUIwindowHandler!(ctrl;all=true,single=true,blank=true)
end
function TUIoneAutoSignalWindow!(ctrl::AbstractDict)
    TUIwindowHandler!(ctrl;all=false,single=true,blank=false)
end
function TUIallAutoSignalWindows!(ctrl::AbstractDict)
    TUIwindowHandler!(ctrl;all=true,single=true,blank=false)
end
function TUIoneSingleBlankWindow!(ctrl::AbstractDict,
                                  response::AbstractString)
    TUIwindowHandler!(ctrl;response=response,all=false,single=true,blank=true)
end
function TUIoneMultiBlankWindow!(ctrl::AbstractDict,
                                 response::AbstractString)
    TUIwindowHandler!(ctrl;response=response,all=false,single=false,blank=true)
end
function TUIallSingleBlankWindows!(ctrl::AbstractDict,
                                   response::AbstractString)
    TUIwindowHandler!(ctrl;response=response,all=true,single=true,blank=true)
end
function TUIallMultiBlankWindows!(ctrl::AbstractDict,
                                  response::AbstractString)
    TUIwindowHandler!(ctrl;response=response,all=true,single=false,blank=true)
end
function TUIoneSingleSignalWindow!(ctrl::AbstractDict,
                                   response::AbstractString)
    TUIwindowHandler!(ctrl;response=response,all=false,single=true,blank=false)
end
function TUIoneMultiSignalWindow!(ctrl::AbstractDict,
                                  response::AbstractString)
    TUIwindowHandler!(ctrl;response=response,all=false,single=false,blank=false)
end
function TUIfixOneBlankLength!(ctrl::AbstractDict,
                               response::AbstractString)
    TUIwindowHandler!(ctrl;len=parse(Float64,response),all=false,blank=true)
end
function TUIfixAllBlankLengths!(ctrl::AbstractDict,
                                response::AbstractString)
    TUIwindowHandler!(ctrl;len=parse(Float64,response),all=true,blank=true)
end
function TUIallSingleSignalWindows!(ctrl::AbstractDict,
                                    response::AbstractString)
    TUIwindowHandler!(ctrl;response=response,all=true,single=true,blank=false)
end
function TUIallMultiSignalWindows!(ctrl::AbstractDict,
                                   response::AbstractString)
    TUIwindowHandler!(ctrl;response=response,all=true,single=false,blank=false)
end
function TUIwindowHandler!(ctrl::AbstractDict;
                           response::AbstractString="",
                           len::Float64=-1.0,
                           all::Bool=false,
                           single::Bool=false,
                           blank::Bool=false)
    target = ifelse(all,ctrl["run"],ctrl["run"][ctrl["i"]])
    fun! = ifelse(blank,setBwin!,setSwin!)
    next = "xx"
    if len > 0
        fun!(target;len=len)
    elseif response==""
        fun!(target)
        next = "x"
    else
        win = string2windows(target,response,single)
        fun!(target,win)
    end
    TUIplotter(ctrl)
    return next
end

function TUImoveWin!(ctrl::AbstractDict,
                     response::AbstractString)
    shift_windows!(ctrl["run"],parse(Float64,response))
    TUIplotter(ctrl)
    return "x"
end

function TUItransformation!(ctrl::AbstractDict,
                            response::AbstractString)
    if response=="L"
        ctrl["transformation"] = "log"
    elseif response=="s"
        ctrl["transformation"] = "sqrt"
    else
        ctrl["transformation"] = ""
    end
    TUIplotter(ctrl)
    return "x"
end

function TUIprocess!(ctrl::AbstractDict)
    println("Fitting the model...")
    ctrl["fit"] = process!(ctrl["run"],ctrl["method"];setGroup=false,
                           reject_outliers=Base.get(ctrl,"reject_outliers",true))
    ctrl["priority"]["process"] = false
    println("Done")
    return nothing
end

function TUIexport2json(ctrl::AbstractDict,
                        response::AbstractString)
    ratios = averat(ctrl["run"],ctrl["method"],ctrl["fit"])
    fname = splitext(response)[1]*".json"
    export2IsoplotR(ratios,ctrl["method"];fname=fname)
    return "xx"
end

function TUIexport2csv(ctrl::AbstractDict,
                       response::AbstractString)
    tab, out = TUIexportHelper(ctrl["run"], ctrl["method"], ctrl["fit"])
    fname = splitext(response)[1]*".csv"
    CSV.write(fname,tab)
    return out
end

function TUIexportHelper(run::Vector{Sample},method::Gmethod,fit::Gfit)
    tab = averat(run,method,fit)
    out = "xx"
    return tab, out
end
function TUIexportHelper(run::Vector{Sample},method::Cmethod,fit::Cfit)
    tab = concentrations(run,method,fit)
    out = "xx"
    return tab, out
end

function TUIimportLog!(ctrl::AbstractDict,
                       response::AbstractString;
                       verbose::Bool=false)
    TUIclear!(ctrl)
    ctrl["log"] = true
    history = CSV.read(response,DataFrame)
    for row in eachrow(history)
        try
            if verbose println(row) end
            dispatch!(ctrl;key=String(row[1]),response=String(row[2]),verbose=verbose)
        catch e
            println(e)
        end
    end
    ctrl["log"] = false
    return nothing
end

function TUIexportLog(ctrl::AbstractDict,
                      response::AbstractString)
    CSV.write(response,ctrl["history"][1:end-1,:])
    return "xx"
end

function TUIopenTemplate!(ctrl::AbstractDict,
                          response::AbstractString)
    include(response)
    Base.invokelatest() do
        ctrl["format"] = format
        ctrl["head2name"] = head2name
        ctrl["day_first"] = day_first
        ctrl["multifile"] = multifile
        ctrl["nblocks"] = nblocks
        ctrl["method"] = method
        ctrl["transformation"] = transformation
        if isnothing(method)
            ctrl["priority"]["method"] = true
            ctrl["priority"]["fractionation"] = true
        else
            ctrl["priority"]["method"] = false
            ctrl["priority"]["fractionation"] = TUIfractionationChecked(method)
        end
        ctrl["priority"]["process"] = true
        if !isnothing(ctrl["run"]) 
            TUIsetGroups!(ctrl) 
        end
        ctrl["fit"] = nothing
        ctrl["atomic"] = ""
        ctrl["template"] = true
    end
    return "xx"
end

function TUIfractionationChecked(method::Gmethod)
    return length(method.standards) == 0
end
function TUIfractionationChecked(method::Cmethod)
    return length(method.groups) == 0
end

function TUIsaveTemplate(ctrl::AbstractDict,
                         response::AbstractString)
    open(response, "w") do file
        write(file,"format = \"" * ctrl["format"] * "\"\n")
        write(file,"multifile = " * string(ctrl["multifile"]) * "\n")
        write(file,"head2name = " * string(ctrl["head2name"]) * "\n")
        write(file,"day_first = " * string(ctrl["day_first"]) * "\n")
        write(file,"transformation = \"" * ctrl["transformation"] * "\"\n")
        write(file,"nblocks = " * string(ctrl["nblocks"]) * "\n")
        if !isnothing(ctrl["method"])
            write(file,TUImethod2text(ctrl["method"])) 
        else
            write(file,"method = nothing\n")
        end
    end
    return "xx"
end

function TUImethod2text(m::Gmethod)
    out  = "method = Gmethod(name=\"" * m.name * "\",\n"
    out *= "                 P=Pairing(ion=\"" * m.P.ion * "\",proxy=\"" * m.P.proxy * "\",channel=\"" * m.P.channel * "\"),\n"
    out *= "                 D=Pairing(ion=\"" * m.D.ion * "\",proxy=\"" * m.D.proxy * "\",channel=\"" * m.D.channel * "\"),\n"
    out *= "                 d=Pairing(ion=\"" * m.d.ion * "\",proxy=\"" * m.d.proxy * "\",channel=\"" * m.d.channel * "\"),\n"
    out *= "                 nblank = " * string(m.nblank) * ",\n"
    out *= "                 ndrift = " * string(m.ndrift) * ",\n"
    out *= "                 ndown = " * string(m.ndown) * ",\n"
    out *= "                 PAcutoff = " * string(m.PAcutoff) * ",\n"
    out *= "                 fity0 = " * string(m.fity0) * ",\n"
    out *= "                 sweepcov = " * string(m.sweepcov) * ")\n"
    out *= "method.groups = " * string(m.groups) * "\n"
    out *= "method.bias = " * TUIcalibration2template(m.bias) * "\n"
    out *= "method.standards = " * string(m.standards) * "\n"
    pairings = Dict("method.P" => m.P, "method.D" => m.D, "method.d" => m.d)
    for (pairing_key,pairing) in pairings
        for (interference_key, interference) in pairing.interferences
            out *= pairing_key * ".interferences[\"" * interference_key * "\"] = "
            out *= TUIinterference2template(interference) * "\n"
        end
    end
    return out
end

function TUIcalibration2template(calibration::Calibration)
    out  = "Calibration(num=" * string(calibration.num)
    out *= ", den=" * string(calibration.den) 
    out *= ", standards=" * string(calibration.standards)
    out *= ", mass_shift=" * string(calibration.mass_shift) * ")"
    return out
end

function TUIinterference2template(interference::Interference)
    out  = "Interference(proxy=\"" * string(interference.proxy) * "\""
    out *= ", channel=\"" * string(interference.channel) * "\""
    out *= ", bias=" * string(interference.bias) * ")"
    return out
end

function TUIinterference2template(interference::MonoInterference)
    out  = "MonoInterference(metal=\"" * string(interference.metal) * "\""
    out *= ", oxide=\"" * string(interference.oxide) * "\""
    out *= ", standards=" * string(interference.standards) * ")"
    return out
end

function TUImethod2text(method::Cmethod)
    out  = "elements = " * string(method.elements) * "\n"
    out *= "groups = " * string(method.groups) * "\n"
    out *= "internal = " * string(method.internal) * "\n"
    out *= "nblank = " * string(method.nblank) * "\n"
    out *= "method = Cmethod(elements,groups,internal,nblank)"
    return out
end

function TUIrefmats2text(refmats::AbstractDict)
    chunks = String[]
    for (k,v) in refmats
        push!(chunks, "\"" * k * "\" => \"" * v * "\"")
    end
    out = "Dict(" * join(chunks,",") * ")"
    return out
end

function TUIsetNblank!(ctrl::AbstractDict,
                       response::AbstractString)
    ctrl["method"].nblank = parse(Int,response)
    return "x"
end

function TUIsetNdrift!(ctrl::AbstractDict,
                       response::AbstractString)
    ndrift = parse(Int,response)
    if ndrift < 1 @warn "ndrift must be >0.Setting ndrift=1." end
    ctrl["method"].ndrift = max(1,ndrift)
    return "x"    
end

function TUIsetNdown!(ctrl::AbstractDict,
                      response::AbstractString)
    ctrl["method"].ndown = parse(Int,response)
    return "x"    
end

function TUIPAlist(ctrl::AbstractDict)
    for i in eachindex(ctrl["run"])
        samp = ctrl["run"][i]
        channels = getChannels(ctrl["method"])
        dat = getSignals(samp)[:,channels]
        maxval = maximum(Matrix(dat))
        formatted = @sprintf("%.*e", 3, maxval)
        println(formatted*" ("*samp.sname*")")
    end
    return "x"
end

function TUIsetPAcutoff!(ctrl::AbstractDict,
                         response::AbstractString)
    cutoff = tryparse(Float64,response)
    ctrl["method"].PAcutoff = ifelse(isnothing(cutoff),Inf,cutoff)
    return "xx"
end

function TUItoggleFity0!(ctrl::AbstractDict)
    method = ctrl["method"]
    if method isa Gmethod
        method.fity0 = !method.fity0
        if method.fity0
            println("The isochron intercepts (y0) of the age standards " *
                    "will be fitted along with the fractionation parameters.")
        else
            println("The isochron intercepts (y0) of the age standards " *
                    "are fixed at their nominal values.")
        end
    else
        println("This option only applies to geochronology methods.")
    end
    return nothing
end

function TUItoggleDayFirst!(ctrl::AbstractDict)
    ctrl["day_first"] = !ctrl["day_first"]
    if ctrl["day_first"]
        println("Ambiguous dates (e.g. 06/07/2026) will be read as day/month/year.")
    else
        println("Ambiguous dates (e.g. 06/07/2026) will be read as month/day/year.")
    end
    return nothing
end

function TUItoggleOutliers!(ctrl::AbstractDict)
    ctrl["reject_outliers"] = !Base.get(ctrl,"reject_outliers",true)
    if ctrl["reject_outliers"]
        println("Outliers will be flagged in all standards and samples " *
                "when fitting the model, and excluded from the fractionation " *
                "fit, the average ratios and the internal isochrons.")
    else
        println("Outliers will not be removed from the fractionation " *
                "fit, the average ratios or the internal isochrons.")
    end
    ctrl["priority"]["process"] = true
    return nothing
end

function TUIclearPAcutoff!(ctrl::AbstractDict)
    ctrl["method"].PAcutoff = Inf
    return "x"
end

function TUIaddStandard!(ctrl::AbstractDict,
                         response::AbstractString)
    init_referenceMaterials!(;isochrons=response)
    return "x"
end

function TUIaddGlass!(ctrl::AbstractDict,
                      response::AbstractString)
    init_glass!(response)
    return "x"
end

function TUIhead2name!(ctrl::AbstractDict,
                       response::AbstractString)
    ctrl["head2name"] = response=="h"
    return "x"
end

function TUIrefresh!(ctrl::AbstractDict)
    if isnothing(ctrl["run"]) || ctrl["ICPpath"] == "" return nothing end
    if ctrl["multifile"]
        TUIloadICPdir!(ctrl,ctrl["ICPpath"])
    else
        TUIloadICPfile!(ctrl,ctrl["ICPpath"])
        TUIloadLAfile!(ctrl,ctrl["LApath"])
    end
    return nothing
end

function TUIclear!(ctrl::AbstractDict)
    default = TUIinit()
    for (k,v) in default
        ctrl[k] = v
    end
    for (i, extension) in enumerate(_KJ["extensions"])
        extension.extend!(_KJ)
    end
    return nothing
end

function TUInternochron(ctrl::AbstractDict)
    samp = ctrl["run"][ctrl["i"]]
    prior = ctrl["y0prior"]
    p = internoplot(samp,ctrl["method"],ctrl["fit"];
                    y0prior=prior.y0,sy0prior=prior.sy0,
                    title = string(ctrl["i"])*". "*samp.sname*" ["*samp.group*"]")
    display(p)
    return nothing
end

function TUIsetInternoY0!(ctrl::AbstractDict,
                          response::AbstractString)
    if strip(response) == "" # keep the current value
        return TUIapplyInternochronCache!(ctrl)
    elseif strip(response) == "n"
        ctrl["y0prior"] = (y0=NaN,sy0=Inf)
        println("Removed the prior on the internal isochron intercepts (y0).")
        return TUIapplyInternochronCache!(ctrl)
    end
    parts = split(response,',')
    if length(parts) != 2
        println("Please enter two comma-separated numbers: y0,s[y0]")
        return nothing
    end
    y0, sy0 = tryparse.(Float64,strip.(parts))
    if isnothing(y0) || isnothing(sy0)
        println("Please enter two comma-separated numbers: y0,s[y0]")
        return nothing
    end
    if !(sy0 > 0 && isfinite(sy0))
        println("s[y0] must be a finite positive number.")
        return nothing
    end
    ctrl["y0prior"] = (y0=y0,sy0=sy0)
    println("The internal isochron intercepts (y0) will be anchored to " *
            string(y0) * " ± " * string(sy0) * " (1σ).")
    return TUIapplyInternochronCache!(ctrl)
end

# Carry out the action that was cached before the y0 prompt:
# either switch to the internal isochron view that was cached by
# TUIinternochronFit! or TUIinternochronPlot! and plot it, plot the
# pooled internal isochron cached by TUIpooledInternoplot, or
# continue to the .csv export cached by TUIexportInternochron!.
# Returns the next step of the TUI.
function TUIapplyInternochronCache!(ctrl::AbstractDict)
    cache = ctrl["cache"]
    ctrl["cache"] = nothing
    if cache == "internocsv"
        pop!(ctrl["chain"]) # replace "internoy0" with "internocsv"
        return "internocsv"
    end
    if cache isa NamedTuple && haskey(cache,:pooled)
        prior = ctrl["y0prior"]
        p = internoplot(ctrl["run"],ctrl["method"],ctrl["fit"],cache.pooled;
                        y0prior=prior.y0,sy0prior=prior.sy0,
                        title=cache.title)
        display(p)
        return "xx"
    end
    if cache in ("internochron","isochron")
        ctrl["atomic"] = cache
    end
    TUIplotter(ctrl)
    return "xx"
end

# The .csv export of the internal isochrons is cached until the
# user has answered the y0 prompt (see TUIsetInternoY0!)
function TUIexportInternochron!(ctrl::AbstractDict)
    ctrl["cache"] = "internocsv"
    return "internoy0"
end

function internochron2csv(ctrl::AbstractDict,
                          fname::AbstractString)
    prior = ctrl["y0prior"]
    tab = internochron(ctrl["run"],ctrl["method"],ctrl["fit"];
                       y0=prior.y0,sy0=prior.sy0)
    CSV.write(fname,tab)
    return "x"
end

function CSVhelper(samp::Sample,
                   method::Gmethod,
                   fit::Gfit)
    a = atomic(samp,method,fit;add_xy=true)
    out = DataFrame(method.P.ion => a.P, 
                    method.D.ion => a.D, 
                    method.d.ion => a.d)
    if "x" in names(a) out.x = a.x end
    if "y" in names(a) out.y = a.y end
    return out
end
function CSVhelper(samp::Sample,
                   method::Cmethod,
                   fit::Cfit)
    return concentrations(samp,method,fit)
end

function TUItimeresolved2csv(ctrl::AbstractDict,
                             dname::AbstractString)
    for samp in ctrl["run"]
        fname = samp.sname * ".csv"
        path = joinpath(dname,fname)
        df = CSVhelper(samp,ctrl["method"],ctrl["fit"])
        CSV.write(path,df)
    end
    return "xx"
end

function TUIpooledInternochron(ctrl::AbstractDict)
    if !(ctrl["method"] isa Gmethod) || emptyFit(ctrl["fit"])
        println("Pooled internal isochrons require a geochronology " *
                "method and processed data.")
        return nothing
    end
    return "pooledInternochron"
end

function TUIpooledInternochronByPrefix(ctrl::AbstractDict,
                                       response::AbstractString)
    prefix = strip(response)
    if !any(contains(prefix),getSnames(ctrl["run"]))
        println("No spot names contain '" * prefix * "'.")
        return nothing
    end
    return TUIpooledInternoplot(ctrl,prefix,prefix)
end

function TUIpooledInternochronByNumber(ctrl::AbstractDict,
                                       response::AbstractString)
    selection = TUIparseNumbers(response)
    ns = length(ctrl["run"])
    if isnothing(selection) || isempty(selection) ||
        !all(1 .<= selection .<= ns)
        println("Please enter a comma-separated list of numbers " *
                "between 1 and " * string(ns) * " (e.g., 1,2,5-8).")
        return nothing
    end
    return TUIpooledInternoplot(ctrl,selection,
                                "spots " * replace(strip(response)," "=>""))
end

# parse a list of numbers and ranges such as "1,2,5-8" into a vector
# of integers, or return nothing if this fails
function TUIparseNumbers(response::AbstractString)
    out = Int[]
    for part in split(response,",")
        bounds = tryparse.(Int,strip.(split(part,"-")))
        if any(isnothing,bounds) || !(length(bounds) in (1,2))
            return nothing
        end
        append!(out,bounds[1]:bounds[end])
    end
    return unique(out)
end

# The pooled internal isochron plot is cached until the user has
# answered the y0 prompt (see TUIsetInternoY0!)
function TUIpooledInternoplot(ctrl::AbstractDict,
                              selection,
                              title::AbstractString)
    ctrl["cache"] = (pooled=selection,title=title)
    return "internoy0"
end

function TUImapper(ctrl::AbstractDict)
    TUImap(ctrl)
    return "map"
end

function TUImap(ctrl::AbstractDict)
    ctrl["cache"] = CSVhelper(ctrl["run"][ctrl["i"]],
                              ctrl["method"],ctrl["fit"])
    colnames = names(ctrl["cache"])
    selected_column = colnames[ctrl["mapcolumn"]]
    p = plotMap(ctrl["cache"],
                selected_column;
                clims=ctrl["clims"])
    tit = string(ctrl["i"]) * ". " * ctrl["run"][ctrl["i"]].sname
    Plots.title!(p, tit)
    display(p)
    return nothing
end

function TUIchooseMapColumn!(ctrl::AbstractDict,
                             response::AbstractString)
    ctrl["mapcolumn"] = parse(Int,response)
    TUImap(ctrl)
    return "x"
end

function TUImapPrevious!(ctrl::AbstractDict)
    ctrl["i"] -= 1
    if ctrl["i"]<1 ctrl["i"] = length(ctrl["run"]) end
    return TUImap(ctrl)
end

function TUImapNext!(ctrl::AbstractDict)
    ctrl["i"] += 1
    if ctrl["i"]>length(ctrl["run"]) ctrl["i"] = 1 end
    return TUImap(ctrl)
end

function TUIchooseClims!(ctrl::AbstractDict,
                         response::AbstractString)
    if response == "r"
        ctrl["clims"] = ()
    else
        parts = split(response,',')
        if length(parts)>1
            min = tryparse(Float64,parts[1])
            max = tryparse(Float64,parts[2])
        else
            min = nothing
            max = nothing
        end
        if isnothing(min) || isnothing(max)
            ctrl["clims"] = ()
        else
            ctrl["clims"] = (min,max)
        end
    end
    TUImap(ctrl)
    return "x"
end

function TUItodo!(ctrl::AbstractDict)
    println("This function has not yet been implemented, " * 
            "because KJ is still in development. " * 
            "Please check again later.")
    return nothing
end
