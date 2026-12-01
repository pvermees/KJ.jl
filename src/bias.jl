"""
    fit_bias(run::Vector{Sample}, method::Gmethod, blank::AbstractDataFrame)

Fit mass bias corrections for isotope ratios.

Identifies and corrects for systematic bias in isotope ratio measurements
using reference materials with known ratios.

# Arguments
- `run`: Vector of samples including reference materials
- `method`: Geochronology method definition
- `blank`: Fitted blank corrections

# Returns
- Dictionary of fitted corrections. Isotope-ratio bias entries are keyed by
    element name; mono-interference bias entries are keyed by proxy channel.
"""
function fit_bias(run::Vector{Sample},
                  method::Gmethod,
                  blank::AbstractDataFrame)
    out = Dict{String,AbstractBias}()
    pairings = (method.P,method.D,method.d)
    for pairing in pairings
        for (key,interference) in pairing.interferences
            add_bias!(out,run,method,blank,key,interference)
        end
    end
    calibration = method.bias
    if length(calibration.standards) > 0
        bias_key = channel2element(calibration.num.ion)
        out[bias_key] = fit_bias(run,method,calibration,blank)
    end
    return out
end
function fit_bias(run::Vector{Sample},
                  m::Gmethod,
                  c::Calibration,
                  blank::AbstractDataFrame)
    mass_num = get_proxy_isotope(c.num.ion)
    mass_den = get_proxy_isotope(c.den.ion)
    bd = calibration2bd(m,c)
    cruncher_groups = Dict()
    for group in c.standards
        standard = m.groups[group]
        y = get_bias_truth(m,c,standard)
        selection = group2selection(run,group)
        ns = length(selection)
        crunchers = Vector{NamedTuple}(undef,ns)
        for i in eachindex(selection)
            samp = run[selection[i]]
            crunchers[i] = BCruncher(samp,c,blank)
        end
        if haskey(cruncher_groups, standard)
            append!(cruncher_groups[standard].crunchers,crunchers)
        else
            cruncher_groups[standard] = (y=y,crunchers=crunchers)
        end
    end
    init = [init_bias(cruncher_groups;bd=bd);
            zeros(m.nbias-1)]
    objective = (par) -> SS(par,mass_num,mass_den,bd,cruncher_groups)
    optimum = Optim.optimize(objective,init)
    fit = Optim.minimizer(optimum)
    return Bias(mass_num,mass_den,fit)
end
export fit_bias

function init_bias(cruncher_groups::AbstractDict; 
                   bd::AbstractFloat=1.0)
    bias = 0.0
    ncg = length(cruncher_groups)
    for group in values(cruncher_groups)
        ytrue = group.y*bd
        bmb = 0.0
        Dmb = 0.0
        for c in group.crunchers
            bmb += sum(c.bmb)
            Dmb += sum(c.Dmb)
        end
        ymeas = bmb/Dmb
        bias += log(ymeas/ytrue)/ncg
    end
    return bias
end

function add_bias!(bias::AbstractDict,
                   run::Vector{Sample},
                   method::Gmethod,
                   blank::AbstractDataFrame,
                   ion::AbstractString,
                   interference::Interference)
    calibration = interference.bias
    if length(calibration.standards) > 0
        bias_key = channel2element(calibration.num.ion)
        bias[bias_key] = fit_bias(run,method,calibration,blank)
    end
end

function calibration2bd(m::Gmethod,
                        c::Calibration)
    if c.den.ion == m.D.ion && c.num.ion != m.d.ion
        return iratio(c.num.ion,m.d.ion)
    elseif c.num.ion == m.D.ion && c.den.ion != m.d.ion
        return iratio(m.d.ion,c.den.ion) # flipped
    else
        return 1.0
    end
end

function get_bias_truth(m::Gmethod,
                        c::Calibration,
                        standard::AbstractString)
    y = iratio(c.num.ion,c.den.ion)
    if isnothing(y)
        a = getAnchor(m.name,standard)
        if isnothing(a.y)
            @warn "KJ currently does not accommodate isochronous standards for the bias correction."
            return 1.0
        end
        if m.D.proxy == c.den.ion
            return a.y
        elseif m.D.proxy == c.num.ion
            return 1/a.y
        else
            @warn "The calibration isotope is not part of the method."
            return 1.0
        end
    else
        return y
    end
end

function bias_correction(bias::Bias,
                         mass_num::Int,
                         mass_den::Int;
                         t::AbstractVector,
                         other...)
    if mass_num == mass_den
        N = ones(length(t))
    else
        N = log(mass_num/mass_den)
    end
    if bias.mass_num == bias.mass_den
        D = ones(length(t))
    else
        D = log(bias.mass_num/bias.mass_den)
    end
    beta = N/D
    return polyFac(bias.par,t).^beta
end
function bias_correction(bias::Bias,
                         num::AbstractString,
                         den::AbstractString,
                         t::AbstractVector)
    mass_num = get_proxy_isotope(num)
    mass_den = get_proxy_isotope(den)
    return bias_correction(bias,mass_num,mass_den;t=t)
end

function BCruncher(samp::Sample,
                   calibration::Calibration,
                   blank::AbstractDataFrame)
    Dch = calibration.den.channel
    bch = calibration.num.channel
    return BCruncher(samp,Dch,bch,blank)
end

function BCruncher(samp::Sample,
                   Dch::AbstractString,
                   bch::AbstractString,
                   blank::AbstractDataFrame)
    dat = swinData(samp)
    t = dat.t
    Dm = dat[:,Dch]
    bm = dat[:,bch]
    if isPolyBlank(blank)
        bDt = polyVal(blank[:,Dch],t)
        bbt = polyVal(blank[:,bch],t)
    else
        selection = findfirst(==(samp.sname),blank[:,:sample])
        bDt = fill(blank[selection,Dch],length(t))
        bbt = fill(blank[selection,bch],length(t))
    end
    Dmb = Dm - bDt
    bmb = bm - bbt
    b_vs_D = hcat(Dmb,bmb)
    covmat = df2cov(b_vs_D)
    vD = covmat[1,1]
    vb = covmat[2,2]
    sDb = covmat[1,2]

    return (Dmb=Dmb,bmb=bmb,
            bDt=bDt,bbt=bbt,
            vD=vD,vb=vb,sDb=sDb,t=t)

end
