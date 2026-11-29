"""
    predict(samp::Sample, method::Gmethod, fit::Gfit; generic_names=true)
    predict(samp::Sample, method::Cmethod, fit::Cfit)
    predict(samp::Sample, blank::AbstractDataFrame)

Predict signal intensities for a sample given fitted parameters.

Calculates expected signal values based on fractionation model, anchor points,
and bias corrections. Used for model checking and plotting fitted curves.

# Arguments
- `samp`: Sample to predict for
- `method`: Method definition
- `fit`: Fitted parameters
- `blank`: Blank fit (for blank prediction)
- `generic_names`: For geochronology predictions, use generic column names
    (P, D, d) instead of specific channels (default: true)

# Returns
- DataFrame with predicted signals, or `nothing` when a geochronology sample's
    group does not match a standard or configured interference calibration
"""
function predict(samp::Sample,
                 method::Gmethod,
                 fit::Gfit;
                 generic_names::Bool=true)
    if samp.group in method.standards
        standard = method.groups[samp.group]
        a = getAnchor(method.name,standard)
        c = FCruncher(samp,method,fit)
        ft, hT = ft_hT(fit,method.PAcutoff;c...)
        out = predict(a,ft,hT;c...)
        if !generic_names
            generic_to_specific_pred_names!(out,method)
        end
        return out
    end
    calibration = method.bias
    if samp.group in calibration.standards
        cruncher = BCruncher(samp,calibration,fit.blank)
        element = channel2element(method.D.ion)
        mf = bias_correction(fit.bias[element],
                             calibration.num.ion,
                             calibration.den.ion,
                             cruncher.t)
        standard = method.groups[samp.group]
        y = get_bias_truth(method,calibration,standard)
        bd = calibration2bd(method,calibration)
        out = predict(mf,y,bd;cruncher...)
        if !generic_names
            generic_to_specific_pred_names!(out,calibration)
        end
        return out
    end
    interferences = merge(method.P.interferences,
                          method.D.interferences,
                          method.d.interferences)
    for (key,interference) in interferences
        pred = predict(samp,key,interference,fit;
                       generic_names=generic_names)
        if !isnothing(pred)
            return pred
        end
    end
end

function predict(samp::Sample,
                 ion::AbstractString,
                 interference::Interference,
                 fit::Gfit;
                 generic_names::Bool=true)
    calibration = interference.bias
    if samp.group in calibration.standards
        cruncher = BCruncher(samp,calibration,fit.blank)
        element = channel2element(calibration.num.ion)
        mf = bias_correction(fit.bias[element],
                             calibration.num.ion,
                             calibration.den.ion,
                             cruncher.t)
        y = iratio(calibration.num.ion,calibration.den.ion)
        out = predict(mf,y,1.0;cruncher...)
        if !generic_names
            generic_to_specific_pred_names!(out,calibration)
        end
        return out
    end
    return nothing
end
function predict(samp::Sample,
                 proxy_channel::AbstractString,
                 interference::MonoInterference,
                 fit::Gfit;
                 generic_names::Bool=true)
    if samp.group in interference.standards
        cruncher = BCruncher(samp,interference,fit.blank)
        mf = bias_correction(fit.bias[proxy_channel];
                             t=cruncher.t)
        out = predict(mf,1.0,1.0;cruncher...)
        if !generic_names
            generic_to_specific_pred_names!(out,interference)
        end
        return out
    end
    return nothing
end

function predict(samp::Sample,
                 method::Cmethod,
                 fit::Cfit;
                 other...)
    if haskey(method.groups,samp.group)
        standard = method.groups[samp.group]
        internal = method.internal[1]
        dat = swinData(samp)
        bt = predict(samp,fit.blank;t=dat.t)
        S = getSignals(dat)[:,internal] .- bt[:,internal]
        C = getConcentrations(method,standard)[:,names(fit.par)]
        Cs = C[1,internal]
        return @. S * fit.par * C / Cs + bt
    else
        KJerror("notStandard")
    end
end

function predict(a::IsochronAnchor,
                 ft::AbstractVector,
                 hT::AbstractVector,
                 P::AbstractVector,
                 D::AbstractVector;
                 bpt::AbstractVector,
                 bDt::AbstractVector,
                 bbt::AbstractVector,
                 mf::AbstractVector,
                 bd::AbstractFloat,
                 Ip::AbstractVector,
                 ID::AbstractVector,
                 Ib::AbstractVector,
                 other...)
    pf = @. P*ft*hT + bpt + Ip
    Df = @. D + bDt + ID
    bf = @. (D*a.y0 + P*(a.y1-a.y0)/a.x0)*bd*mf + bbt + Ib
    return DataFrame(P=pf,D=Df,d=bf)
end

function predict(a::PointAnchor,
                 ft::AbstractVector,
                 hT::AbstractVector,
                 D::AbstractVector;
                 bpt::AbstractVector,
                 bDt::AbstractVector,
                 bbt::AbstractVector,
                 bd::AbstractFloat,
                 mf::AbstractVector,
                 Ip::AbstractVector,
                 ID::AbstractVector,
                 Ib::AbstractVector,
                 other...)
    pf = @. D*a.x*ft*hT + bpt + Ip
    Df = @. D + bDt + ID
    bf = @. D*a.y*bd*mf + bbt + Ib
    return DataFrame(P=pf,D=Df,d=bf)
end

function predict(mf::AbstractVector,
                 y::AbstractFloat,
                 bd::AbstractFloat,
                 D::AbstractVector;
                 bDt::AbstractVector,
                 bbt::AbstractVector,
                 other...)
    Df = @. D + bDt
    bf = @. D*y*bd*mf + bbt
    return DataFrame(D=Df,d=bf)
end

function predict(a::IsochronAnchor,
                 ft::AbstractVector,
                 hT::AbstractVector;
                 cruncher...)
    P = getP(a,ft,hT;cruncher...)
    D = getD(a,ft,hT;cruncher...)
    return predict(a,ft,hT,P,D;cruncher...)
end

function predict(a::PointAnchor,
                 ft::AbstractVector,
                 hT::AbstractVector;
                 cruncher...)
    D = getD(a,ft,hT;cruncher...)
    return predict(a,ft,hT,D;cruncher...)
end

function predict(mf::AbstractVector,
                 y::AbstractFloat,
                 bd::AbstractFloat=1.0;
                 cruncher...)
    D = getD(mf,y,bd;cruncher...)
    return predict(mf,y,bd,D;cruncher...)
end

function predict(samp::Sample,
                 ef::AbstractVector,
                 blank::AbstractDataFrame,
                 elements::AbstractDataFrame,
                 internal::AbstractString)
    if samp.group in _KJ["glass"].names
        dat = windowData(samp;signal=true)
        sig = getSignals(dat)
        Sm = sig[:,internal]
        concs = elements2concs(elements,samp.group)
        R = collect((concs[:,Not(internal)]./concs[:,internal])[1,:])
        bt = polyVal(blank,dat.t)
        bXt = bt[:,Not(internal)]
        bSt = bt[:,internal]
        S = Sm.-bSt
        out = copy(sig)
        out[!,Not(internal)] = @. (R*ef)'*S + bXt
        return out
    else
        KJerror("notStandard")
    end
end

function predict(samp::Sample,
                 blank::AbstractDataFrame;
                 t=nothing)
    dat = bwinData(samp)
    if isnothing(t)
        t = dat.t
    end
    if isPolyBlank(blank)
        return polyVal(blank,t)
    else
        i = findfirst(==(samp.sname), blank[:, :sample])
        nt = length(t)
        row = blank[i,Not(:sample)]
        return repeat(DataFrame(row), nt)
    end
end

export predict

function ft_hT(f::Gfit,
               PAcutoff::AbstractFloat=Inf;
               pmb::AbstractVector,
               t::AbstractVector,
               T::AbstractVector,
               other...)
    ft = polyFac(f.drift,t)
    analog = pmb .> PAcutoff
    ft[analog] = polyFac(f.adrift,t)[analog]
    hT = polyFac(f.down,T)
    return ft, hT
end

function generic_to_specific_pred_names!(df::AbstractDataFrame,
                                         method::KJmethod)
    rename!(df,:P => Symbol(method.P.channel),
               :D => Symbol(method.D.channel),
               :d => Symbol(method.d.channel))
end
function generic_to_specific_pred_names!(df::AbstractDataFrame,
                                         calibration::Calibration)
    rename!(df,:d => Symbol(calibration.num.channel),
               :D => Symbol(calibration.den.channel))
end
function generic_to_specific_pred_names!(df::AbstractDataFrame,
                                         interference::MonoInterference)
    rename!(df,:d => Symbol(interference.oxide),
               :D => Symbol(interference.metal))
end