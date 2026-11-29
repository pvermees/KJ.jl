"""
    interference_correction(dat::AbstractDataFrame, interferences::AbstractDict; bias=Dict(), blank=DataFrame())
    interference_correction(dat::AbstractDataFrame, ion::AbstractString, interference::Interference; bias=Dict(), blank=DataFrame())
    interference_correction(dat::AbstractDataFrame, proxy_channel::AbstractString, interference::MonoInterference; bias=Dict(), blank=DataFrame())

Apply interference corrections to measured data.

# Arguments
- `dat`: DataFrame containing measured data with a time column
- `interferences`: Dictionary of interferences to correct for, or a single ion/channel and interference
- `bias`: Dictionary of bias corrections; required for mono-interference
    corrections and must contain the proxy-channel entry
- `blk`: Blank-fit DataFrame matching the number of rows in `dat`, containing the relevant channel columns

# Returns
- Vector of interference contributions; the dictionary overload returns their sum
"""
function interference_correction(dat::AbstractDataFrame,
                                 interferences::AbstractDict;
                                 bias::AbstractDict=Dict(),
                                 blk::AbstractDataFrame=DataFrame())
    out = zeros(size(dat,1))
    for (key,interference) in interferences
        out .+= interference_correction(dat,key,interference;
                                        bias=bias,blk=blk)
    end
    return out
end
function interference_correction(dat::AbstractDataFrame,
                                 ion::AbstractString,
                                 interference::Interference;
                                 bias::AbstractDict=Dict(),
                                 blk::AbstractDataFrame=DataFrame())
    ch = interference.channel
    meas = dat[:,ch]
    bkg = blk[:,ch]
    y = iratio(ion,interference.proxy)
    mf = bias4interference(dat,ion,interference,bias)
    return @. (meas - bkg) * y * mf
end
function interference_correction(dat::AbstractDataFrame,
                                 proxy_channel::AbstractString,
                                 interference::MonoInterference;
                                 bias::AbstractDict=Dict(),
                                 blk::AbstractDataFrame=DataFrame())
    meas = dat[:,proxy_channel]
    bkg = blk[:,proxy_channel]
    mf = polyFac(bias[proxy_channel].par,dat.t)
    return @. (meas - bkg) * mf
end
export interference_correction

function bias4interference(dat::AbstractDataFrame,
                           ion::AbstractString,
                           interference::Interference,
                           bias::AbstractDict)
    element = channel2element(ion)
    if haskey(bias,element)
        mf = bias_correction(bias[element],ion,
                             interference.proxy,dat.t)
    else
        mf = ones(size(dat,1))
    end
    return mf
end