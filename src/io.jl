"""
    load(dname::AbstractString; format="Agilent", head2name=true, normalizenames=false, day_first=false, nblocks=1, absolute_buffer=2.0, relative_buffer=0.1)
    load(dfile::AbstractString, tfile::AbstractString; format="Agilent", day_first=false)

Load LA-ICP-MS data from files.

The first method loads all files from a directory, sorts them by acquisition time,
and optionally merges them into blocks. The second method loads a single data file
with associated timestamps.

`absolute_buffer` and `relative_buffer` affect automatic window selection when
samples are merged into blocks (`nblocks > 1`).

# Arguments
- `dname`/`dfile`: Directory containing data files, or path to a single data file
- `tfile`: Path to timestamp file (for second method)
- `format`: File format - "Agilent", "ThermoFisher", or "FIN2" (default: "Agilent")
- `head2name`: Use file header for sample name (default: true)
- `normalizenames`: Normalise the column names of input data (e.g. "Sr86 -> 103" becomes :Sr86_103) (default: false)
- `day_first`: Read ambiguous numerical dates such as 06/07/2026 as
  day/month/year rather than month/day/year (default: false). Dates whose
  first field exceeds 12, or that start with a four-digit year, are always
  parsed unambiguously.
- `nblocks`: Number of consecutive samples merged into each block (default: 1, no merging)
- `absolute_buffer`: Absolute time buffer for automatic window selection (default: 2.0 seconds)
- `relative_buffer`: Relative time buffer for automatic window selection (default: 0.1)

# Returns
- Vector of Sample objects
"""
function load(dname::AbstractString;
              format::AbstractString="Agilent",
              head2name::Bool=true,
              normalizenames::Bool=false,
              day_first::Bool=false,
              nblocks::Int=1,
              absolute_buffer::AbstractFloat=2.0,
              relative_buffer::AbstractFloat=0.1)
    fnames = readdir(dname)
    samples = Vector{Sample}(undef,0)
    datetimes = Vector{DateTime}(undef,0)
    ext = getExt(format)
    for fname in fnames
        if occursin(ext,fname)
            try
                pname = joinpath(dname,fname)
                samp = readFile(pname;
                                format=format,
                                head2name=head2name,
                                normalizenames=normalizenames,
                                day_first=day_first)
                push!(samples,samp)
                push!(datetimes,samp.datetime)
            catch e
                @warn "Failed to read file $fname"
            end
        end
    end

    order = sortperm(datetimes)
    sortedsamples = samples[order]
    sorteddatetimes = datetimes[order]
    dt = sorteddatetimes .- sorteddatetimes[1]
    runtime = Dates.value.(dt) ./ 1000
    duration = runtime[end] + sortedsamples[end].dat[end,1]
    for i in eachindex(sortedsamples)
        samp = sortedsamples[i]
        samp.dat.outlier = falses(size(samp.dat,1))
        samp.dat.t = (samp.dat[:,1] .+ runtime[i])./duration
    end
    if nblocks > 1
        run = blocks(sortedsamples,nblocks;
                     absolute_buffer=absolute_buffer,
                     relative_buffer=relative_buffer)
    else
        run = sortedsamples
    end
    check_for_duplicate_snames!(run)
    return run
end

function load(dfile::AbstractString,
              tfile::AbstractString;
              format::AbstractString="Agilent",
              day_first::Bool=false)
    dat = timestamps = DataFrame()
    try
        dat = readDat(dfile,format,false;day_first=day_first)[1]
        dat.outlier = falses(size(dat,1))
        dat.t = dat[:,1] ./ dat[end,1]
    catch e
        @warn "Failed to read file $dfile"
    end
    try
        timestamps = CSV.read(tfile, DataFrame;
                              types=Dict(:Timestamp=>String))
        parse_timestamps!(timestamps;day_first=day_first)
    catch e
        @warn "Failed to read file $tfile"
    end
    run = parser_main(dat,timestamps)
    check_for_duplicate_snames!(run)
    return run
end
export load

function check_for_duplicate_snames!(run::Vector{Sample})
    snames = getSnames(run)
    if length(snames) != length(unique(snames))
        @warn "Duplicate sample names found. Appending index to duplicates."
        taken = Set{String}(snames)   # every name in use, original or new
        seen = Set{String}()
        counts = Dict{String,Int}()
        for samp in run
            name = String(samp.sname)
            if name in seen
                k = Base.get(counts, name, 1)   # KJ defines its own get()
                candidate = name
                while candidate in taken
                    k += 1
                    candidate = name * "_$k"
                end
                counts[name] = k
                samp.sname = candidate
                push!(taken, candidate)
            else
                push!(seen, name)
            end
        end
    end
end

function parse_timestamps!(timestamps::AbstractDataFrame;
                           day_first::Bool=false)
    if count(':',timestamps.Timestamp[1]) == 1
        YYMMDD = string(today())
        H = 0
        min = 0
        for i in eachindex(timestamps[:,1])
            M = parse(Int,split(timestamps.Timestamp[i], ':')[1])
            if M < min
                H += 1
            end
            min = M
            timestamps.Timestamp[i] = YYMMDD * " " * string(H) * ":" * timestamps.Timestamp[i]
        end
    end
    timestamps.Timestamp = automatic_datetime.(timestamps.Timestamp;
                                               day_first=day_first)
end

function readFile(fname::AbstractString;
                  format::AbstractString="Agilent",
                  head2name::Bool=true,
                  normalizenames::Bool=false,
                  day_first::Bool=false)
    dat, sname, datetime = readDat(fname,format,head2name,normalizenames;
                                   day_first=day_first)
    return io_df2sample(dat,sname,datetime)
end

function readDat(fname::AbstractString,
                 format::AbstractString="Agilent",
                 head2name::Bool=true,
                 normalizenames::Bool=false;
                 day_first::Bool=false)
    if contains(lowercase.(format), "agile")
        sname, datetime, header, skipto, footerskip =
            readAgilent(fname,head2name;day_first=day_first)
    elseif contains(lowercase.(format), "fin")
        sname, datetime, header, skipto, footerskip =
            readFIN(fname,head2name)
    elseif contains(lowercase.(format), "thermo")
        sname, datetime, header, skipto, footerskip =
            readThermoFisher(fname,head2name;day_first=day_first)
    else
        @error "Unknown data format: $format"
    end
    dat = CSV.read(
        fname,
        DataFrame;
        header = header,
        skipto = skipto,
        footerskip = footerskip,
        ignoreemptyrows = true,
        delim = ',',
        normalizenames=normalizenames
    )
    select!(dat, [k for (k,v) in pairs(eachcol(dat)) if !all(ismissing, v)])
    return dat, sname, datetime
end

function readAgilent(fname::AbstractString,
                     head2name::Bool=true;
                     day_first::Bool=false)
    lines = split(readuntil(fname, "Time [Sec]"), "\n")
    snamestring = head2name ? lines[1] : fname
    sname = split(split(snamestring,r"[\\/]")[end],".")[1]
    datetimeline = lines[3]
    from = findfirst(":",datetimeline)[1]+2
    to = findfirst("using",datetimeline)[1]-2
    datetime = automatic_datetime(datetimeline[from:to];day_first=day_first)
    header = 4
    skipto = 5
    footerskip = 3
    return sname, datetime, header, skipto, footerskip

end

function readThermoFisher(fname::AbstractString,
                          head2name::Bool=true;
                          day_first::Bool=false)
    lines = split(readuntil(fname, "Time"), "\n")
    snamestring = head2name ? split(lines[1],":")[1] : fname
    sname = split(split(snamestring,r"[\\/]")[end],".")[1]
    datetimeline = lines[1]
    from = findfirst(":",datetimeline)[1]+1
    to = findfirst(";",datetimeline)[1]-1
    datetime = automatic_datetime(datetimeline[from:to];day_first=day_first)
    header = length(lines)
    skipto = header + 2
    footerskip = 0
    return sname, datetime, header, skipto, footerskip
end

function readFIN(fname::AbstractString,
                 head2name::Bool=true)
    lines = split(readuntil(fname, "Time"), r"\r?\n")
    fnamebase = split(split(fname,r"[\\/]")[end],".FIN")[1]
    if head2name && isempty(fnamebase)
        snamestring = lines[3]
        sname = split(split(snamestring,r"[\\/]")[end],".FIN")[1]
    else
        sname = fnamebase
    end
    datetime = Dates.DateTime(lines[2],"EEEE, U dd, yyyy HH:MM:SS")
    header = length(lines)
    skipto = header+1
    footerskip = 0
    return sname, datetime, header, skipto, footerskip
end

function io_df2sample(df::AbstractDataFrame,
                      sname::AbstractString,
                      datetime::DateTime;
                      absolute_buffer::AbstractFloat=2.0,
                      relative_buffer::AbstractFloat=0.1)
    t = df[:,1]
    i0 = geti0(df[:,2:end])
    t0 = df[i0,1]
    bwin = autoBwin(t,t0;
                    absolute_buffer=absolute_buffer,
                    relative_buffer=relative_buffer)
    swin = autoSwin(t,t0;
                    absolute_buffer=absolute_buffer,
                    relative_buffer=relative_buffer)
    return Sample(sname,datetime,df,t0,bwin,swin,"sample")
end


"""
    export2IsoplotR(run::Vector{Sample}, method::Gmethod, fit::Gfit; prefix=nothing, fname="KJ.json")
    export2IsoplotR(ratios::AbstractDataFrame, method::Gmethod; fname="KJ.json")

Export processed data to IsoplotR JSON format.

# Arguments
- `run`: Vector of samples to export
- `ratios`: Pre-computed ratio data frame
- `method`: Geochronology method
- `fit`: Fitted parameters (for first method)
- `prefix`: Optional substring used to filter sample names (default: export all)
- `fname`: Output filename (default: "KJ.json")
"""
function export2IsoplotR(run::Vector{Sample},
                         method::Gmethod,
                         fit::Gfit;
                         prefix=nothing,
                         fname::AbstractString="KJ.json")
    ratios = averat(run,method,fit)
    if isnothing(prefix)
        export2IsoplotR(ratios,method;fname=fname)
    else
        export2IsoplotR(prefix2subset(ratios,prefix),
                        method;
                        fname=fname)
    end
end

function export2IsoplotR(ratios::AbstractDataFrame,
                         method::Gmethod;
                         fname::AbstractString="KJ.json")
    json = jsonTemplate()

    snames = ratios[:,1]
    PD = replace(ratios[:,2], NaN => "\"NA\"")
    sPD = replace(ratios[:,3], NaN => "\"NA\"")
    dD = replace(ratios[:,4], NaN => "\"NA\"")
    sdD = replace(ratios[:,5], NaN => "\"NA\"")
    rho = replace(ratios[:,6], NaN => "\"NA\"")

    datastring = "\"ierr\":1,\"data\":{"*
    "\""* method.P.ion *"/"* method.D.ion *"\":["*     join(PD,",")*"],"*
    "\"err["* method.P.ion *"/"* method.D.ion *"]\":["*join(sPD,",")*"],"*
    "\""* method.d.ion *"/"* method.D.ion *"\":["*     join(dD,",")*"],"*
    "\"err["* method.d.ion *"/"* method.D.ion *"]\":["*join(sdD,",")*"],"*
    "\"(rho)\":["*join(rho,",")*"],"*
    "\"(C)\":[],\"(omit)\":[],"*
    "\"(comment)\":[\""*join(snames,"\",\"")*"\"]"

    chronometer = method.name

    json = replace(json,"\""*chronometer*"\":{}" =>
                   "\""*chronometer*"\":{"*datastring*"}}")

    if chronometer in ["Lu-Hf","Rb-Sr","K-Ca","Re-Os"]

        old = "\"geochronometer\":\"U-Pb\",\"plotdevice\":\"concordia\""
        new = "\"geochronometer\":\""*chronometer*"\",\"plotdevice\":\"isochron\""
        json = replace(json, old => new)

        old = "\""*chronometer*"\":{\"format\":1,\"i2i\":true,\"projerr\":false,\"inverse\":false}"
        new = "\""*chronometer*"\":{\"format\":2,\"i2i\":true,\"projerr\":false,\"inverse\":true}"
        json = replace(json, old => new)

    end

    file = open(fname,"w")
    write(file,json)
    close(file)

end
export export2IsoplotR

"""
    summarise(run::Vector{Sample}; verbose=true, n=length(run))

Create a summary DataFrame of samples with their names, acquisition dates, and group assignments.

# Arguments
- `run`: Vector of Sample objects to summarize
- `verbose`: If true, print the first n rows of the summary (default: true)
- `n`: Number of rows to display when verbose is true (default: length(run))

# Returns
- DataFrame with columns: name, date, and group for each sample
"""
function summarise(run::Vector{Sample};
                   verbose=true,n=length(run))
    ns = length(run)
    snames = getSnames(run)
    groups = fill("sample",ns)
    dates = fill(run[1].datetime,ns)
    for i in eachindex(run)
        groups[i] = run[i].group
        dates[i] = run[i].datetime
    end
    out = DataFrame(name=snames,date=dates,group=groups)
    if verbose println(first(out,n)) end
    return out
end

"""
    summarize(run::Vector{Sample}; verbose=true, n=length(run))

American spelling alias for `summarise`. See [`summarise`](@ref) for details.
"""
function summarize(run::Vector{Sample};
                   verbose=true,n=length(run))
    summarise(run;verbose=verbose,n=n)
end

"""
    summarise(fit::Gfit)

Print a summary of fitted parameters from a Gfit object.

Displays drift corrections, down-hole fractionation factors, elemental drift corrections,
the covariance matrix, and bias parameters for each element.

# Arguments
- `fit`: A Gfit object containing fitted calibration parameters

# Returns
- Nothing. Output is printed to stdout.
"""
function summarise(fit::Gfit)
    println("Drift: ", fit.drift)
    println("Down: ", fit.down)
    println("Adrift: ", fit.adrift)
    print("Covariance matrix: ")
    display(fit.covmat)
    for (key, bias) in fit.bias
        println("Bias for ", key, ": ", bias.par)
    end
    n = size(fit.covmat,1) - length(fit.y0)
    for (i,refmat) in enumerate(sort(collect(keys(fit.y0))))
        y0 = fit.y0[refmat]
        sy0 = y0*sqrt(max(fit.covmat[n+i,n+i],0.0))
        println("y0 for ", refmat, ": ", y0, " ± ", sy0)
    end
end

"""
    summarize(fit::Gfit)

American spelling alias for `summarise`. See [`summarise`](@ref) for details.
"""
function summarize(fit::Gfit)
    summarise(fit)
end
export summarise, summarize

"""
    export2csv(run::Vector{Sample}, method::Gmethod, fit::Gfit; prefix=nothing, fname="KJ_export.csv")

Export processed ratios to CSV format.

# Arguments
- `run`: Vector of samples to export
- `method`: Geochronology method
- `fit`: Fitted parameters (for first method)
- `prefix`: Optional substring used to filter sample names (default: export all)
- `fname`: Output filename (default: "KJ_export.csv")
"""
function export2csv(
    run::Vector{Sample},
    method::Gmethod,
    fit::Gfit;
    prefix=nothing,
    fname::String="KJ_export.csv",
)
    ratios =
        averat(run, method, fit)
    if isnothing(prefix)
        CSV.write(fname, ratios)
    else
        CSV.write(fname, prefix2subset(ratios, prefix))
    end
end

"""
    export2csv(ratios::DataFrame; prefix=nothing, fname="KJ_export.csv")

Export processed ratios to CSV format.

# Arguments
- `ratios`: Pre-computed ratio data frame
- `prefix`: Optional substring used to filter sample names (default: export all)
- `fname`: Output filename (default: "KJ_export.csv")
"""
function export2csv(
    ratios::DataFrame;
    prefix=nothing,
    fname::String="KJ_export.csv",
)
    if isnothing(prefix)
        CSV.write(fname, ratios)
    else
        CSV.write(fname, prefix2subset(ratios, prefix))
    end
end

export export2csv
