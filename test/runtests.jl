using Test, KJ, Dates, DataFrames, Plots
import Distributions, CSV, Statistics, Random, LinearAlgebra

include("synthetic.jl")

function loadtest(;dname="data/Lu-Hf",
                  verbose=false)
    myrun = load(dname;format="Agilent")
    if verbose summarise(myrun) end
    return myrun
end

function plottest(option="all")
    myrun = loadtest()
    if option in (1,"all")
        p = KJ.plot(myrun[1];
                    channels=["Hf176 -> 258","Hf178 -> 260"])
        @test p isa Plots.Plot
        display(p)
    end
    if option in (2,"all")
        p = KJ.plot(myrun[1];
                    channels=["Lu175 -> 175","Hf176 -> 258","Hf178 -> 260"],
                    den="Hf178 -> 260",
                    transformation = "log")
        @test p isa Plots.Plot
        display(p)
    end
end

function windowtest(show=true)
    myrun = load("data/Lu-Hf";format="Agilent")
    setBwin!(myrun)
    setSwin!(myrun)
    i = 2
    setSwin!(myrun[i],[(70,90),(100,140)])
    setBwin!(myrun[i],[(0,22)];seconds=true)
    setSwin!(myrun[i],[(37,65)];seconds=true)
    if show
        p = KJ.plot(myrun[i];channels=["Hf176 -> 258","Hf178 -> 260"])
        display(p)
        @test p isa Plots.Plot
    end
    return myrun
end

function blanktest(;myrun=loadtest(),
                   doplot::Bool=false)
    blk0 = fitBlanks(myrun;nblank=0)
    blk2 = fitBlanks(myrun;nblank=2)
    if doplot
        p0 = KJ.plot_blanks(blk0,myrun;title="piecewise")
        p2 = KJ.plot_blanks(blk2,myrun;title="polynomial")
        p = Plots.plot(p0,p2;layout=(1,2))
        display(p)
        @test p isa Plots.Plot
    end
    return blk2
end

function mmediantest()
    n = 10
    v = collect(1:10)
    i = moving_median_indices(n;b=2)
    m = [Distributions.median(v[i[j, :]]) for j in 1:n]
    println(v)
    display(i)
    println(m)
end

function outliertest_synthetic()
    n = 100
    Random.Random.seed!(0)
    random_values = Random.rand(Distributions.Normal(0,1), n)
    random_values[50] = Random.rand(Distributions.Normal(0,10),1)[1]
    outliers = detect_outliers(random_values)
    col = ones(n)
    col[outliers] .= 0
    p1 = Plots.scatter(1:n,random_values;
                       label=nothing,
                       marker_z=col,
                       legend=false)
    mu = [0.0; 2.0]
    Sigma = [1.0 -1.2; -1.2 2.0]
    mvn = Distributions.MvNormal(mu, Sigma)
    random_matrix = Matrix(Random.rand(mvn, n)')
    random_matrix[50,1] = Random.rand(Distributions.Normal(3,10),1)[1]
    outliers_2 = detect_outliers(random_matrix)
    col = ones(n)
    col[outliers_2] .= 0
    p2 = Plots.scatter(random_matrix[:,1],
                       random_matrix[:,2];
                       label=nothing,
                       marker_z=col,
                       legend=false)
    p = Plots.plot(p1,p2;layout=(1,2))
    display(p)
    @test p isa Plots.Plot
end

function outliertest_sample(show=true)
    myrun = load("data/K-Ca";format="Agilent")
    setBwin!(myrun)
    setSwin!(myrun)
    channels = ["K39 -> 39","Ca40 -> 59","Ca44 -> 63"]
    detect_outliers!(myrun;include_samples=true,channels=channels)
    if show
        p = KJ.plot(myrun[1];
                    channels=channels,
                    transformation="log",
                    den="Ca40 -> 59")
        display(p)
        @test p isa Plots.Plot
    end
end

function methodtest(;option="all")
    if option in ("all","Lu-Hf")
        method = Gmethod(name="Lu-Hf",
                         groups=Dict("hogsbo" => "Hogsbo",
                                     "NIST612p" => "NIST612"),
                         P=Pairing(ion="Lu176",proxy="Lu175",channel="Lu175 -> 175"),
                         D=Pairing(ion="Hf176",channel="Hf176 -> 258"),
                         d=Pairing(ion="Hf177",proxy="Hf178",channel="Hf178 -> 260"),
                         standards=Set(["hogsbo"]))
        Calibration!(method;standards=Set(["NIST612p"]),mass_shift=82)
        method.D.interferences["Lu176"] = Interference(proxy="Lu175",channel="Lu175 -> 257")

        @test method.D.proxy == "Hf176"
        if option == "Lu-Hf" return method end
    end
    if option in ("all","Re-Os")
        method = Gmethod(name="Re-Os",
                         groups=Dict("Nis3" => "NiS-3",
                                     "Nist_massbias" => "NIST610",
                                     "Nist_REEint" => "NIST610",
                                     "Qmoly" => "QMolyHill"),
                         P=Pairing(ion="Re187",proxy="Re185",channel="Re185 -> 185"),
                         D=Pairing(ion="Os187",channel="Os187 -> 251"),
                         d=Pairing(ion="Os188",proxy="Os189",channel="Os189 -> 253"),
                         standards=Set(["Qmoly"]))
        Calibration!(method;standards=Set(["Nis3"]),mass_shift=64)
        Re_bias = Calibration(num=(ion="Re187",channel="Os187 -> 251"),
                              den=(ion="Re185",channel="Re185 -> 249"),
                              standards=Set(["Nist_massbias"]),
                              mass_shift=64)
        method.P.interferences["Tm169 -> 185"] = MonoInterference(metal="Lu175 -> 191",
                                                                  oxide="Ir191 -> 191",
                                                                  standards=Set(["Nist_REEint"]))
        method.D.interferences["Re187"] = Interference(proxy="Re185",
                                                       channel="Re185 -> 249",
                                                       bias=Re_bias)
         if option == "Re-Os" return method end
    end
    return nothing
end

function grouptest(verbose=false)
    myrun = loadtest(dname="data/Re-Os")
    groups=Dict("Nis3" => "NiS-3",
                "Nist_massbias" => "NIST610",
                "Nist_REEint" => "NIST610",
                "QMoly" => "QMolyHill")
    setGroup!(myrun,collect(keys(groups)))
    if verbose
        summarise(myrun;n=5)
    end
    return myrun
end

function simple_method(name::AbstractString,
                       groups::AbstractDict)
    if name == "U-Pb"
        return Gmethod(name=name,groups=groups)
    end
    ndrift = 2
    ndown = 1
    if name=="Lu-Hf"
        P = Pairing(ion="Lu176",proxy="Lu175",channel="Lu175 -> 175")
        D = Pairing(ion="Hf176",channel="Hf176 -> 258")
        d = Pairing(ion="Hf177",proxy="Hf178",channel="Hf178 -> 260")
    elseif name=="Rb-Sr"
        P = Pairing(ion="Rb87",proxy="Rb85",channel="Rb85 -> 85")
        D = Pairing(ion="Sr87",channel="Sr87 -> 103")
        d = Pairing(ion="Sr86",proxy="Sr88",channel="Sr88 -> 104")
    elseif name=="K-Ca"
        P = Pairing(ion="K40",proxy="K39",channel="K39 -> 39")
        D = Pairing(ion="Ca40",channel="Ca40 -> 59")
        d = Pairing(ion="Ca44",channel="Ca44 -> 63")
        ndrift = 1
        ndown = 0
    else
        P = Pairing()
        D = Pairing()
        d = Pairing()
    end
    return Gmethod(name=name,groups=groups,
                   P=P,D=D,d=d,
                   ndrift=ndrift,ndown=ndown)
end

function predictsettings(option::AbstractString="Lu-Hf")
    dname = nothing
    refmats = nothing
    drift = nothing
    down = nothing
    if option=="Lu-Hf"
        dname = "data/Lu-Hf"
        groups = Dict("BP" => "BP")
        drift = [4.22,0.0]
        down = [0.0,0.15]
    elseif option=="Rb-Sr"
        dname = "data/Rb-Sr"
        groups = Dict("MDC" => "MDC")
        drift = [1.0,0.0]
        down = [0.0,0.14]
    elseif option=="K-Ca"
        dname = "data/K-Ca"
        groups = Dict("MDC" => "MDC")
        drift = [100.0]
        down = [0.0]
    end
    myrun = loadtest(;dname=dname)
    method = simple_method(option,groups)
    setGroup!(myrun,method)
    detect_outliers!(myrun;channels=getChannels(method))
    fit = Gfit(method;drift=drift,down=down)
    return myrun, method, fit
end

function predictest(option="Lu-Hf";
                    snum=1,
                    transformation="log")
    myrun, method, fit = predictsettings(option)
    fit.blank = blanktest(;myrun=myrun)
    samp = myrun[snum]
    if samp.group == "sample"
        println("Not a standard")
        return samp, method, fit
    else
        p, offset = KJ.plot(samp,method;fit=fit,
                            den=method.D.channel,
                            transformation=transformation,
                            return_offset=true)
        @test p isa Plots.Plot
        display(p)
        return samp, method, fit, p, offset
    end
end
    
function partest(parname,paroffsetfact)
    samp, method, fit, p, offset = predictest()
    drift = 0.0
    down = 0.0
    for paroffset in paroffsetfact .* [-1,1]
        if parname=="drift"
            drift = fit.drift[1] + paroffset
            down = fit.down[2]
        elseif parname=="down"
            drift = fit.drift[1]
            down = fit.down[2] + paroffset
        end
        adjusted_fit = Gfit(method;
                            blank=fit.blank,
                            drift=[drift,0.0],
                            down=[0.0,down])
        plotFitted!(p,samp,method,adjusted_fit;
                    den=method.D.channel,
                    transformation="log",
                    offset=offset,
                    linecolor=:red)
    end
    @test p isa Plots.Plot
    display(p)
end

function driftest()
    partest("drift",0.5)
end

function downtest()
    partest("down",1.0)
end

function processsettings(option="Lu-Hf")
    dname = joinpath("data",option)
    head2name = true
    refmats = nothing
    snum = 1
    if option == "Lu-Hf"
        refmats =  Dict("BP -" => "BP")
    elseif option == "Rb-Sr"
        refmats = Dict("MDC -" => "MDC")
        snum = 4
    elseif option == "K-Ca"
        refmats = Dict("MDC_" => "MDC")
        snum = 1 # 1, 2, 5, 6
    elseif option == "U-Pb"
        head2name = false
        refmats = Dict("STDCZ" => "Plesovice",
                       "91500" => "91500")
        snum = 7
    end
    method = simple_method(option,refmats)
    return (dname=dname, head2name=head2name, method=method, snum=snum)
end

function processtest(option="Lu-Hf";
                     show=true,
                     verbose=false,
                     transformation="log")
    dname, head2name, method, snum = processsettings(option)
    myrun = load(dname;format="Agilent",head2name=head2name)
    fit = process!(myrun,method;verbose=verbose)
    if verbose
        println("drift=",fit.drift,", down=",fit.down)
    end
    if show
        p = KJ.plot(myrun[snum],method;fit=fit,
                    transformation=transformation,
                    den=method.D.channel)
        @test p isa Plots.Plot
        display(p)
    end
    return myrun, method, fit
end

function plot_residuals(Pm,Dm,dm,Pp,Dp,dp)
    Pmisfit = Pm.-Pp
    Dmisfit = Dm.-Dp
    dmisfit = dm.-dp
    pP = Plots.histogram(Pmisfit,xlab="εP")
    pD = Plots.histogram(Dmisfit,xlab="εD")
    pd = Plots.histogram(dmisfit,xlab="εd")
    pPD = Plots.plot(Pmisfit,Dmisfit;
                     seriestype=:scatter,xlab="εP",ylab="εD")
    pPd = Plots.plot(Pmisfit,dmisfit;
                     seriestype=:scatter,xlab="εP",ylab="εd")
    pDd = Plots.plot(Dmisfit,dmisfit;
                     seriestype=:scatter,xlab="εD",ylab="εd")
    pDP = Plots.plot(Dmisfit,Pmisfit;
                     seriestype=:scatter,xlab="εD",ylab="εP")
    pdP = Plots.plot(dmisfit,Pmisfit;
                     seriestype=:scatter,xlab="εd",ylab="εP")
    pdD = Plots.plot(dmisfit,Dmisfit;
                     seriestype=:scatter,xlab="εd",ylab="εD")
    p = Plots.plot(pP,pDP,pdP,
                   pPD,pD,pdD,
                   pPd,pDd,pd;legend=false)
    @test p isa Plots.Plot
    display(p)
end

function histest(option="Lu-Hf";show=true)
    myrun, method, fit = processtest(option;show=false)

    Pm = Float64[]; Dm = Float64[]; dm = Float64[]
    Pp = Float64[]; Dp = Float64[]; dp = Float64[]
    for samp in myrun
        if samp.group !== "sample"
            c = FCruncher(samp,method,fit)
            append!(Pm,c.pmb+c.bpt)
            append!(Dm,c.Dmb+c.bDt)
            append!(dm,c.bmb+c.bbt)
            p = predict(samp,method,fit)
            append!(Pp,p.P)
            append!(Dp,p.D)
            append!(dp,p.d)
        end
    end
    if show
        plot_residuals(Pm,Dm,dm,Pp,Dp,dp)
        df = DataFrame(Pm=Pm,Dm=Dm,dm=dm,Pp=Pp,Dp=Dp,dp=dp)
        CSV.write(joinpath(@__DIR__, "output", "hist.csv"),df)
    end
end

function PAtest()
    ps = processsettings("Lu-Hf")
    myrun = load(ps.dname)
    ps.method.PAcutoff = 1e7
    fit = process!(myrun,ps.method)
    return myrun, ps.method, fit
end

function atomictest(option="Lu-Hf")
    myrun, method, fit = processtest(option;show=false)
    a = atomic(myrun[2],method,fit)
    p1 = Plots.scatter(a.P,a.D,label="",xlabel="P",ylabel="D")
    p2 = Plots.scatter(a.D,a.d,label="",xlabel="D",ylabel="d")
    p = Plots.plot(p1,p2;layout=(1,2))
    @test p isa Plots.Plot
    display(p)
end

function averatest(option="Lu-Hf",verbose=false)
    myrun, method, fit = processtest(option;show=false)
    a = atomic(myrun[1],method,fit)
    outliers = detect_outliers(Matrix(a))
    keep = trues(size(a,1))
    keep[outliers] .= false
    PD = a.P./a.D
    dD = a.d./a.D
    p = Plots.scatter(PD[keep],dD[keep];
                      label="",xlabel="P/D",ylabel="d/D",
                      xaxis=:log,yaxis=:log,legend=:topleft)
    Plots.scatter!(p,PD[.!keep],dD[.!keep];label="",marker=:xcross)
    ratios = averat(myrun,method,fit)
    Plots.scatter!(p,[ratios[1,2]],[ratios[1,4]];
                   label="averat (without outlier rejection)",
                   marker=:square,ms=5,color=:red)
    display(p)
    if verbose println(ratios) end
    @test p isa Plots.Plot
    p = plot_averat_residuals(myrun[1],method,fit;
                              transformation="log")
    @test p isa Plots.Plot
    display(p)
    return ratios, method
end

function exporttest()
    prefixes = Dict("Lu-Hf" => "hogsbo",
                    "Rb-Sr" => "EntireCreek",
                    "K-Ca" => "EntCrk",
                    "U-Pb" => "GJ1")
    for option in ["Lu-Hf","Rb-Sr","K-Ca","U-Pb"]
        ratios, method = averatest(option)
        selection = prefix2subset(ratios,prefixes[option])
        CSV.write(joinpath(@__DIR__, "output", option * ".csv"),selection)
        export2IsoplotR(selection,method,fname = joinpath(@__DIR__, "output",option * ".json"))
    end
end

function iCaptest(verbose=true)
    myrun = load("data/iCap",format="ThermoFisher")
    method = Gmethod(name="Lu-Hf",
                     groups = Dict("610" => "NIST610","MG" => "MG-1"),
                     P = Pairing(ion="Lu176",proxy="Lu175",channel="175Lu"),
                     D = Pairing(ion="Hf176",proxy="Hf176",channel="177Hf"),
                     d = Pairing(ion="Hf177",proxy="Hf178",channel="178Hf"),
                     standards = Set(["MG"]))
    fit = process!(myrun,method)
    ratios = averat(myrun,method,fit)
    export2IsoplotR(ratios,method,fname = joinpath(@__DIR__, "output", "iCap.json"))
end

function carbonatetest(verbose=false)
    myrun = load("data/carbonate",format="Agilent")
    standards = Dict("WC1"=>"WC1")
    method = simple_method("U-Pb",standards)
    fit = process!(myrun,method)
    export2IsoplotR(myrun,method,fit;
                    prefix="Duff",
                    fname=joinpath(@__DIR__, "output", "Duff.json"))
    p = KJ.plot(myrun[4],method;fit=fit,
                transformation="log")
    @test p isa Plots.Plot
    display(p)
end

function timestamptest(verbose=true)
    myrun = load("data/timestamp/Moreira_data.csv",
                 "data/timestamp/Moreira_timestamps.csv";
                 format="Agilent")
    if verbose summarise(myrun;n=2) end
    p = KJ.plot(myrun[2];
                transformation="sqrt")
    @test p isa Plots.Plot
    display(p)
end

function mineraltest()
    internal = getInternal("zircon","Si29")
    @test internal[2] == 147600
end

function concentrationtest()
    myrun = load("data/Lu-Hf",format="Agilent")
    method = Cmethod(myrun;
                     groups=Dict("NIST612p" => "NIST612"),
                     internal=("Al27 -> 27",11167))
    fit = process!(myrun,method)
    conc = concentrations(myrun,method,fit)
    p = KJ.plot(myrun[4],method;fit=fit,
                transformation="log",
                den=method.internal[1])
    @test p isa Plots.Plot
    display(p)
    p = plot_concentration_residuals(myrun[4],method,fit;
                                     transformation="log",
                                     legend=:outerleft)
    @test p isa Plots.Plot
    display(p)
    CSV.write(joinpath(@__DIR__,"output","concentrations.csv"),conc)
    return conc
end

function daytest()
    @test KJ.automatic_datetime("06/07/2026 10:00:00") == DateTime(2026,6,7,10)
    @test KJ.automatic_datetime("06/07/2026 10:00:00";day_first=true) ==
        DateTime(2026,7,6,10)
    @test KJ.automatic_datetime("25/07/2026 10:00:00") == DateTime(2026,7,25,10)
    @test KJ.time_difference("01/02/2026 23:59:59","02/02/2026 00:00:01";
                             day_first=true) == 2.0
    @test KJ.time_difference("01/02/2026 23:59:59",
                             "02/02/2026 00:00:01") == 30*86400 + 2.0
end

function internochrontest(show=true)
    myrun = load("data/lines",format="Agilent")
    method = Gmethod(name="Lu-Hf",
                     groups=Dict("Hog" => "Hogsbo"),
                     P=Pairing(ion="Lu176",proxy="Lu175",channel="Lu175 -> 175"),
                     D=Pairing(ion="Hf176",proxy="Hf176",channel="Hf176 -> 258"),
                     d=Pairing(ion="Hf177",proxy="Hf178",channel="Hf178 -> 260"),
                     standards=Set(["Hog"]),
                     ndown=0,
                     ndrift=1)
    fit = process!(myrun,method)
    isochron = internochron(myrun,method,fit)
    CSV.write(joinpath("output","isochron.csv"),isochron)
    if show
        p = internoplot(myrun[4],method,fit;y0prior=3.55,sy0prior=0.1)
        @test p isa Plots.Plot
        display(p)
        p = internoplot_residuals(myrun[4],method,fit;
                                  y0prior=3.55,sy0prior=0.1,
                                  den="Hf176",transformation="log")
        @test p isa Plots.Plot
        display(p)
    end
end

function internochronUPbtest(show=true)
    myrun = load("data/carbonate",format="Agilent")
    method = Gmethod(name="U-Pb",groups=Dict("WC1" => "WC1"))
    fit = process!(myrun,method)
    isochron = internochron(myrun,method,fit)
    CSV.write("output/isochronUPb.csv",isochron)
    if show
        p = internoplot(myrun[5],method,fit)
        @test p isa Plots.Plot
        display(p)
    end
end

function internochronpriortest()
    myrun = load("data/carbonate",format="Agilent")
    method = Gmethod(name="U-Pb",groups=Dict("WC1" => "WC1"))
    fit = process!(myrun,method)
    samp = myrun[5]
    free = internochron(samp,method,fit)
    @test free == internochron(samp,method,fit;y0=0.8,sy0=Inf)
    y0 = free[3]
    tight = internochron(samp,method,fit;y0=y0+0.1,sy0=1e-6)
    @test isapprox(tight[3],y0+0.1;rtol=1e-4)
    @test isapprox(tight[4],1e-6;rtol=0.01)
    loose = internochron(samp,method,fit;y0=y0,sy0=1e6)
    @test isapprox(loose[3],free[3];rtol=1e-3)
    moderate = internochron(samp,method,fit;y0=y0,sy0=free[4])
    @test moderate[4] < free[4]
    tab = internochron(myrun,method,fit;y0=y0,sy0=free[4])
    @test size(tab,1) == length(myrun)
end

function pooledinternochrontest(show=true)
    myrun = load("data/carbonate",format="Agilent")
    method = Gmethod(name="U-Pb",groups=Dict("WC1" => "WC1"))
    fit = process!(myrun,method)
    single = internochron(myrun,method,fit)
    # pooling one sample reproduces its own internochron
    one = internochron(myrun,method,fit,[5])
    @test isapprox(one[1,"t"],single[5,"t"];rtol=1e-4)
    @test one[1,"name"] == myrun[5].sname
    # pooling by prefix
    prefix = "WC1"
    pooled = internochron(myrun,method,fit,prefix)
    @test size(pooled,1) == 1
    @test pooled[1,"name"] == prefix
    i = findall(contains(prefix),getSnames(myrun))
    @test pooled == internochron(myrun,method,fit,i;name=prefix)
    # (individual fits can be degenerate, e.g. WC1 - 4, so use the median)
    @test pooled[1,"s[t]"] < Statistics.median(single[i,"s[t]"])
    if show
        p = internoplot(myrun,method,fit,prefix)
        @test p isa Plots.Plot
        display(p)
        p = internoplot(myrun,method,fit,i[1:3];y0prior=0.6,sy0prior=0.1)
        @test p isa Plots.Plot
        display(p)
    end
end

function maptest()
    myrun = load("data/timestamp/NHM_data.csv",
                 "data/timestamp/NHM_timestamps.csv";
                 format="Agilent")
    method = Cmethod(myrun;
                     groups=Dict("NIST612" => "NIST612"),
                     internal=getInternal("zircon","Si29"))
    fit = process!(myrun,method)
    conc = concentrations(myrun[10],method,fit)
    p = plotMap(conc,"ppm[U] from U238";
                clims=(0,500),
                colorbar_scale=:identity)
    CSV.write("output/Umap.csv",conc)
    @test p isa Plots.Plot
    display(p)
    p = plotMap(conc,"ppm[U] from U238";
                seriestype=:scatter,
                clims=(0,500),
                colorbar_scale=:identity)
    @test p isa Plots.Plot
    display(p)
end

function map_dating_test()
    myrun = load("data/timestamp/NHM_data.csv",
                 "data/timestamp/NHM_timestamps.csv";
                 format="Agilent")
    method = Gmethod(name="U-Pb",groups=Dict("91500"=>"91500"))
    fit = process!(myrun,method)
    a = atomic(myrun[10],method,fit;add_xy=true)
    df = DataFrame(a)
    p = plotMap(df,"D";clims=(0,1e4))
    @test p isa Plots.Plot
    display(p)
end

function map_fail_test()
    myrun, method, fit = processtest()
    df = atomic(myrun[2],method,fit)
    p = plotMap(df,"P")
    @test isnothing(p)
    p = plotMap(df,"P";seriestype=:scatter)
    @test isnothing(p)
    @test_throws ArgumentError plotMap(df,"P";seriestype=:contour)
    conc = concentrationtest()
    p = plotMap(conc,"Lu175 -> Lu175")
    @test isnothing(p)
end

function glass_only_test()
    myrun = load("data/U-Pb",format="Agilent",head2name=false)
    method = Gmethod(name="U-Pb",
                     groups=Dict("GLASS" => "NIST612"))
    fit = process!(myrun,method)
    export2IsoplotR(myrun,method,fit;
                    fname=joinpath(@__DIR__,"output","UPb_with_glass.json"))
    p = KJ.plot(myrun[9],method;fit=fit,
                transformation="log",den="Pb206")
    @test p isa Plots.Plot
    display(p)
end

function synthetictest(;drift=[0.0],down=[0.0,0.0],kw...)
    method = simple_method("Lu-Hf",Dict("BP" => "BP"))
    method.ndrift = length(drift)
    method.ndown = length(down)-1
    myrun, fit = synthetic!(method;
                            drift=drift,
                            down=down,
                            lambda=1.867e-5,
                            t_std=1745.0,
                            t_smp=1029.7,
                            y0_smp=3.55,
                            y0_glass=3.544842,
                            kw...)
    return myrun, method, fit
end

function SS4test(run::Vector{Sample},
                 method::Gmethod,
                 fit::Gfit)
    out = 0.0
    for samp in run
        if haskey(method.groups,samp.group)
            standard = method.groups[samp.group]
            a = getAnchor(method.name,standard)
            c = FCruncher(samp,method,fit)
            ft = polyFac(fit.drift,c.t)
            hT = polyFac(fit.down,c.T)
            out += SS(a,ft,hT;c...)
        end
    end
    return out
end

# recover known counting + multiplicative noise from synthetic signals that
# fall by three orders of magnitude, and check the switch to the old df2cov
function sweepcovtest(;n=250,nsim=50)
    level = 10 .^ range(6,3,length=n)
    mu = hcat(0.3 .* level, level, 0.25 .* level)
    blank = fill(50.0,n,3)
    alpha = [2.0,1.5,3.0]
    rsd = [0.03,0.04,0.035]
    C = [1 0.8 0.7; 0.8 1 0.9; 0.7 0.9 1]
    R = LinearAlgebra.Diagonal(rsd) * C * LinearAlgebra.Diagonal(rsd)
    L = LinearAlgebra.cholesky(R).L
    truev = hcat([alpha[j] .* (mu[:,j] .+ blank[:,j]) .+
                  R[j,j] .* mu[:,j].^2 for j in 1:3]...)
    Random.seed!(1)
    vratio = zeros(5,3,nsim) # estimated/true variance, by fifth of the signal
    cratio = zeros(nsim)     # estimated/true covariance of channels 2 and 3
    for s in 1:nsim
        net = similar(mu)
        for i in 1:n
            net[i,:] = mu[i,:] .+ (L*randn(3)).*mu[i,:] .+
                sqrt.(alpha.*(mu[i,:].+blank[i,:])).*randn(3)
        end
        E = sweepcov(net,blank)
        v = hcat(E.v1,E.v2,E.v3)
        for k in 1:5
            r = (k-1)*n÷5+1:k*n÷5
            vratio[k,:,s] = Statistics.median(v[r,:]./truev[r,:],dims=1)
        end
        cratio[s] = E.s23[1]/(R[2,3]*mu[1,2]*mu[1,3])
    end
    @test all(abs.(Statistics.median(vratio,dims=3) .- 1) .< 0.15)
    @test abs(Statistics.median(cratio) - 1) < 0.2
    E = sweepcov(mu,blank;persweep=false)
    @test all(E.v1 .== KJ.df2cov(mu)[1,1])
end

function SStest()
    myrun, method, truefit = synthetictest(;drift=[0.0],down=[0.0,0.0])
    nstep = 50
    driftss = zeros(nstep)
    driftfit = deepcopy(truefit)
    dd = range(start=truefit.drift[1]-1.0,stop=truefit.drift[1]+1.0,length=nstep)
    for i in eachindex(dd)
        driftfit.drift[1] = driftfit.adrift[1] = dd[i]
        driftss[i] = SS4test(myrun,method,driftfit)
    end
    p = Plots.plot(dd,driftss,seriestype=:line,label="drift")
    dwn = range(start=truefit.down[2]-1.0,stop=truefit.down[2]+1.0,length=nstep)
    downss = zeros(nstep)
    downfit = deepcopy(truefit)
    for i in eachindex(dwn)
        downfit.down[2] = dwn[i]
        downss[i] = SS4test(myrun,method,downfit)
    end
    Plots.plot!(p,dwn,downss,seriestype=:line,linecolor=:red,label="down")
    @test p isa Plots.Plot
    display(p)
end

function accuracytest(;drift=[0.0],down=[0.0,0.0],show=true,kw...)
    myrun, method, truefit = synthetictest(;drift=drift,down=down,kw...)
    fit = process!(myrun,method)
    lldrift = fit.drift[1] - 3*sqrt(fit.covmat[1,1])
    uldrift = fit.drift[1] + 3*sqrt(fit.covmat[1,1])
    @test uldrift > truefit.drift[1] && lldrift < truefit.drift[1]
    lldown = fit.down[2] - 3*sqrt(fit.covmat[2,2])
    uldown = fit.down[2] + 3*sqrt(fit.covmat[2,2])
    @test uldown > truefit.down[2] && lldown < truefit.down[2]
    if show
        den = "" # "Hf176 -> 258" #
        p1 = KJ.plot(myrun[1],method;fit=fit,
                     transformation="sqrt",den=den)
        p2 = KJ.plot(myrun[4],method;fit=fit,
                     transformation="sqrt",den=den)
        p = Plots.plot(p1,p2;layout=(1,2))
        @test p isa Plots.Plot
        display(p)
    end
end

function fity0test(;offset=1.05,show=true)
    refmat = KJ.get(KJ._KJ["refmat"]["Lu-Hf"],"BP")
    nominal = refmat.y0
    sy0 = refmat.sy0
    y0_std = offset*nominal
    # two spots with different Lu/Hf, so that the standard spans the isochron
    myrun, method, truefit = synthetictest(;y0_std=y0_std,mu_std=[0.3,1.0])
    fixedfit = process!(myrun,method)
    method.fity0 = true
    refmat.sy0 = Inf # no prior: estimate y0 from the data alone
    freefit = try
        process!(myrun,method)
    finally
        refmat.sy0 = sy0
    end
    n = size(freefit.covmat,1)
    y0 = freefit.y0["BP"]
    sy0fit = y0*sqrt(freefit.covmat[n,n])
    @test abs(y0 - y0_std) < 3*sy0fit
    sdrift = sqrt(freefit.covmat[1,1])
    @test abs(freefit.drift[1]-truefit.drift[1]) < 3*sdrift
    sdown = sqrt(freefit.covmat[2,2])
    @test abs(freefit.down[2]-truefit.down[2]) < 3*sdown
    summarise(freefit)
    if show
        p = KJ.plot(myrun[1],method;fit=freefit,transformation="sqrt")
        @test p isa Plots.Plot
        display(p)
    end
end

function interference_test()
    method = methodtest(option="Lu-Hf")
    myrun = load("data/Lu-Hf";format="Agilent")
    setGroup!(myrun,method)
    blank = fitBlanks(myrun)
    dat = swinData(myrun[1])
    blk = predict(myrun[1],blank;t=dat.t)
    IP = interference_correction(dat,"Lu176",
                                 method.D.interferences["Lu176"];
                                 blk=blk)
    p = Plots.plot(dat[:,1],IP,legend=false;
                   xlabel="time (s)", 
                   ylabel="interference (P, cps)")
    @test p isa Plots.Plot
    display(p)
end

function calibration2bdtest()
    # default Lu-Hf calibration: num = d.proxy (Hf178), den = D (Hf176)
    method = methodtest(option="Lu-Hf")
    @test KJ.calibration2bd(method,method.bias) ≈ iratio("Hf178","Hf177")
    # flipped calibration: num = D (Hf176), den = Hf178
    flipped = Calibration(num=(ion="Hf176",channel="Hf176 -> 258"),
                          den=(ion="Hf178",channel="Hf178 -> 260"))
    @test KJ.calibration2bd(method,flipped) ≈ iratio("Hf177","Hf178")
    # Re interference calibration: both isotopes have fixed abundances
    method = methodtest(option="Re-Os")
    Re_bias = method.D.interferences["Re187"].bias
    @test KJ.calibration2bd(method,Re_bias) == 1.0
end

function biastest(option="all";nblank=0)
    if option in ("all","Lu-Hf")
        method = methodtest(option="Lu-Hf")
        myrun = load(joinpath("data/Lu-Hf");format="Agilent")
        setGroup!(myrun,method)
        blank = fitBlanks(myrun;nblank=nblank)
        Hf_bias = fit_bias(myrun,method,blank)
        fit = Gfit(method;blank=blank,bias=Hf_bias)
        p1 = KJ.plot(myrun[4],method;fit=fit,transformation="log",
                     channels=[method.D.channel;method.d.channel],
                     den=method.D.channel)
        if option == "Lu-Hf"
            p = p1
        end
    end
    if option in ("all","Re-Os")
        method = methodtest(option="Re-Os")
        myrun = load(joinpath("data/Re-Os");format="Agilent")
        setGroup!(myrun,method)
        detect_outliers!(myrun,method)
        blank = fitBlanks(myrun;nblank=nblank)
        ReOs_bias = fit_bias(myrun,method,blank)
        fit = Gfit(method;blank=blank,bias=ReOs_bias)
        p2 = KJ.plot(myrun[1],method;fit=fit,transformation="log",
                     channels=["Os187 -> 251","Os189 -> 253"],
                     den="Os189 -> 253")
        p3 = KJ.plot(myrun[3],method;fit=fit,transformation="log",
                     channels=["Os187 -> 251","Re185 -> 249"],
                     den="Re185 -> 249")
        p4 = KJ.plot(myrun[23],method;fit=fit,transformation="log",
                     channels=["Lu175 -> 191","Ir191 -> 191"],
                     den="Ir191 -> 191")
        if option == "Re-Os"
            p = Plots.plot(p2,p3,p4;layout=(1,3))
        end
    end
    if option == "all"
        p = Plots.plot(p1,p2,p3,p4;layout=(2,2))
    end
    @test p isa Plots.Plot
    display(p)

end

function ReOs_test()
    myrun = load("data/Re-Os";format="Agilent")
    method = methodtest(;option="Re-Os")
    method.nbias = 2
    fit = process!(myrun,method;reject_outliers=true)
    pvec = []
    for i in [1,2,13,14]#[7,8,17,18]
        push!(pvec,KJ.plot(myrun[i],method;
                           fit=fit,transformation="sqrt",
                           den=method.D.channel,
                           legend=:none))
    end
    ratios = averat(myrun,method,fit)
    CSV.write(joinpath("output","ReOs.csv"),ratios)
    export2IsoplotR(ratios,method,fname = joinpath("output","ReOs.json"))
    p = Plots.plot(pvec...;layout=(2,2))
    @test p isa Plots.Plot
    display(p)
end

function multicollector_test()
    myrun = load("data/FIN2";
                 format="FIN2",nblocks=3)
    method = Gmethod(name="U-Pb",
                     groups=Dict("91500" => "91500"),
                     P=Pairing(ion="U238",channel="238U"),
                     D=Pairing(ion="Pb206",channel="206Pb"),
                     d=Pairing(ion="Pb207",channel="207Pb"))
    Calibration!(method;standards=Set(["91500"]))
    fit = process!(myrun,method)
    summarise(myrun)
    summarise(fit)
    pvec = []
    for i in [1,2,7,8]
        push!(pvec,KJ.plot(myrun[i],method;
                           fit=fit,transformation="log",
                           den=method.D.channel,
                           channels=["238U","206Pb","207Pb"],
                           linecolor=:white,
                           legend=:none))
    end
    p = Plots.plot(pvec...;layout=(2,2))
    @test p isa Plots.Plot
    display(p)
end

function LADR2KJtest()
    ifname = joinpath(@__DIR__,"data","timestamp","timewindows_ladr.csv")
    LADR2KJ(ifname;ofile=joinpath(@__DIR__,"output","LADR.log"))
end

module test
    function extend!(_KJ::AbstractDict)
        old = _KJ["tree"]["top"]
        _KJ["tree"]["top"] = (message = "test",
                            help = "test",
                            action = old.action)
    end
end

using .test
function extensiontest(verbose=true)
    TUI(test;logbook="logs/extension.log")
end

function diagnostictest()
    pvec = []
    # elemental fractionation of a geochronology method with
    # an isochron anchor (Lu-Hf) and point anchors (U-Pb); neither has a
    # mass bias correction, so plot_mswd_bias warns and returns nothing
    for option in ("Lu-Hf","U-Pb")
        myrun, method, fit = processtest(option;show=false)
        p = plot_mswd_drift(myrun,method,fit;title=option*" drift")
        @test p isa Plots.Plot
        push!(pvec,p)
        p = @test_logs (:warn,r"mass bias") plot_mswd_bias(myrun,method,fit)
        @test isnothing(p)
    end
    # Re-Os: elemental fractionation and mass bias, including the mass
    # bias of an Interference and the MonoInterference correction
    myrun = load("data/Re-Os";format="Agilent")
    method = methodtest(;option="Re-Os")
    method.nbias = 2
    fit = process!(myrun,method;reject_outliers=true)
    p = plot_mswd_drift(myrun,method,fit;title="Re-Os drift")
    @test p isa Plots.Plot
    push!(pvec,p)
    p = plot_mswd_bias(myrun,method,fit;title="Re-Os bias")
    @test p isa Plots.Plot
    push!(pvec,p)
    # concentrations: sensitivity factors
    myrun = load("data/Lu-Hf",format="Agilent")
    method = Cmethod(myrun;
                     groups=Dict("NIST612p" => "NIST612"),
                     internal=("Al27 -> 27",11167))
    fit = process!(myrun,method)
    p = plot_mswd_drift(myrun,method,fit;title="concentration drift")
    @test p isa Plots.Plot
    push!(pvec,p)
    p = Plots.plot(pvec...;layout=(2,3),size=(1200,800),titlefontsize=10)
    @test p isa Plots.Plot
    display(p)
end

function TUItest()
    TUI(;logbook="logs/Lu-Hf.log",reset=true)
    TUI(;logbook="logs/Re-Os.log",reset=true)
    TUI(;logbook="logs/concentration.log",reset=true)
end

Plots.closeall()

@testset "load" begin loadtest(;verbose=true) end
@testset "plot raw data" begin plottest(2) end
@testset "set selection window" begin windowtest() end
@testset "set method and blanks" begin blanktest(;doplot=true) end
@testset "moving median test" begin mmediantest() end
@testset "synthetic outlier detection" begin outliertest_synthetic() end
@testset "real outlier detection" begin outliertest_sample() end
@testset "create method" begin methodtest() end
@testset "assign groups" begin grouptest(true) end
@testset "predict Lu-Hf" begin predictest("Lu-Hf";snum=1) end
@testset "predict Rb-Sr" begin predictest("Rb-Sr";snum=2) end
@testset "predict K-Ca" begin predictest("K-Ca";snum=1) end
@testset "predict drift" begin driftest() end
@testset "predict down" begin downtest() end
@testset "Lu-Hf" begin processtest("Lu-Hf") end
@testset "Rb-Sr" begin processtest("Rb-Sr") end
@testset "K-Ca" begin processtest("K-Ca") end
@testset "U-Pb" begin processtest("U-Pb") end
@testset "hist" begin histest() end
@testset "PA test" begin PAtest() end
@testset "atomic test" begin atomictest("Rb-Sr") end
@testset "averat test" begin averatest("K-Ca") end
@testset "export" begin exporttest() end
@testset "iCap" begin iCaptest() end
@testset "carbonate" begin carbonatetest() end
@testset "timestamp" begin timestamptest() end
@testset "stoichiometry" begin mineraltest() end
@testset "concentration" begin concentrationtest() end
@testset "day first dates" begin daytest() end
@testset "Lu-Hf internochron" begin internochrontest() end
@testset "UPb internochron" begin internochronUPbtest() end
@testset "internochron y0 prior" begin internochronpriortest() end
@testset "pooled internochron" begin pooledinternochrontest() end
@testset "concentration map" begin maptest() end
@testset "isotope ratio map" begin map_dating_test() end
@testset "map fail test" begin map_fail_test() end
@testset "glass as age standard test" begin glass_only_test() end
@testset "extension test" begin extensiontest() end
@testset "per-sweep covariance" begin sweepcovtest() end
@testset "synthetic data" begin SStest() end
@testset "accuracy test 1" begin accuracytest() end
@testset "accuracy test 2" begin accuracytest(drift=[-2.0]) end
@testset "accuracy test 3" begin accuracytest(down=[0.0,0.5]) end
@testset "fit y0 test" begin fity0test() end
@testset "interference test" begin interference_test() end
@testset "calibration2bd" begin calibration2bdtest() end
@testset "bias test" begin biastest("Re-Os";nblank=0) end
@testset "ReOs test" begin ReOs_test() end
@testset "MC-ICP-MS test" begin multicollector_test() end
@testset "LADR2KJ test" begin LADR2KJtest() end
@testset "diagnostic plots" begin diagnostictest() end
@testset "TUI test" begin TUItest() end
