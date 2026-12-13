"""
KJ

A Julia package to process LA-ICP-MS data
"""
module KJ

using DataFrames, Dates, LinearAlgebra, Plots, Printf

import Statistics, Distributions, Optim, CSV, ForwardDiff, FiniteDiff, Random

include("init.jl")
include("json.jl")
include("types.jl")
include("OrderedDict.jl")
include("KJmethod.jl")
include("KJfit.jl")
include("Calibration.jl")
include("parser.jl")
include("blocks.jl")
include("io.jl")
include("accessors.jl")
include("toolbox.jl")
include("sweepcov.jl")
include("windows.jl")
include("plots.jl")
include("diagnostic.jl")
include("map.jl")
include("blank.jl")
include("outliers.jl")
include("interference.jl")
include("crunch.jl")
include("predict.jl")
include("anchors.jl")
include("fractionation.jl")
include("bias.jl")
include("MonoBias.jl")
include("process.jl")
include("atomic.jl")
include("averat.jl")
include("concentrations.jl")
include("internochron.jl")
include("internoplot.jl")
include("TUIcache.jl")
include("TUImessages.jl")
include("TUIactions.jl")
include("TUI.jl")
include("LADR2KJ.jl")

init_KJ!()

end
