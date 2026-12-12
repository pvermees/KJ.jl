"""
    plot(samp::Sample, method::KJmethod; channels=getChannels(method), fit=nothing, num="", den="", transformation="", ...)
    plot(samp::Sample; channels=getChannels(samp), num="", den="", transformation="", offset=get_offset(...), padding=0.1, ...)

Plot time-resolved LA-ICP-MS data for a sample.

Displays signal intensities vs time with blank and signal windows marked.
Optionally overlays fitted corrections if a fit object is provided.

# Arguments
- `samp`: Sample to plot
- `method`: Method definition required by the first overload
- `channels`: Channels to display
- `fit`: Fitted corrections to overlay (optional)
- `num`, `den`: Numerator/denominator for ratio plots (default: plot raw signals)
- `transformation`: Apply transformation ("log", "sqrt", or "")
- `xlim`, `ylim`: Plot limits (set `ylim` to :swin to auto-limit to signal window)
- `title`: Plot title
- `legend`: Legend position
- `cpalette`: Color palette
- `ms`, `ma`: Marker size and alpha
- `linecolor`, `linestyle`: Style for fitted curves (first overload only)
- `offset`: Signal offset (second overload only; defaults to an automatic value)
- `titlefontsize`: Title font size
- `return_offset`: If true, also return the offset used (default: false)
- `padding`: Accepted by the overload without a method (default: 0.1), but not
    currently used when calculating automatic y limits

The overload without a method does not accept a `fit` keyword. Both overloads
accept only the documented keywords; arbitrary plotting keywords are not
forwarded to Plots.jl.

# Returns
- Plots.jl plot object, or `(plot, offset)` when `return_offset=true`
"""
function plot(samp::Sample,
              method::KJmethod;
              channels::AbstractVector=getChannels(method),
              fit::Union{Nothing,KJfit}=nothing,
              num::AbstractString="",
              den::AbstractString="",
              transformation::AbstractString="",
              ms::Number=2,ma::Number=0.5,
              xlim=:auto,ylim=:auto,
              linecolor::Symbol=:black,
              linestyle::Symbol=:solid,
              title::AbstractString=samp.sname*" ["*samp.group*"]",
              legend=:topleft,
              cpalette=:viridis,
              titlefontsize::Number=10,
              return_offset::Bool=false)

    offset = get_offset(samp;method=method,fit=fit,
                        channels=channels,
                        transformation=transformation,
                        num=num,den=den)

    p = plot(samp;
             channels=channels,
             num=num,den=den,
             transformation=transformation,
             offset=offset,
             ms=ms,ma=ma,xlim=xlim,ylim=ylim,
             title=title,legend=legend,cpalette=cpalette,
             titlefontsize=titlefontsize)

    if !emptyFit(fit)
        if samp.group !== "sample"
            plotFitted!(p,samp,method,fit;
                        channels=channels,num=num,den=den,
                        transformation=transformation,
                        offset=offset,linecolor=linecolor,
                        linestyle=linestyle)
        end
        plotFittedBlank!(p,samp,method,fit;
                         channels=channels,num=num,den=den,
                         transformation=transformation,offset=offset,
                         linecolor=linecolor,linestyle=linestyle)
    end

    if return_offset
        return p, offset
    else
        return p
    end
end

function plot(samp::Sample;
              channels::AbstractVector=getChannels(samp),
              num::AbstractString="",
              den::AbstractString="",
              transformation::AbstractString="",
              offset::Number=get_offset(samp;transformation=transformation,num=num,den=den),
              ms::Number=2,ma::Number=0.5,
              xlim=:auto,ylim=:auto,
              title::AbstractString=samp.sname*" ["*samp.group*"]",
              legend=:topleft,
              cpalette=:viridis,
              titlefontsize=10,
              padding::Number=0.1,
              return_offset::Bool=false)

    x, y, xlab, ylab = prep_plot(samp,channels;
                                 offset=offset,num=num,den=den,
                                 transformation=transformation)
    if ylim == :auto
        ylim = get_ylim(y,[samp.bwin;samp.swin])
    elseif ylim == :swin
        ylim = get_ylim(y,samp.swin)
    end
    p = plot_signals(x,y;
                     outlier=samp.dat.outlier,
                     xlab=xlab,ylab=ylab,
                     ms=ms,ma=ma,xlim=xlim,ylim=ylim,
                     title=title,legend=legend,cpalette=cpalette,
                     titlefontsize=titlefontsize)
    buffer = (ylim[2]-ylim[1])*padding/2
    dy_win = (ylim[1] + buffer, ylim[2] - buffer)
    # plot t0:
    Plots.plot!(p,[samp.t0,samp.t0],collect(dy_win[[1,2]]);
                linecolor=:grey,linestyle=:dot,label="")
    # plot selection windows:
    for win in [samp.bwin,samp.swin]
        for w in win
            from = x[w[1]]
            to = x[w[2]]
            Plots.plot!(p,[from,from,to,to,from],
                        collect(dy_win[[1,2,2,1,1]]);
                        linecolor=:black,linestyle=:dot,label="")
        end
    end
    if return_offset
        return p, offset
    else
        return p
    end
end
export plot

# Scatter plot of the columns of y against x, in the style of KJ.plot.
# Outliers are drawn as crosses without legend labels.
function plot_signals(x::AbstractVector,
                      y::AbstractDataFrame;
                      outlier::AbstractVector{Bool}=falses(length(x)),
                      xlab::AbstractString="",
                      ylab::AbstractString="",
                      ms::Number=2,ma::Number=0.5,
                      xlim=:auto,ylim=:auto,
                      title::AbstractString="",
                      legend=:topleft,
                      cpalette=:viridis,
                      titlefontsize::Number=10)
    p = Plots.plot(xlims=xlim,ylims=ylim,legend=legend)
    channels = names(y)
    cols = Plots.palette(cpalette,length(channels))
    good = .!outlier
    has_outlier = any(outlier)
    for i in eachindex(channels)
        # Draw labeled non-outliers with circles so the legend always uses circles.
        Plots.scatter!(p,x[good],y[good,channels[i]];
                       ms=ms,ma=ma,marker=:circle,
                       label=String(channels[i]),
                       markercolor=cols[i])
        # Draw outliers as crosses without legend labels.
        if has_outlier
            Plots.scatter!(p,x[outlier],y[outlier,channels[i]];
                           ms=ms,ma=ma,marker=:xcross,
                           label="",
                           markercolor=cols[i])
        end
    end
    Plots.xlabel!(xlab)
    Plots.ylabel!(ylab)
    Plots.title!(title;titlefontsize=titlefontsize)
    return p
end

# Measured atomic abundances (a.Phat, a.Dhat, a.dhat) of the P, D and d
# ions against time, with model predictions (P, D, d) as lines. Used by
# internoplot_residuals, plot_averat_residuals and
# plot_concentration_residuals. Same look and options as KJ.plot.
function plot_atomic_fit(samp::Sample,
                         method::Gmethod,
                         a::NamedTuple,
                         P::AbstractVector,
                         D::AbstractVector,
                         d::AbstractVector;
                         plot_options...)
    ions = [method.P.ion,method.D.ion,method.d.ion]
    meas = DataFrame([a.Phat a.Dhat a.dhat],ions)
    pred = DataFrame([P D d],ions)
    return plot_atomic_fit(samp,meas,pred;plot_options...)
end
# Measured (meas) and predicted (pred) time series of the signal
# window of samp, plotted as points and lines, respectively
function plot_atomic_fit(samp::Sample,
                         meas::AbstractDataFrame,
                         pred::AbstractDataFrame;
                         num::AbstractString="",
                         den::AbstractString="",
                         transformation::AbstractString="",
                         offset::Union{Nothing,Number}=nothing,
                         ms::Number=2,ma::Number=0.5,
                         xlim=:auto,ylim=:auto,
                         linecolor::Symbol=:black,
                         linestyle::Symbol=:solid,
                         title::AbstractString=samp.sname,
                         legend=:topleft,
                         cpalette=:viridis,
                         titlefontsize::Number=10,
                         return_offset::Bool=false)
    if isnothing(offset)
        offset = max(get_offset(meas;transformation=transformation,num=num,den=den),
                     get_offset(pred;transformation=transformation,num=num,den=den))
    end
    y = transformeer(meas,transformation;num=num,den=den,offset=offset)
    yfit = transformeer(pred,transformation;num=num,den=den,offset=offset)
    dat = swinData(samp)
    x = dat[:,1]
    if ylim == :auto
        ylim = get_ylim(y)
    end
    p = plot_signals(x,y;
                     xlab=names(dat)[1],
                     ylab=transformation_label(transformation,offset;
                                               num=num,den=den),
                     ms=ms,ma=ma,xlim=xlim,ylim=ylim,
                     title=title,legend=legend,cpalette=cpalette,
                     titlefontsize=titlefontsize)
    plot_lines!(p,x,yfit;linecolor=linecolor,linestyle=linestyle)
    return return_offset ? (p, offset) : p
end

# Add the columns of y to p as unlabelled lines
function plot_lines!(p,
                     x::AbstractVector,
                     y::AbstractDataFrame;
                     linecolor::Symbol=:black,
                     linestyle=:solid)
    for yi in eachcol(y)
        Plots.plot!(p,x,yi;linecolor=linecolor,linestyle=linestyle,label="")
    end
    return p
end

# y-axis label for (transformed) signals or ratios
function transformation_label(transformation::AbstractString,
                              offset::Number;
                              num::AbstractString="",
                              den::AbstractString="")
    ratsig = (num=="" && den=="") ? "signal" : "ratio"
    if transformation == ""
        return ratsig
    elseif offset > 0.0
        return transformation * "(" * ratsig * "+offset)"
    else
        return transformation * "(" * ratsig * ")"
    end
end

function get_ylim(dat::AbstractDataFrame,
                  window::AbstractVector;
                  padding::Number=0.1)
    selection, x, y = windows2selection(window)
    return get_ylim(dat[selection,:];padding=padding)
end
function get_ylim(dat::AbstractDataFrame;
                  padding::Number=0.1)
    miny, maxy = extrema(Matrix(dat))
    buffer = (maxy-miny)*padding
    return (miny-buffer,maxy+buffer)
end

"""
    prep_plot(samp::Sample, channels; offset=0.0, num="", den="", transformation="")

Prepare data for plotting by extracting signals and applying transformations.

# Arguments
- `samp`: Sample to extract data from
- `channels`: Channels to include
- `offset`: Offset to add before transformation
- `num`, `den`: For ratio plots
- `transformation`: Transformation to apply

# Returns
- Tuple of (x, y, xlab, ylab) where x is time, y is DataFrame of processed signals
"""
function prep_plot(samp::Sample,
                   channels::AbstractVector;
                   offset::Number=0.0,
                   num::AbstractString="",
                   den::AbstractString="",
                   transformation::AbstractString="")
    xlab = names(samp.dat)[1]
    x = samp.dat[:,xlab]
    meas = samp.dat[:,channels]
    y = transformeer(meas,transformation;
                     num=num,den=den,offset=offset)
    ylab = transformation_label(transformation,offset;num=num,den=den)
    return x, y, xlab, ylab
end
export prep_plot

"""
    plotFitted!(p, samp::Sample, method::KJmethod, fit::KJfit; channels=..., num="", den="", transformation="", offset=0.0, linecolor=:black, linestyle=:solid)

Overlay fitted signal predictions on an existing plot.

# Arguments
- `p`: Existing plot to overlay on
- `samp`: Sample being plotted
- `method`: Method definition
- `fit`: Fit object with correction parameters
- Additional arguments control what is plotted and how it appears
"""
function plotFitted!(p,
                     samp::Sample,
                     method::KJmethod,
                     fit::KJfit;
                     channels::AbstractVector=getChannels(method),
                     num::AbstractString="",
                     den::AbstractString="",
                     transformation::AbstractString="",
                     offset::Number=0.0,
                     linecolor::Symbol=:black,
                     linestyle=:solid)
    pred = predict(samp,method,fit;generic_names=false)
    fitted_channels = intersect(channels,names(pred))
    if length(fitted_channels) > 0
        plotFitted!(p,samp,pred[:,fitted_channels];
                    num=num,den=den,
                    transformation=transformation,
                    offset=offset,linecolor=linecolor,
                    linestyle=linestyle)
    end
end
function plotFitted!(p,
                     samp::Sample,
                     pred::AbstractDataFrame;
                     blank::Bool=false,
                     num::AbstractString="",
                     den::AbstractString="",
                     transformation::AbstractString="",
                     offset::Number=0.0,
                     linecolor::Symbol=:black,
                     linestyle=:solid)
    dat = ifelse(blank,bwinData(samp),swinData(samp))
    good = .!dat.outlier
    x = dat[good,1]
    y = transformeer(pred[good,:],transformation;
                     num=num,den=den,offset=offset)
    plot_lines!(p,x,y;linecolor=linecolor,linestyle=linestyle)
end
export plotFitted!

"""
    plotFittedBlank!(p, samp::Sample, method::KJmethod, fit::KJfit; channels=..., num="", den="", transformation="", offset=0.0, linecolor=:black, linestyle=:solid)

Overlay fitted blank predictions on an existing plot.

# Arguments
- `p`: Existing plot to overlay on
- `samp`: Sample being plotted
- `method`: Method definition
- `fit`: Fit object with blank parameters
- Additional arguments control what is plotted and how it appears
"""
function plotFittedBlank!(p,
                          samp::Sample,
                          method::KJmethod,
                          fit::KJfit;
                          channels::AbstractVector=getChannels(method),
                          num::AbstractString="",
                          den::AbstractString="",
                          transformation::AbstractString="",
                          offset::Number=0.0,
                          linecolor::Symbol=:black,
                          linestyle::Symbol=:solid)
    pred = predict(samp,fit.blank)
    plotFitted!(p,samp,pred[:,channels];
                blank=true,num=num,den=den,
                transformation=transformation,offset=offset,
                linecolor=linecolor,linestyle=linestyle)
end
export plotFittedBlank!

"""
    plotMap(df::AbstractDataFrame, column::AbstractString; seriestype=:heatmap, clims=(), dx=nothing, dy=nothing, max_grid=1000, markersize=2, markershape=:square, colorbar_scale=:log10, aspect_ratio=:equal, color=:viridis, ignore_negative=false)

Create a spatial map visualization of a data column.

Requires that the DataFrame contains x and y coordinate columns.

# Arguments
- `df`: DataFrame containing data with x, y coordinates
- `column`: Column name to visualize
- `seriestype`: `:heatmap` (default) or `:scatter`. A heatmap bins the x,y
  coordinates onto a regular grid and colours each grid cell by the mean value
  of the measurements that fall inside it (cells without measurements are left
  blank). A scatter plot draws each measurement as a coloured marker.
- `clims`: Color scale limits (optional)
- `dx`, `dy`: Width and height of the heatmap's grid cells. By default, these
  are the median non-zero distances between consecutive measurements along the
  x and y axes. For line scans, this gives the step size along the scan lines
  in one direction and the line spacing in the other. Ignored for scatter plots.
- `max_grid`: Maximum number of heatmap cells along each axis when `dx` or `dy`
  is not given (default: 1000); the default cell size is increased if needed.
  Ignored for scatter plots.
- `markersize`: Size of map points (default: 2). Ignored for heatmaps.
- `markershape`: Shape of markers (default: :square). Ignored for heatmaps.
- `colorbar_scale`: Scale for colorbar, typically :log10 or :identity
  (default: :log10). In a heatmap with :log10, non-positive values are left
  blank.
- `aspect_ratio`: Plot aspect ratio (default: :equal)
- `color`: Color palette (default: :viridis)
- `ignore_negative`: Exclude negative values from plot (default: false)

# Returns
- Plots.jl plot object, or nothing if x,y coordinates are missing
"""
function plotMap(df::AbstractDataFrame,
                 column::AbstractString;
                 seriestype::Symbol=:heatmap,
                 clims::Tuple=(),
                 dx::Union{Nothing,Real}=nothing,
                 dy::Union{Nothing,Real}=nothing,
                 max_grid::Integer=1000,
                 markersize::Number=2,
                 markershape::Symbol=:square,
                 colorbar_scale::Symbol=:log10,
                 aspect_ratio::Symbol=:equal,
                 color::Symbol=:viridis,
                 ignore_negative::Bool=false)
    if !(seriestype in (:heatmap,:scatter))
        throw(ArgumentError("seriestype must be :heatmap or :scatter"))
    end
    xyz = map_xyz(df,column;ignore_negative=ignore_negative)
    if isnothing(xyz) return nothing end
    x, y, z = xyz
    if seriestype == :heatmap
        return plotHeatmap(x,y,z,column;
                           dx=dx,dy=dy,max_grid=max_grid,clims=clims,
                           colorbar_scale=colorbar_scale,
                           aspect_ratio=aspect_ratio,color=color)
    else
        return plotScatterMap(x,y,z,column;
                              clims=clims,markersize=markersize,
                              markershape=markershape,
                              colorbar_scale=colorbar_scale,
                              aspect_ratio=aspect_ratio,color=color)
    end
end
export plotMap

# Map with one coloured marker per measurement
function plotScatterMap(x::AbstractVector,
                        y::AbstractVector,
                        z::AbstractVector,
                        column::AbstractString;
                        clims::Tuple=(),
                        markersize::Number=2,
                        markershape::Symbol=:square,
                        colorbar_scale::Symbol=:log10,
                        aspect_ratio::Symbol=:equal,
                        color::Symbol=:viridis)
    if length(clims) == 0
        clims = (minimum(z),maximum(z))
    end
    return Plots.scatter(x,y;
                         marker_z=z,
                         color=color,
                         aspect_ratio=aspect_ratio,
                         legend=false, 
                         colorbar=true,
                         colorbar_scale=colorbar_scale,
                         clims=clims,
                         markersize=markersize,
                         markershape=markershape,
                         markerstrokewidth=0,
                         colorbar_title=column)
end

# Map as a heatmap: the measurements are binned onto a regular grid of
# dx × dy cells, and each cell is coloured by the mean value of the
# measurements that fall inside it. Empty cells are NaN and left blank.
function plotHeatmap(x::AbstractVector,
                     y::AbstractVector,
                     z::AbstractVector,
                     column::AbstractString;
                     dx::Union{Nothing,Real}=nothing,
                     dy::Union{Nothing,Real}=nothing,
                     max_grid::Integer=1000,
                     clims::Tuple=(),
                     colorbar_scale::Symbol=:log10,
                     aspect_ratio::Symbol=:equal,
                     color::Symbol=:viridis)
    if colorbar_scale == :log10
        keep = z .> 0
        x, y, z = x[keep], y[keep], z[keep]
    end
    if isempty(z)
        @warn "There are no values to plot."
        return nothing
    end
    dx = isnothing(dx) ? map_cellsize(x; max_grid=max_grid) : dx
    dy = isnothing(dy) ? map_cellsize(y; max_grid=max_grid) : dy
    xmin, ymin = minimum(x), minimum(y)
    i = round.(Int, (x .- xmin) ./ dx) .+ 1
    j = round.(Int, (y .- ymin) ./ dy) .+ 1
    nx, ny = maximum(i), maximum(j)
    total = zeros(ny,nx)
    npoints = zeros(Int,ny,nx)
    for k in eachindex(z)
        total[j[k],i[k]] += z[k]
        npoints[j[k],i[k]] += 1
    end
    Z = ifelse.(npoints .> 0, total ./ max.(npoints,1), NaN)
    if length(clims) == 0
        clims = extrema(filter(isfinite,Z))
    elseif colorbar_scale == :log10 && clims[1] <= 0
        # a log scale cannot start at zero or below
        clims = (minimum(filter(isfinite,Z)), clims[2])
    end
    return Plots.heatmap(xmin .+ dx .* (0:nx-1),
                         ymin .+ dy .* (0:ny-1),
                         Z;
                         color=color,
                         aspect_ratio=aspect_ratio,
                         legend=false,
                         colorbar=true,
                         colorbar_scale=colorbar_scale,
                         clims=clims,
                         colorbar_title=column)
end

# x and y coordinates and values of a data column, for the map plots.
# Returns nothing (with a warning) if there are no x,y coordinates.
function map_xyz(df::AbstractDataFrame,
                 column::AbstractString;
                 ignore_negative::Bool=false)
    has_x = "x" in names(df) && !any(isnothing.(df[:,"x"]))
    has_y = "y" in names(df) && !any(isnothing.(df[:,"y"]))
    if !(has_x && has_y)
        @warn "This dataset does not contain x and y coordinates."
        return nothing
    end
    selection = ignore_negative ? df[:,column] .> 0 : trues(size(df,1))
    return df.x[selection], df.y[selection], df[selection,column]
end

# Default grid cell size along one axis: the median non-zero distance
# between consecutive measurements, increased if necessary so that the
# grid has at most max_grid cells along that axis. The number of cells is
# round(range/d) + 1, which is at most max_grid if d >= range/(max_grid-1).
function map_cellsize(v::AbstractVector;
                      max_grid::Integer=1000)
    steps = filter(>(0), abs.(diff(v)))
    d = isempty(steps) ? 1.0 : Statistics.median(steps)
    range = maximum(v) - minimum(v)
    return range > 0 ? max(d, range/(max_grid-1)) : d
end
