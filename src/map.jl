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