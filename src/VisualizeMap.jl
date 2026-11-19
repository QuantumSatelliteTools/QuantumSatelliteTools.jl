"""
    VisualizeMap

Public map-plotting entry points. Load PyPlot to activate their implementations
from the optional extension; selection maps additionally require Python Cartopy.
"""
module VisualizeMap

export plot_gses, plot_gs_selections

"""
    plot_gses(gses::Vector)

Draw ground stations over a coarse land-sea mask on the current Matplotlib axes.
Station components are `(latitude, longitude[, height])` with angles [rad]; height
is ignored. Axes use longitude and latitude [deg]. Return `nothing`; this function
does not call `show`.

# Backend

Install and load `PyPlot` with `using PyPlot` to activate the plotting extension.
The coarse mask is loaded and cached on first use.

# Throws

- `ArgumentError` if the optional plotting backend has not been loaded.

See also [`plot_gs_selections`](@ref).
"""
function plot_gses(args...; kwargs...)
    return throw(
        ArgumentError(
            "Load the optional plotting backend with `using PyPlot` before calling plot_gses.",
        ),
    )
end

"""
    plot_gs_selections(spacing::Integer, pop_ctr_gses::Vector,
                       selected_gs_importances::Dict)

Display population centers and selected stations on a Cartopy Plate Carrée map.
Create a figure, add geographic features, call Matplotlib's `show`, and return
`nothing`. Marker areas are normalized independently within each group.

# Arguments

- `spacing`: Grid spacing [km], used in the plot title.
- `pop_ctr_gses`: Entries `(coordinates, weight)`, with station latitude and
  longitude [rad] in `coordinates`.
- `selected_gs_importances`: Map from station coordinate tuples [rad] to weights.
  Both groups must be nonempty; nonconstant weights are needed for finite marker areas.

# Backend

Install and load `PyPlot` with `using PyPlot`. Its Python environment must also
provide `cartopy`; geographic features may require data downloads on first use.

# Throws

- `ArgumentError` if the optional plotting backend has not been loaded.

See also [`plot_gses`](@ref).
"""
function plot_gs_selections(args...; kwargs...)
    return throw(
        ArgumentError(
            "Load the optional plotting backend with `using PyPlot` before calling plot_gs_selections.",
        ),
    )
end

end
