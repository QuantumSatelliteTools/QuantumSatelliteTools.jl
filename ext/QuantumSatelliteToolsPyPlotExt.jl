"""
    QuantumSatelliteToolsPyPlotExt

Optional map-plotting utilities, activated when PyPlot and PyCall are loaded.
Access this module through `Base.get_extension(QuantumSatelliteTools,
:QuantumSatelliteToolsPyPlotExt)`. Selection maps additionally require Cartopy.
"""
module QuantumSatelliteToolsPyPlotExt

export plot_gses, plot_gs_selections

using QuantumSatelliteTools.AstronomyGeometry: GS
using QuantumSatelliteTools.GeographicData: LandSeaMask, land_sea_mask
using PyCall: pyimport
using PyPlot: gca, pcolormesh, plt, scatter

const PLOT_LAND_SEA_MASK = LandSeaMask('c', 5)

"""
    plot_gses(gses::Vector)

Plot stations, each a `GS` or a `(latitude, longitude[, height])` tuple/static
vector, over a cached coarse land mask on the current Matplotlib axes. Input angles
use [rad]; axes use [deg].
Ignore height and return the aspect-setting result without calling `show`.

See also [`plot_gs_selections`](@ref).
"""
function plot_gses(gses::Vector)
    latitudes_deg = [GS(gs).latitude_rad / π * 180 for gs in gses]
    longitudes_deg = [GS(gs).longitude_rad / π * 180 for gs in gses]
    mask = land_sea_mask(PLOT_LAND_SEA_MASK)
    pcolormesh(mask[1], mask[2], mask[3]')
    scatter(longitudes_deg, latitudes_deg; marker="v", color="pink")
    return gca().set_aspect(1)
end

function selection_marker_sizes(weights::AbstractVector)
    if isempty(weights)
        return Float64[]
    end
    min_weight, max_weight = extrema(weights)
    if min_weight == max_weight
        return fill(50.0, length(weights))
    end
    return [(weight - min_weight) / (max_weight - min_weight) * 100 for weight in weights]
end

"""
    plot_gs_selections(spacing::Integer, pop_ctr_gses::Vector,
                       selected_gs_importances::Dict)

Display a Cartopy Plate Carrée map and return Matplotlib's `show` result.
`spacing` [km] appears in the title. `pop_ctr_gses` contains `(station, weight)`;
`selected_gs_importances` maps stations to weights. Stations are `GS` values or
tuples/static vectors, with latitude/longitude [rad].

Normalize marker areas independently for each group. Use a fixed marker area
when all weights in a group are equal, and omit the auxiliary layer when no
stations are selected. Cartopy must be available in PyCall's Python environment;
map features may download on first use.

See also [`plot_gses`](@ref).
"""
function plot_gs_selections(
    spacing::Integer, pop_ctr_gses::Vector, selected_gs_importances::Dict
)
    cartopy_crs = pyimport("cartopy.crs")
    cartopy_features = pyimport("cartopy.feature")

    figure = plt.figure(; figsize=(10, 5))
    axes = figure.add_subplot(1, 1, 1; projection=cartopy_crs.PlateCarree())

    axes.coastlines(; linewidth=0.5)
    axes.add_feature(cartopy_features.BORDERS; linewidth=0.5)
    axes.stock_img()

    latitudes_deg = [GS(gs[1]).latitude_rad / π * 180 for gs in pop_ctr_gses]
    longitudes_deg = [GS(gs[1]).longitude_rad / π * 180 for gs in pop_ctr_gses]
    weights = [gs[2] for gs in pop_ctr_gses]

    axes.scatter(
        longitudes_deg,
        latitudes_deg;
        marker="v",
        color="blue",
        alpha=0.5,
        s=selection_marker_sizes(weights),
        transform=cartopy_crs.PlateCarree(),
        label="Population Centers",
        zorder=5,
    )

    if !isempty(selected_gs_importances)
        selected_gses = [GS(gs) for gs in keys(selected_gs_importances)]
        selected_latitudes_deg = [gs.latitude_rad / π * 180 for gs in selected_gses]
        selected_longitudes_deg = [gs.longitude_rad / π * 180 for gs in selected_gses]
        selected_importances = collect(values(selected_gs_importances))

        axes.scatter(
            selected_longitudes_deg,
            selected_latitudes_deg;
            marker="o",
            color="red",
            alpha=0.5,
            s=selection_marker_sizes(selected_importances),
            transform=cartopy_crs.PlateCarree(),
            label="Selected Ground Stations",
            zorder=5,
        )
    end

    plt.title("Ground Stations Selected from $(spacing) km Grid")
    return plt.show()
end

end
