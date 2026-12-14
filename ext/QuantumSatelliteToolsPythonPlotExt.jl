"""
    QuantumSatelliteToolsPythonPlotExt

Optional map-plotting utilities, activated when PythonPlot and PythonCall are loaded.
Access this module through `Base.get_extension(QuantumSatelliteTools,
:QuantumSatelliteToolsPythonPlotExt)`. CondaPkg installs Matplotlib and the Cartopy
package that selection maps use.
"""
module QuantumSatelliteToolsPythonPlotExt

export plot_gses, plot_gs_selections

using QuantumSatelliteTools.AstronomyGeometry: GS
using QuantumSatelliteTools.GeographicData: LandSeaMask, land_sea_mask
using PythonCall: pyimport
using PythonPlot: gca, pcolormesh, pyplot, scatter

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
    # PythonCall shares Julia arrays with NumPy instead of copying them, so pass a
    # plain matrix rather than a lazy adjoint.
    pcolormesh(mask[1], mask[2], permutedims(mask[3]))
    scatter(longitudes_deg, latitudes_deg; marker="v", color="pink")
    return gca().set_aspect(1)
end

"""
    plot_gs_selections(spacing::Integer, pop_ctr_gses::Vector,
                       selected_gs_importances::Dict)

Display a Cartopy Plate Carrée map and return Matplotlib's `show` result.
`spacing` [km] appears in the title. `pop_ctr_gses` contains `(station, weight)`;
`selected_gs_importances` maps stations to weights. Stations are `GS` values or
tuples/static vectors, with latitude/longitude [rad].

Both groups must be nonempty with nonconstant weights; normalize marker areas
independently. Cartopy comes from the package's `CondaPkg.toml`; map features may
download on first use.

See also [`plot_gses`](@ref).
"""
function plot_gs_selections(
    spacing::Integer, pop_ctr_gses::Vector, selected_gs_importances::Dict
)
    cartopy_crs = pyimport("cartopy.crs")
    cartopy_features = pyimport("cartopy.feature")

    figure = pyplot.figure(; figsize=(10, 5))
    axes = figure.add_subplot(1, 1, 1; projection=cartopy_crs.PlateCarree())

    axes.coastlines(; linewidth=0.5)
    axes.add_feature(cartopy_features.BORDERS; linewidth=0.5)
    axes.stock_img()

    latitudes_deg = [GS(gs[1]).latitude_rad / π * 180 for gs in pop_ctr_gses]
    longitudes_deg = [GS(gs[1]).longitude_rad / π * 180 for gs in pop_ctr_gses]
    weights = [gs[2] for gs in pop_ctr_gses]

    max_weight = maximum(weights)
    min_weight = minimum(weights)
    marker_sizes = [
        (weight - min_weight) / (max_weight - min_weight) * 100 for weight in weights
    ]

    axes.scatter(
        longitudes_deg,
        latitudes_deg;
        marker="v",
        color="blue",
        alpha=0.5,
        s=marker_sizes,
        transform=cartopy_crs.PlateCarree(),
        label="Population Centers",
        zorder=5,
    )

    selected_gses = [GS(gs) for gs in keys(selected_gs_importances)]
    selected_latitudes_deg = [gs.latitude_rad / π * 180 for gs in selected_gses]
    selected_longitudes_deg = [gs.longitude_rad / π * 180 for gs in selected_gses]
    selected_importances = collect(values(selected_gs_importances))

    max_importance = maximum(selected_importances)
    min_importance = minimum(selected_importances)
    selected_marker_sizes = [
        (importance - min_importance) / (max_importance - min_importance) * 100 for
        importance in selected_importances
    ]

    axes.scatter(
        selected_longitudes_deg,
        selected_latitudes_deg;
        marker="o",
        color="red",
        alpha=0.5,
        s=selected_marker_sizes,
        transform=cartopy_crs.PlateCarree(),
        label="Selected Ground Stations",
        zorder=5,
    )

    pyplot.title("Ground Stations Selected from $(spacing) km Grid")
    return pyplot.show()
end

end
