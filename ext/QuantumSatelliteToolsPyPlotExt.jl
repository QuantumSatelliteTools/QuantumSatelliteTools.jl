"""
    QuantumSatelliteToolsPyPlotExt

Optional PyPlot implementation of `VisualizeMap` entry points, activated when
PyPlot and PyCall are loaded. Public plotting documentation lives in `VisualizeMap`.
"""
module QuantumSatelliteToolsPyPlotExt

using QuantumSatelliteTools.GeographicData: LandSeaMask, land_sea_mask
import QuantumSatelliteTools.VisualizeMap: plot_gses, plot_gs_selections
using PyCall: pyimport
using PyPlot: gca, pcolormesh, plt, scatter

const PLOT_LAND_SEA_MASK = LandSeaMask('c', 5)

function plot_gses(gses::Vector)
    latitudes_deg = [gs[1] / π * 180 for gs in gses]
    longitudes_deg = [gs[2] / π * 180 for gs in gses]
    mask = land_sea_mask(PLOT_LAND_SEA_MASK)
    pcolormesh(mask[1], mask[2], mask[3]')
    scatter(longitudes_deg, latitudes_deg; marker="v", color="pink")
    return gca().set_aspect(1)
end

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

    latitudes_deg = [gs[1][1] / π * 180 for gs in pop_ctr_gses]
    longitudes_deg = [gs[1][2] / π * 180 for gs in pop_ctr_gses]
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

    selected_latitudes_deg = [gs[1] / π * 180 for gs in keys(selected_gs_importances)]
    selected_longitudes_deg = [gs[2] / π * 180 for gs in keys(selected_gs_importances)]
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

    plt.title("Ground Stations Selected from $(spacing) km Grid")
    return plt.show()
end

end
