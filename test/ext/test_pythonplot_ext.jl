# Draw off screen, so that `show` neither opens a window nor waits for one to close.
ENV["MPLBACKEND"] = "Agg"

using Test: @test, @testset
using PythonCall: pyconvert
using PythonPlot: pyplot

@testset "PythonPlot extension" begin
    plotting = Base.get_extension(QuantumSatelliteTools, :QuantumSatelliteToolsPythonPlotExt)
    @test !isnothing(plotting)

    pyplot.figure()
    plotting.plot_gses([(0.0, 0.0), (0.5, 1.0)])
    # The land-sea mask and the stations each add one collection to the axes.
    @test length(pyplot.gca().collections) == 2

    # Marker sizes are normalized per group, so weights must vary within each group.
    population_centers = [((0.1, 0.2), 1.0), ((0.4, -1.0), 3.0)]
    selected_importances = Dict((0.1, 0.2) => 2.0, (0.4, -1.0) => 5.0)
    plotting.plot_gs_selections(500, population_centers, selected_importances)
    title = pyconvert(String, pyplot.gca().get_title())
    @test title == "Ground Stations Selected from 500 km Grid"

    pyplot.close("all")
end
