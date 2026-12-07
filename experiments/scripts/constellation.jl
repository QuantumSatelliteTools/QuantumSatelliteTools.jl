using SatelliteToolboxPropagators: Propagators
using QuantumSatelliteTools.Satellites: Propagator, generate_regular_array_TLEs

"""
    build_optimized_constellation(; orbits=10)

Build SGP4 propagators for five fixed inclination families at 1000 km altitude.
Inclinations [deg] are `153.21`, `24.72`, `143.04`, `69.94`, and `149.05`, with
`45`, `37`, `15`, `1`, and `2` satellites per plane, respectively.

`orbits::Integer` is the number of planes per family (default: `10`). Return
`Vector{Propagator}` with `100 * orbits` elements for positive counts, otherwise
an empty vector. Synthetic TLEs use epoch 2025-01-01.

See the [constellation design](https://arxiv.org/abs/2603.02480).
"""
function build_optimized_constellation(; orbits::Integer=10)
    satellite_parameters = zip(
        deg2rad.([153.21, 24.72, 143.04, 69.94, 149.05]), [45, 37, 15, 1, 2]
    )

    propagators = Propagator[]

    for (inclination_rad, sats_per_orbit) in satellite_parameters
        tles = generate_regular_array_TLEs(;
            orbital_planes=orbits,
            sats_per_plane=sats_per_orbit,
            altitude_km=1000,
            inclination_rad,
        )

        append!(propagators, [Propagators.init(Val(:SGP4), tle) for tle in tles])
    end

    return propagators
end
