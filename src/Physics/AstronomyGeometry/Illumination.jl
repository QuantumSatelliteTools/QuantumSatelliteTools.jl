"""
    AU_M

Astronomical unit [m].
"""
const AU_M = 1.495978707e11

"""
    LightCondition

Direct solar illumination: `umbra = 0` (full shadow), `penumbra = 1` (partial
shadow), or `sunlight = 2`. Ordering lets channels select the darker endpoint.
"""
@enum LightCondition begin
    umbra
    penumbra
    sunlight
end

"""
    sun_position(time::Real)
    sun_position(time::DateTime)

Estimate the geocentric Sun position as a three-element ECI vector [m] using
analytical approximations to solar longitude, obliquity, and Earth–Sun distance.
`time` is the evaluation epoch as a Julian date [days] or `DateTime`.
Throw `ArgumentError` for a nonfinite epoch.

See also [`light_at_point`](@ref).
"""
function sun_position(time::Real)
    days_since_j2000 = _to_JD(time) - JD_J2000
    # https://astronomy.stackexchange.com/questions/28802/calculating-the-sun-s-position-in-eci

    # Mean longitude and anomaly, ecliptic longitude, and obliquity [rad].
    mean_longitude_rad =
        (280.4606184 + ((36000.77005361 / 36525) * days_since_j2000)) * π / 180
    mean_anomaly_rad = (357.5277233 + ((35999.05034 / 36525) * days_since_j2000)) * π / 180
    ecliptic_longitude_rad =
        mean_longitude_rad +
        (
            (1.914666471 * sin(mean_anomaly_rad)) +
            (0.918994643 * sin(2 * mean_anomaly_rad))
        ) * π / 180
    obliquity_rad = (23.43929 - ((46.8093 / 3600) * (days_since_j2000 / 36525))) * π / 180

    # Rotate the ecliptic direction into the equatorial plane by the obliquity.
    sun_direction = [
        cos(ecliptic_longitude_rad),
        cos(obliquity_rad) * sin(ecliptic_longitude_rad),
        sin(obliquity_rad) * sin(ecliptic_longitude_rad),
    ]

    distance_au =
        1.000140612 - (0.016708617 * cos(mean_anomaly_rad)) -
        (0.000139589 * cos(2 * mean_anomaly_rad))
    distance_m = distance_au * AU_M

    return distance_m .* sun_direction
end

function sun_position(time::DateTime)
    return sun_position(datetime2julian(time))
end

"""
    light_at_point(point_eci::Point3D, time::Union{Real,DateTime})

Return the `LightCondition` at a three-element position tuple/static vector [m]
in the same ECI frame as [`sun_position`](@ref), accounting for Earth's shadow
with `SatelliteAnalysis.lighting_condition`. `time` is a Julian date [days] or
`DateTime`.

Convert position components to `Float64`; throw `ArgumentError` if any converted
component or the evaluation epoch is nonfinite.
"""
function light_at_point(point_eci::Point3D, time::Union{Real,DateTime})
    point_eci = _to_float64(point_eci)
    validate_coordinates(point_eci)

    sun_position_m = sun_position(time)
    light_symbol = lighting_condition(
        [point_eci[1], point_eci[2], point_eci[3]], sun_position_m
    )

    if light_symbol == :sunlight
        return sunlight
    elseif light_symbol == :penumbra
        return penumbra
    elseif light_symbol == :umbra
        return umbra
    end
end
