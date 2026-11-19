"""
    AbstractChannel

Abstract supertype for communication-channel models stored in [`Link`](@ref).
"""
abstract type AbstractChannel end

"""
    Conditions

Atmospheric-condition enum carried by a free-space channel.

# Variants

- `clear = 0`: Clear sky.
- `fog = 1`: Fog.
- `rain = 2`: Rain.
- `snow = 3`: Snow.

Storing a condition does not by itself apply a weather-dependent loss model.
"""
@enum Conditions begin
    clear
    fog
    rain
    snow
end

"""
    LightCondition

Lighting-condition enum describing direct solar illumination.

# Variants

- `umbra = 0`: Full shadow.
- `penumbra = 1`: Partial shadow.
- `sunlight = 2`: Full illumination.

The ordering lets a channel use the darker of its endpoint conditions.
"""
@enum LightCondition begin
    umbra
    penumbra
    sunlight
end
