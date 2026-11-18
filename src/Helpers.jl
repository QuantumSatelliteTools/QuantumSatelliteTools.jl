"""
    Helpers

Shared numerical conversions and input validation.
"""
module Helpers

export norm
export dB_to_prob, prob_to_dB
export validate_non_negative_finite, validate_coordinates

using ..Constants: SECONDS_PER_DAY
using ..Types: Point3D, InputGS

"""
    norm(point::Point3D)

Return the Euclidean norm of a three-element real tuple or static vector.
The result follows the arithmetic precision of the input.
"""
function norm(point::Point3D)
    return √sum(point .^ 2)
end

"""
    dB_to_prob(loss_dB::Real)

Convert a loss [dB] to the dimensionless loss fraction `1 - 10^(-loss_dB / 10)`.
Zero loss gives zero; positive infinite loss gives one. Inputs are not range-checked.

See also [`prob_to_dB`](@ref).
"""
function dB_to_prob(loss_dB::Real)
    return 1 - 10^(loss_dB / -10)
end

"""
    prob_to_dB(loss_prob::Real)

Convert a dimensionless loss fraction to loss [dB] as `-10log10(1 - loss_prob)`.
The nominal input range is `[0, 1]`; a value of one gives positive infinity.

# Throws

- `DomainError` if the logarithm receives a negative real argument.

See also [`dB_to_prob`](@ref).
"""
function prob_to_dB(loss_prob::Real)
    return -10 * log10(1 - loss_prob)
end

"""
    _to_float64(coords::InputGS)
    _to_float64(lat::Real, lon::Real)
    _to_float64(lat::Real, lon::Real, height::Real)

Convert coordinate components to `Float64`. Container input retains its tuple or
static-vector form; separate components produce a tuple. Units are unchanged,
and finiteness is not checked.
"""
function _to_float64(coords::InputGS)
    return Float64.(coords)
end

function _to_float64(lat::Real, lon::Real)
    return (Float64(lat), Float64(lon))
end

function _to_float64(lat::Real, lon::Real, height::Real)
    return (Float64(lat), Float64(lon), Float64(height))
end

"""
    _JD_to_seconds(jd::Real)

Convert a time interval [days] to seconds using `SECONDS_PER_DAY`.
"""
function _JD_to_seconds(jd::Real)
    return jd * SECONDS_PER_DAY
end

"""
    _seconds_to_JD(seconds::Real)

Convert a time interval [s] to days using `SECONDS_PER_DAY`.
"""
function _seconds_to_JD(seconds::Real)
    return seconds / SECONDS_PER_DAY
end

"""
    validate_non_negative_finite(name::AbstractString, value::Real)

Require `value` to be finite and nonnegative. Return `nothing` on success;
`name` identifies the parameter in error messages.

# Throws

- `ArgumentError` if `value` is negative, infinite, or NaN.
"""
function validate_non_negative_finite(name::AbstractString, value::Real)
    if value < 0 || !isfinite(value)
        throw(ArgumentError("$name must be finite and non-negative, got $value"))
    end
end

"""
    _validate_timeout(timeout::Real)

Require a nonnegative timeout, allowing positive infinity for an unlimited budget.
Return `nothing` on success.

# Throws

- `ArgumentError` if `timeout` is negative or NaN.
"""
function _validate_timeout(timeout::Real)
    if timeout < 0 || isnan(timeout)
        throw(ArgumentError("timeout must be non-negative and not NaN, got $timeout"))
    end
end

"""
    validate_coordinates(lat::Real, lon::Real)
    validate_coordinates(lat::Real, lon::Real, height::Real)
    validate_coordinates(coords::InputGS)

Require every coordinate to be finite and return `nothing` on success.
Accept separate components or a two- or three-element tuple or static vector.
This check is independent of units and does not enforce geographic angle ranges.

# Throws

- `ArgumentError` if any coordinate is infinite or NaN.
"""
function validate_coordinates(lat::Real, lon::Real)
    if !isfinite(lat) || !isfinite(lon)
        throw(ArgumentError("Coordinates must be finite, got ($(lat), $(lon))."))
    end
end

function validate_coordinates(lat::Real, lon::Real, height::Real)
    if !isfinite(lat) || !isfinite(lon) || !isfinite(height)
        throw(ArgumentError("Coordinates must be finite, got ($(lat), $(lon), $(height))."))
    end
end

function validate_coordinates(coords::InputGS)
    return validate_coordinates(coords...)
end

end
