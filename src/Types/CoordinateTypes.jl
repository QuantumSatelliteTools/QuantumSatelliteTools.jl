using Dates: DateTime
using StaticArrays: SVector

"""
    InputGS

Union of two- and three-element real tuples and static vectors accepted as ground
station input. Geodetic components are `(latitude, longitude[, height])`, with
angles [rad] and ellipsoidal height [m]. Individual functions define the default
height and may also accept other coordinate representations.

See also [`GS`](@ref), [`Point3D`](@ref).
"""
const InputGS = Union{
    Tuple{<:Real,<:Real},Tuple{<:Real,<:Real,<:Real},SVector{2,<:Real},SVector{3,<:Real}
}

"""
    GS

Union of two- and three-element tuples and static vectors with `Float64`
components. Used for stored ground station coordinates `(latitude, longitude[, height])`,
with angles [rad] and ellipsoidal height [m].

See also [`InputGS`](@ref).
"""
const GS = Union{NTuple{2,Float64},NTuple{3,Float64},SVector{2,Float64},SVector{3,Float64}}

"""
    Point3D

Union of three-element real tuples and static vectors. The calling function
defines the coordinate frame and units; the alias itself does not encode them.
"""
const Point3D = Union{Tuple{<:Real,<:Real,<:Real},SVector{3,<:Real}}

"""
    Time

Union of real Julian dates [days] and `DateTime`. Time-dependent geometry
functions require an explicit epoch.
"""
const Time = Union{Real,DateTime}
