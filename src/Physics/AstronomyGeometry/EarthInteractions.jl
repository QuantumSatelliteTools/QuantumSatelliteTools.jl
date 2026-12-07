"""
    ellipsoid_line_intersection(major::Real, minor::Real,
                                point1::Point3D, point2::Point3D; only_between=false)

Return zero, one, or two intersection tuples [m], ordered along the line from
`point1` toward `point2`. Points use a common Cartesian frame with polar axis `z`;
`major`/`minor` are positive equatorial/polar semiaxes [m].

`only_between=true` keeps segment intersections, excluding endpoints via `isapprox`.
Otherwise consider the infinite line. Roots equal under `isapprox` yield one point;
no clearance margin is applied, and near-tangency results depend on rounding.

Throw `ArgumentError` for nonpositive/nonfinite axes, nonfinite coordinates, or
coincident endpoints, including equal components in different container forms.
"""
function ellipsoid_line_intersection(
    major::Real, minor::Real, point1::Point3D, point2::Point3D; only_between::Bool=false
)
    for (name, value) in (("major", major), ("minor", minor))
        if !isfinite(value) || value <= 0
            throw(ArgumentError("$name must be positive and finite, got $value"))
        end
    end

    validate_coordinates(point1)
    validate_coordinates(point2)
    if Tuple(point1) == Tuple(point2)
        throw(ArgumentError("Distinct endpoints are required to define a line."))
    end

    x₁, y₁, z₁ = point1
    x₂, y₂, z₂ = point2

    # Substitute p(t) = point1 + t(point2 - point1) into the ellipsoid equation.
    c = (x₁ / major)^2 + (y₁ / major)^2 + (z₁ / minor)^2 - 1
    b =
        2 * x₁ * (x₂ - x₁) / major^2 +
        2 * y₁ * (y₂ - y₁) / major^2 +
        2 * z₁ * (z₂ - z₁) / minor^2
    a = ((x₂ - x₁) / major)^2 + ((y₂ - y₁) / major)^2 + ((z₂ - z₁) / minor)^2

    discriminant = b^2 - 4 * a * c

    if discriminant < 0
        return []
    end

    t₁ = (-b - sqrt(discriminant)) / 2a
    t₂ = (-b + sqrt(discriminant)) / 2a

    t_values = isapprox(t₁, t₂) ? [t₁] : sort([t₁, t₂])

    intersections = []
    for t in t_values
        point = (x₁ + t * (x₂ - x₁), y₁ + t * (y₂ - y₁), z₁ + t * (z₂ - z₁))

        on_segment = isapprox(
            norm(point1 .- point) + norm(point .- point2), norm(point1 .- point2)
        )
        at_start = isapprox(norm(point1 .- point), 0)
        at_end = isapprox(norm(point .- point2), 0)
        between = on_segment && !at_start && !at_end

        if !only_between || between
            push!(intersections, point)
        end
    end

    return intersections
end

"""
    _earth_obstructs_segment(point1::Point3D, point2::Point3D)

Return whether the segment between finite Earth-fixed endpoints [m] touches or
intersects the adopted Earth ellipsoid, without a clearance margin or tolerance.
Coincident endpoints are obstructed exactly when on or inside Earth.
Throw `ArgumentError` for nonfinite coordinates.
"""
function _earth_obstructs_segment(point1::Point3D, point2::Point3D)
    validate_coordinates(point1)
    validate_coordinates(point2)

    # Scale the ellipsoid to a unit sphere and find the closest point on the segment.
    axes = (SEMIMAJOR_RADIUS, SEMIMAJOR_RADIUS, SEMIMINOR_RADIUS)
    start = Tuple(point1) ./ axes
    direction = Tuple(point2) ./ axes .- start
    length_squared = sum(abs2, direction)
    fraction = if iszero(length_squared)
        zero(length_squared)
    else
        clamp(-sum(start .* direction) / length_squared, 0, 1)
    end

    return sum(abs2, start .+ fraction .* direction) <= 1
end
