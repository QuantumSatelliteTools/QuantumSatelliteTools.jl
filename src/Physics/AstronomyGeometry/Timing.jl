"""
    Time

Union of real Julian dates [days] and `DateTime`. Time-dependent geometry
functions require an explicit epoch.
"""
const Time = Union{Real,DateTime}

"""
    SECONDS_PER_DAY

Number of seconds in a nominal 24-hour day, used for Julian-date intervals.
"""
const SECONDS_PER_DAY = 60 * 60 * 24

"""
    _to_JD(time::Time)

Return a finite Julian date [days], converting `DateTime` and preserving numeric
input types. Throw `ArgumentError` for a nonfinite epoch; finite zero and negative
dates are accepted.
"""
function _to_JD(time::Time)
    jd = time isa DateTime ? datetime2julian(time) : time
    if !isfinite(jd)
        throw(ArgumentError("time must be a finite Julian date, got $jd"))
    end
    return jd
end

"""
    _propagate_to!(sat::OrbitPropagatorSgp4, time::Real)

Advance `sat` to the absolute Julian date `time` [days], mutating its propagation
state. Return the TEME `OrbitStateVector` with position [m] and velocity [m/s].
"""
function _propagate_to!(sat::OrbitPropagatorSgp4, time::Real)
    elapsed_s = _JD_to_seconds(time - sat.sgp4d.epoch)
    return Propagators.propagate!(sat, elapsed_s, OrbitStateVector)
end

# Convert a day interval to seconds.
function _JD_to_seconds(jd::Real)
    return jd * SECONDS_PER_DAY
end

# Convert a second interval to days.
function _seconds_to_JD(seconds::Real)
    return seconds / SECONDS_PER_DAY
end
