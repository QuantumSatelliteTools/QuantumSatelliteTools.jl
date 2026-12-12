"""
    SatelliteCatalog

CelesTrak queries, cache freshness, local snapshot selection, and TLE export.
Use this module for orbital-data I/O; use Satellites for active-payload
filtering and synthetic constellation generation.
"""
module SatelliteCatalog

export CelesTrakCache, refresh_satcat, get_satellite_TLEs, save_TLEs

using Downloads: RequestError, request
using SHA: sha256

using CSV: File
using JSON: JSON
using SatelliteToolboxTle: TLE, read_tles, tle_epoch, write_tle

include("CelesTrakCache.jl")

"""
    _parse_tle_snapshot(text)

Parse a complete two- or three-line TLE snapshot, ignoring blank/comment lines.
Return `Vector{TLE}`; empty input is allowed. Throw `ArgumentError` for malformed
records, mismatched numeric IDs, or invalid checksums rather than skipping records.
"""
function _parse_tle_snapshot(text)
    lines = [
        strip(line) for
        line in split(text, '\n') if !isempty(strip(line)) && !startswith(strip(line), "#")
    ]
    records = 0
    index = 1
    while index <= length(lines)
        if !startswith(lines[index], "1 ")
            if startswith(lines[index], "2 ")
                throw(ArgumentError("TLE line 2 has no preceding line 1"))
            end
            index += 1
        end
        if index + 1 > length(lines)
            throw(ArgumentError("incomplete TLE record"))
        end
        line1, line2 = lines[index], lines[index + 1]
        if !startswith(line1, "1 ") ||
            !startswith(line2, "2 ") ||
            length(line1) != 69 ||
            length(line2) != 69 ||
            !isascii(line1) ||
            !isascii(line2)
            throw(ArgumentError("expected a pair of 69-character TLE lines"))
        end
        id1 = tryparse(Int, line1[3:7])
        id2 = tryparse(Int, line2[3:7])
        if isnothing(id1) || id1 != id2
            throw(ArgumentError("TLE lines must contain matching numeric catalog IDs"))
        end
        records += 1
        index += 2
    end
    # The dependency can skip invalid records; require a complete snapshot.
    tles = read_tles(text)
    if length(tles) != records
        throw(ArgumentError("TLE snapshot contains invalid records or checksums"))
    end
    return tles
end

"""
    _parse_celestrak_tles(response)

Parse a CelesTrak TLE response. Return an empty `Vector{TLE}` only for the explicit
no-data response; rejected queries, empty responses, and invalid records raise
`ArgumentError`.
"""
function _parse_celestrak_tles(response)
    if strip(response) == NO_GP_DATA_RESPONSE
        return TLE[]
    end
    if occursin("Invalid query", response)
        throw(ArgumentError("CelesTrak rejected the query"))
    end
    tles = _parse_tle_snapshot(response)
    if isempty(tles)
        throw(ArgumentError("CelesTrak returned no valid TLE records"))
    end
    return tles
end

"""
    refresh_satcat(; cache=CelesTrakCache())

Return the cached SATCAT path, downloading it when absent or its directory
revision changes. Directory checks occur at most hourly. Failed checks/downloads
are not retried or attempted again within their interval; meanwhile, warn and
return the previous SATCAT, or throw when none exists.
Transport and time are configured on `cache`.
"""
function refresh_satcat(; cache=CelesTrakCache())
    function validate_columns(text)
        rows = File(IOBuffer(text))
        required = (:NORAD_CAT_ID, :OBJECT_NAME, :OPS_STATUS_CODE, :OBJECT_TYPE)

        if !all(name -> name in propertynames(rows), required)
            throw(ArgumentError("SATCAT response is missing required columns"))
        end
    end

    path, _ = _refresh_cached_file(
        cache,
        "satcat",
        "satcat",
        "https://celestrak.org/pub/satcat.csv";
        validate=validate_columns,
    )
    return path
end

# Return the cache key and query parameter for a validated selector.
function _satellite_query(group::AbstractString)
    # `\z` matches only at the end of the string; `$` would also accept a final newline.
    if !occursin(r"\A[A-Za-z0-9_-]+\z", group)
        throw(ArgumentError("group must be a CelesTrak group identifier"))
    end
    return lowercase(group), "GROUP=$group"
end

function _satellite_query(catalog_number::Integer)
    if catalog_number isa Bool || !(1 <= catalog_number <= 99999)
        throw(ArgumentError("catalog_number must be an integer in 1:99999 for TLE queries"))
    end
    return "catnr.$catalog_number", "CATNR=$catalog_number"
end

"""
    get_satellite_TLEs(cache::CelesTrakCache, selector::Union{Integer,AbstractString})

Return `Vector{TLE}` in response order for a group string or NORAD ID in `1:99999`,
empty when no GP data exists. Do not filter SATCAT status.

Reuse cached responses; directory checks are shared hourly and downloads occur
at most every two hours per query. Failures are not retried. When a refresh fails
or is not yet permitted again, warn and return the previous snapshot, which may be
out of date; throw only when none exists. TLEs do not support six-digit IDs.
"""
function get_satellite_TLEs(cache::CelesTrakCache, selector::Union{Integer,AbstractString})
    key, query = _satellite_query(selector)

    function validate_response(response)
        tles = _parse_celestrak_tles(response)
        response_mismatch =
            selector isa Integer && (
                length(tles) > 1 ||
                (!isempty(tles) && only(tles).satellite_number != selector)
            )
        if response_mismatch
            throw(
                ArgumentError(
                    "CelesTrak response does not match the requested catalog number"
                ),
            )
        end
        return tles
    end

    path, tles = _refresh_cached_file(
        cache,
        "gp",
        key,
        "https://celestrak.org/NORAD/elements/gp.php?$query&FORMAT=TLE";
        validate=validate_response,
    )
    if isnothing(tles)
        return validate_response(read(path, String))
    end
    return tles
end

"""
    get_satellite_TLEs(path::AbstractString)
    get_satellite_TLEs(io::IO)

Return `Vector{TLE}` from a complete two-/three-line snapshot, preserving order.
Allow blank/comment lines; empty input returns `TLE[]`. Throw `ArgumentError`
for malformed records or checksums instead of returning partial results.

Path loading verifies `path * ".json"` when present; missing/mismatched SHA-256
raises `ArgumentError`. IO loading checks records only and consumes without closing.
No network/cache operations occur; I/O errors propagate.
"""
function get_satellite_TLEs(path::AbstractString)
    text = read(path, String)
    if isfile(path * ".json")
        metadata = JSON.parsefile(path * ".json")
        if get(metadata, "sha256", nothing) != _sha256_hex(text)
            throw(ArgumentError("snapshot SHA-256 does not match its provenance sidecar"))
        end
    end
    return _parse_tle_snapshot(text)
end

function get_satellite_TLEs(io::IO)
    return _parse_tle_snapshot(read(io, String))
end

"""
    save_TLEs(cache::CelesTrakCache, file_path::AbstractString,
              selector::Union{Integer,AbstractString})

Export the exact cached group/ID snapshot as three-line TLE records and return
`file_path`. ID queries do not search cached groups. Missing snapshots raise
`ArgumentError`; cached no-data responses write an empty file.

No requests, freshness checks, or status filtering occur. The destination directory
must exist. Validate before replacement; previous successful snapshots remain
exportable after refresh failures.

Write provenance to `file_path * ".json"`: source, retrieval Unix time [s],
element epochs as Julian dates [days], and source/output SHA-256. Unavailable retrieval fields are
`null`. Output and sidecar are replaced individually, not as one transaction.
"""
function save_TLEs(
    cache::CelesTrakCache,
    file_path::AbstractString,
    selector::Union{Integer,AbstractString},
)
    key, _ = _satellite_query(selector)
    path = joinpath(cache.path, "gp-$key.data")
    if !isfile(path)
        throw(ArgumentError("no cached TLE snapshot exists for $selector"))
    end
    raw_text = read(path, String)
    provenance = _cache_metadata(path * ".json")
    source_hash = _sha256_hex(raw_text)
    if haskey(provenance, "sha256") && provenance["sha256"] != source_hash
        throw(ArgumentError("cached response SHA-256 does not match its provenance"))
    end
    tles = _parse_celestrak_tles(raw_text)
    # `write_tle` ends each record with a newline, so records need no separator.
    text = join(write_tle(String, tle) for tle in tles)
    # Without `Any`, a snapshot with no provenance yields a `Dict{String,Nothing}`
    # that cannot hold the hashes and epochs assigned below.
    provenance = Dict{String,Any}(
        name => get(provenance, name, nothing) for name in
        ("source_url", "retrieved_at_unix_s", "format", "sha256", "element_epochs_jd")
    )
    # Serialization may change text, so retain both source and exported hashes.
    provenance["source_sha256"] = source_hash
    provenance["sha256"] = _sha256_hex(text)
    provenance["format"] = "TLE"
    provenance["element_epochs_jd"] = [tle_epoch(tle) for tle in tles]
    _replace_cache_file(file_path, text)
    _replace_cache_file(file_path * ".json", JSON.json(provenance))
    return file_path
end

end
