"""
    NO_GP_DATA_RESPONSE

Body of CelesTrak's reply to a GP query that matches no object. The service sends
it with HTTP status 404.
"""
const NO_GP_DATA_RESPONSE = "No GP data found"

"""
    CACHE_FILE_MODE

Permission bits for cache and export files: owner read/write, group and others read.
"""
const CACHE_FILE_MODE = 0o644

"""
    CelesTrakCache(path=_default_cache_path(); downloader=_download_response, clock=time)

Configure a SATCAT/TLE disk cache without performing I/O. The readable `path`
defaults to `caches/QuantumSatelliteTools/celestrak` under the first Julia depot.

`downloader(url, io)` writes response text; `clock()` returns Unix time [s].
The default downloader also accepts CelesTrak's HTTP 404 no-data reply.
Queries reuse snapshots between checks. When a refresh fails or is not yet
permitted again, queries warn and return the previous snapshot, and throw only
when none exists. Concurrent writers are unsupported; deleting the cache also
deletes request history.
"""
struct CelesTrakCache{D,C}
    path::String
    downloader::D
    clock::C
end

function _default_cache_path()
    return joinpath(first(DEPOT_PATH), "caches", "QuantumSatelliteTools", "celestrak")
end

function CelesTrakCache(
    path::AbstractString=_default_cache_path(); downloader=_download_response, clock=time
)
    return CelesTrakCache(String(path), downloader, clock)
end

"""
    _replace_cache_file(path, text)

Write through a temporary file in the existing parent directory, then rename
it over `path` with permissions `CACHE_FILE_MODE`. Clean up the temporary file on
failure and propagate I/O errors. This replaces one file, not a data/metadata pair
as a transaction.
"""
function _replace_cache_file(path, text)
    temporary, io = mktemp(dirname(path))
    try
        write(io, text)
        close(io)
        # `mktemp` creates an owner-only file; a shared cache or export must be readable.
        chmod(temporary, CACHE_FILE_MODE)
        # Rename directly to preserve the destination on failure.
        Base.Filesystem.rename(temporary, path)
    finally
        if isopen(io)
            close(io)
        end
        if isfile(temporary)
            rm(temporary)
        end
    end
end

function _cache_metadata(path)
    if isfile(path)
        return Dict{String,Any}(JSON.parsefile(path))
    end
    return Dict{String,Any}()
end

"""
    _download_response(url, io)

Default `CelesTrakCache` downloader: write the response body for `url` to `io`.
Pass through the HTTP 404 reply whose body is `NO_GP_DATA_RESPONSE`, so that an
empty query result can be cached. Throw `RequestError` for transport failures and
for every other status outside 200-299.
"""
function _download_response(url, io)
    body = IOBuffer()
    response = request(url; output=body, throw=false)
    if response isa RequestError
        throw(response)
    end
    text = String(take!(body))
    succeeded = 200 <= response.status < 300
    no_gp_data = response.status == 404 && strip(text) == NO_GP_DATA_RESPONSE
    if !succeeded && !no_gp_data
        # Error code 0 marks a completed transfer whose status is the failure.
        throw(RequestError(url, 0, "", response))
    end
    write(io, text)
    return nothing
end

function _download_text(downloader, url)
    buffer = IOBuffer()
    downloader(url, buffer)
    return String(take!(buffer))
end

"""
    _sha256_hex(text::AbstractString)

Return the lowercase hexadecimal SHA-256 digest of the bytes of `text`.

Hash through an `IOBuffer`: on Julia 1.12, `sha256(::String)` takes time that grows
roughly quadratically with length, which is minutes for the multi-megabyte SATCAT.
"""
function _sha256_hex(text::AbstractString)
    return bytes2hex(sha256(IOBuffer(text)))
end

"""
    _directory_revision(cache, dataset, now_s)

Return the remote revision token for `dataset` (`gp` or `satcat`), sharing
a directory check at most hourly. `now_s` is Unix time [s]. Persist attempts
before I/O; failures propagate and remain blocked until the interval expires.
The cache directory must already exist.
"""
function _directory_revision(cache, dataset, now_s)
    metadata_path = joinpath(cache.path, "$dataset-directory.json")
    metadata = _cache_metadata(metadata_path)
    if now_s - get(metadata, "attempted", -Inf) < 3600
        if get(metadata, "failed", false)
            error(
                "Previous $dataset directory request failed; " *
                "wait until the hourly check interval expires",
            )
        end
        return metadata["revision"]
    end

    metadata["attempted"] = now_s
    metadata["failed"] = true
    _replace_cache_file(metadata_path, JSON.json(metadata))
    if dataset == "gp"
        url = "https://celestrak.org/NORAD/elements/jsonDir.php"
        filename = "gp-data.csv"
    else
        url = "https://celestrak.org/satcat/jsonDir.php"
        filename = "satcat.csv"
    end
    entries = JSON.parse(_download_text(cache.downloader, url))
    index = findfirst(entry -> entry["FILE_NAME"] == filename, entries)
    if isnothing(index)
        throw(ArgumentError("Missing $filename directory metadata"))
    end
    entry = entries[index]
    metadata["revision"] = string(entry["FILE_MTIME"], ":", entry["FILE_SIZE"])
    metadata["failed"] = false
    _replace_cache_file(metadata_path, JSON.json(metadata))
    return metadata["revision"]
end

"""
    _refresh_cached_file(cache, dataset, key, url; validate)

Return `(path, parsed)` for a validated new download, or `(path, nothing)` when
reusing a snapshot. `validate(text)` returns parsed data and must throw on invalid
responses. Refresh through `_download_if_due` without retries.

When the refresh fails, or an earlier failure still blocks it, and a saved snapshot
exists, log a warning with the cause and return `(path, nothing)` for that snapshot.
Failures with no snapshot, interrupts, and a nonfinite clock propagate.
"""
function _refresh_cached_file(cache, dataset, key, url; validate)
    mkpath(cache.path)
    now_s = cache.clock()
    if !isfinite(now_s)
        throw(ArgumentError("clock must return finite Unix seconds"))
    end
    path = joinpath(cache.path, "$dataset-$key.data")
    try
        return _download_if_due(cache, dataset, url, path, now_s; validate)
    catch failure
        if failure isa InterruptException || !isfile(path)
            rethrow()
        end
        # The saved snapshot is the last validated response; it may be out of date.
        cause = sprint(showerror, failure)
        @warn "CelesTrak refresh failed; using the saved snapshot" path cause
        return path, nothing
    end
end

"""
    _download_if_due(cache, dataset, url, path, now_s; validate)

Return `(path, parsed)` for a validated new download to `path`, or `(path, nothing)`
when the saved response is still current. `now_s` is Unix time [s]. Use two-hour GP
and one-hour SATCAT download intervals, with shared hourly revision checks.

Update cache files/metadata, recording each attempt before I/O. Throw when a
request or validation fails and when an earlier failure or a missing response
blocks the query until its interval expires; the prior snapshot is retained.
"""
function _download_if_due(cache, dataset, url, path, now_s; validate)
    metadata_path = path * ".json"
    metadata = _cache_metadata(metadata_path)
    if dataset == "gp"
        interval_s = 7200
    else
        interval_s = 3600
    end
    # Reuse the saved response while another download is not yet permitted.
    elapsed_s = now_s - get(metadata, "attempted", -Inf)
    if elapsed_s < interval_s
        if get(metadata, "failed", false)
            error("Previous download failed; wait until the download interval expires")
        end
        if !isfile(path)
            error("Cached response is missing; wait until the download interval expires")
        end
        return path, nothing
    end
    # A due refresh only needs a download when the remote revision changed.
    revision = _directory_revision(cache, dataset, now_s)
    if isfile(path) && get(metadata, "revision", nothing) == revision
        return path, nothing
    end
    # Record the attempt before I/O; validate before replacing the saved response.
    metadata["attempted"] = now_s
    metadata["failed"] = true
    _replace_cache_file(metadata_path, JSON.json(metadata))
    text = _download_text(cache.downloader, url)
    parsed = validate(text)
    _replace_cache_file(path, text)
    metadata["revision"] = revision
    metadata["source_url"] = url
    metadata["retrieved_at_unix_s"] = now_s
    metadata["sha256"] = _sha256_hex(text)
    if dataset == "gp"
        metadata["format"] = "TLE"
        metadata["element_epochs_jd"] = [tle_epoch(tle) for tle in parsed]
    else
        metadata["format"] = "CSV"
    end
    metadata["failed"] = false
    _replace_cache_file(metadata_path, JSON.json(metadata))
    return path, parsed
end
