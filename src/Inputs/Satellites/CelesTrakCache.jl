"""
    CelesTrakCache(path=_default_cache_path(); downloader=download, clock=time)

Configure a SATCAT/TLE disk cache without performing I/O. The readable `path`
defaults to `caches/QuantumSatelliteTools/celestrak` under the first Julia depot.

`downloader(url, io)` writes response text; `clock()` returns Unix time [s].
Queries reuse snapshots between checks. Failures propagate without stale fallback,
but previous snapshots remain exportable. Concurrent writers are unsupported;
deleting the cache also deletes request history.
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
    path::AbstractString=_default_cache_path(); downloader=download, clock=time
)
    return CelesTrakCache(String(path), downloader, clock)
end

"""
    _replace_cache_file(path, text)

Write through a temporary file in the existing parent directory, then rename
it over `path`. Clean up the temporary file on failure and propagate I/O errors.
This replaces one file, not a data/metadata pair as a transaction.
"""
function _replace_cache_file(path, text)
    temporary, io = mktemp(dirname(path))
    try
        write(io, text)
        close(io)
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

function _download_text(downloader, url)
    buffer = IOBuffer()
    downloader(url, buffer)
    return String(take!(buffer))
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
responses. Use two-hour GP and one-hour SATCAT download intervals, with shared
hourly revision checks. Update cache files/metadata; failures propagate without
retries or a stale-data fallback, retaining the prior snapshot when possible.
"""
function _refresh_cached_file(cache, dataset, key, url; validate)
    mkpath(cache.path)
    now_s = cache.clock()
    if !isfinite(now_s)
        throw(ArgumentError("clock must return finite Unix seconds"))
    end
    path = joinpath(cache.path, "$dataset-$key.data")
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
    metadata["sha256"] = bytes2hex(sha256(text))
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
