using Test: @test, @testset, @test_logs, @test_throws
using Downloads: RequestError
using JSON: JSON
using SHA: sha256
using Sockets: Sockets, accept, listenany
using Suppressor: @capture_err
using SatelliteToolboxTle:
    TLE, read_tle, read_tles, read_tles_from_file, tle_epoch, write_tle
using SatelliteToolboxPropagators: Propagators
using SatelliteToolboxBase: OrbitStateVector
using SatelliteAnalysis: GravityModels, IcgemFile, frozen_orbit
using QuantumSatelliteTools
using QuantumSatelliteTools.Satellites
using QuantumSatelliteTools.SatelliteCatalog

"""
    with_local_http_server(test_body, responses)

Call `test_body(base_url)` while a server on a free local port answers each request
target in `responses` with its `(status_line, body)` pair. No request leaves the
machine.
"""
function with_local_http_server(test_body, responses)
    port, server = listenany(Sockets.localhost, 8000)
    server_task = @async while true
        socket = try
            accept(server)
        catch
            break  # The server was closed.
        end
        target = split(readline(socket), ' ')[2]
        while !isempty(readline(socket))  # Skip the request headers.
        end
        status_line, body = responses[target]
        write(
            socket,
            "HTTP/1.1 $status_line\r\nContent-Length: $(sizeof(body))\r\n",
            "Connection: close\r\n\r\n",
            body,
        )
        close(socket)
    end
    try
        return test_body("http://$(Sockets.localhost):$port")
    finally
        close(server)
        wait(server_task)
    end
end

@testset "Satellite catalog and active selection" begin
    # All selector queries use fake transport; exports stay local.
    @testset "cache-aware queries" begin
        mktempdir() do directory
            cache = CelesTrakCache(joinpath(directory, "cache"))
            @test_throws MethodError get_satellite_TLEs(cache)
            iss = read_tle(TEST_TLES[:ISS]; verify_checksum=false)
            hubble = read_tle(TEST_TLES[:Hubble]; verify_checksum=false)
            response = Ref(write_tle(String, iss) * write_tle(String, hubble))
            catalog = """
                NORAD_CAT_ID,OBJECT_NAME,OPS_STATUS_CODE,OBJECT_TYPE
                25544,ISS,+,PAY
                20580,HUBBLE,-,PAY
                """
            urls = String[]
            now = Ref(10000.0)
            revision = Ref("v1")
            fail = Ref(false)
            function transport(url, io)
                push!(urls, url)
                if endswith(url, "jsonDir.php")
                    filename = occursin("/satcat/", url) ? "satcat.csv" : "gp-data.csv"
                    write(
                        io,
                        JSON.json([(;
                            FILE_NAME=filename, FILE_SIZE=1, FILE_MTIME=revision[]
                        ),]),
                    )
                elseif fail[]
                    error("rate limited")
                else
                    write(io, endswith(url, "satcat.csv") ? catalog : response[])
                end
            end
            cache = CelesTrakCache(
                joinpath(directory, "cache"); downloader=transport, clock=() -> now[]
            )
            function query(selector)
                return get_satellite_TLEs(cache, selector)
            end
            for getter in
                (get_satellite_TLEs, get_active_satellite_TLEs, get_active_satellites)
                @test_throws MethodError getter(cache, "stations", 25544)
                @test_throws MethodError getter(cache, 25544.0)
            end
            @test_throws MethodError save_TLEs(cache, "unused.tle", "stations", 25544)
            @test_throws MethodError get_active_satellite_TLEs(cache)
            @test_throws MethodError get_active_satellites(cache)
            @test isempty(urls)
            @test length(query("stations")) == 2
            @test length(urls) == 2
            @test endswith(last(urls), "gp.php?GROUP=stations&FORMAT=TLE")
            @test length(get_active_satellites(cache, "stations")) == 1
            @test length(urls) == 4
            catalog_metadata = JSON.parsefile(
                joinpath(cache.path, "satcat-satcat.data.json")
            )
            @test catalog_metadata["format"] == "CSV"
            @test catalog_metadata["sha256"] == bytes2hex(sha256(catalog))
            @test endswith(catalog_metadata["source_url"], "/pub/satcat.csv")
            @test only(get_active_satellite_TLEs(cache, "stations")).satellite_number ==
                25544
            @test isempty(
                get_active_satellite_TLEs(cache, "stations"; OBJECT_NAME="absent")
            )
            @test isempty(
                get_active_satellite_TLEs(cache, "stations"; row_filter=row -> false)
            )
            output = joinpath(directory, "export.tle")
            @test_throws MethodError save_TLEs(cache, output)
            save_TLEs(cache, output, "stations")
            if !Sys.iswindows()
                # Cache files and exports are readable beyond their owner.
                cache_file = joinpath(cache.path, "gp-stations.data")
                for file in (output, output * ".json", cache_file)
                    @test filemode(file) & 0o777 == 0o644
                end
            end
            provenance = JSON.parsefile(output * ".json")
            @test provenance["sha256"] == bytes2hex(sha256(read(output)))
            @test provenance["source_sha256"] == bytes2hex(sha256(response[]))
            @test provenance["retrieved_at_unix_s"] == 10000
            @test provenance["element_epochs_jd"] == [tle_epoch(iss), tle_epoch(hubble)]
            @test endswith(provenance["source_url"], "gp.php?GROUP=stations&FORMAT=TLE")
            @test provenance["format"] == "TLE"
            @test [tle.satellite_number for tle in get_satellite_TLEs(output)] == [25544, 20580]
            restored = get_satellite_TLEs(output)
            @test [tle.inclination for tle in restored] == [iss.inclination, hubble.inclination]
            @test [tle.eccentricity for tle in restored] == [iss.eccentricity, hubble.eccentricity]
            @test [tle.mean_motion for tle in restored] == [iss.mean_motion, hubble.mean_motion]
            @test [tle_epoch(tle) for tle in restored] == [tle_epoch(iss), tle_epoch(hubble)]

            saved_text = read(output, String)
            write(output, saved_text * "\n")
            @test_throws ArgumentError get_satellite_TLEs(output)
            write(output, saved_text)

            @test [t.satellite_number for t in read_tles_from_file(output)] == [25544, 20580]
            @test_throws ArgumentError save_TLEs(cache, output, 25544)
            @test length(urls) == 4
            response[] = write_tle(String, iss)
            @test only(query(25544)).satellite_number == 25544
            @test endswith(last(urls), "gp.php?CATNR=25544&FORMAT=TLE")
            @test length(urls) == 5  # Share GP directory across group/ID queries.
            for selector in ("stations", 25544)
                satellites = get_active_satellites(cache, selector)
                state = Propagators.propagate!(first(satellites), 0, OrbitStateVector)
                @test all(isfinite, state.r)
                @test first(get_active_satellites(cache, selector)) !== first(satellites)
                @test length(get_active_satellite_TLEs(cache, selector)) == 1
            end
            @test length(urls) == 5
            now[] += 3600
            query(25544)
            @test length(urls) == 5
            now[] += 3600
            query(25544)
            @test length(urls) == 6  # Only directory; unchanged data.
            revision[] = "v2"
            now[] += 3600
            query(25544)
            @test length(urls) == 8
            revision[] = "v3"
            now[] += 7200
            fail[] = true
            # A failed refresh warns and returns the previous snapshot without retrying.
            previous = @test_logs (:warn, r"using the saved snapshot") query(25544)
            @test only(previous).satellite_number == 25544
            attempts = length(urls)
            @test_logs (:warn, r"using the saved snapshot") query(25544)
            @test length(urls) == attempts
            # With no snapshot to fall back on, the failure propagates.
            @test_throws ErrorException query("weather")
            attempts = length(urls)
            @test_throws ErrorException query("weather")
            @test length(urls) == attempts
            save_TLEs(cache, output, 25544)
            @test only(read_tles_from_file(output)).satellite_number == 25544
            @test length(urls) == attempts
            for id in (0, -1, 100000, true)
                @test_throws ArgumentError query(id)
                @test_throws ArgumentError save_TLEs(cache, output, id)
            end
            @test_throws ArgumentError query("stations&NAME=other")
            @test_throws ArgumentError query("stations\n")
            @test_throws ArgumentError save_TLEs(cache, output, "stations\n")
            @test_throws ArgumentError save_TLEs(cache, output, "../outside")
            @test_throws ArgumentError save_TLEs(cache, output, "missing")
            @test length(urls) == attempts
            fail[] = false
            response[] = "No GP data found"
            @test query(12345) isa Vector{TLE}
            @test isempty(query(12345))
            @test isempty(get_active_satellites(cache, 12345))
            save_TLEs(cache, output, 12345)
            @test isempty(read(output, String))
            response[] = write_tle(String, iss)
            @test_throws ArgumentError query(20580)
            response[] = "Invalid query"
            @test_throws ArgumentError query("invalid")
        end
    end

    @testset "local snapshots" begin
        mktempdir() do directory
            tle = read_tle(TEST_TLES[:ISS]; verify_checksum=false)
            text = write_tle(String, tle)
            snapshot = joinpath(directory, "snapshot.tle")
            write(snapshot, text)
            io = IOBuffer(text)
            @test only(get_satellite_TLEs(snapshot)).satellite_number == 25544
            @test only(get_satellite_TLEs(io)).satellite_number == 25544
            @test isopen(io)
            @test eof(io)
            @test get_satellite_TLEs(IOBuffer("")) isa Vector{TLE}
            @test isempty(get_satellite_TLEs(IOBuffer("# empty snapshot\n")))
            @test isempty(get_satellite_TLEs(IOBuffer("")))
            pair = join(split(text, '\n'; keepempty=false)[(end - 1):end], "\n")
            @test only(get_satellite_TLEs(IOBuffer(pair))).satellite_number == 25544
            @test_throws SystemError get_satellite_TLEs(joinpath(directory, "missing"))
            for malformed in
                ("bad", text * "\ntruncated", text * "\n" * first(split(text, '\n')))
                @test_throws ArgumentError get_satellite_TLEs(IOBuffer(malformed))
            end
            lines = split(text, '\n'; keepempty=false)
            lines[end] =
                lines[end][1:(end - 1)] *
                string(mod(parse(Int, lines[end][end:end]) + 1, 10))
            @capture_err @test_throws ArgumentError get_satellite_TLEs(
                IOBuffer(join(lines, "\n"))
            )
            catalog = joinpath(directory, "satcat.csv")
            write(
                catalog,
                "NORAD_CAT_ID,OBJECT_NAME,OPS_STATUS_CODE,OBJECT_TYPE\n25544,ISS,+,PAY\n",
            )
            @test only(get_active_satellite_TLEs(snapshot; catalog_path=catalog)).satellite_number ==
                25544
            @test length(get_active_satellites(IOBuffer(text); catalog_path=catalog)) == 1
            @test isempty(
                get_active_satellite_TLEs(
                    snapshot; catalog_path=catalog, row_filter=row -> false
                ),
            )
            write(
                catalog,
                "NORAD_CAT_ID,OBJECT_NAME,OPS_STATUS_CODE,OBJECT_TYPE\n25544,ISS,,PAY\n",
            )
            @test isempty(get_active_satellite_TLEs(snapshot; catalog_path=catalog))
            write(
                catalog,
                "NORAD_CAT_ID,OBJECT_NAME,OPS_STATUS_CODE,OBJECT_TYPE\nbad,ISS,+,PAY\n",
            )
            @test_throws ArgumentError get_active_satellite_TLEs(
                snapshot; catalog_path=catalog
            )
        end
    end

    @testset "replacement failures preserve snapshots" begin
        mktempdir() do directory
            now = Ref(10000.0)
            text = write_tle(String, read_tle(TEST_TLES[:ISS]; verify_checksum=false))
            response = Ref(text)
            function transport(url, io)
                if endswith(url, "jsonDir.php")
                    write(
                        io,
                        JSON.json([(;
                            FILE_NAME="gp-data.csv", FILE_SIZE=1, FILE_MTIME=string(now[])
                        )]),
                    )
                else
                    write(io, response[])
                end
            end
            cache = CelesTrakCache(directory; downloader=transport, clock=() -> now[])
            get_satellite_TLEs(cache, "stations")
            source = joinpath(directory, "gp-stations.data")
            original = read(source)
            response[] = text * "\nincomplete"
            now[] += 7200
            # An invalid response leaves the previous snapshot in place and in use.
            previous = @test_logs (:warn, r"using the saved snapshot") get_satellite_TLEs(
                cache, "stations"
            )
            @test only(previous).satellite_number == 25544
            @test read(source) == original
            destination = joinpath(directory, "existing-directory")
            mkdir(destination)
            marker = joinpath(destination, "keep")
            write(marker, "preserve")
            previous_files = readdir(directory)
            @test_throws Base.IOError save_TLEs(cache, destination, "stations")
            @test read(marker, String) == "preserve"
            @test read(source) == original
            @test readdir(directory) == previous_files
            @test_throws SystemError save_TLEs(
                cache, joinpath(directory, "missing", "out.tle"), "stations"
            )
            @test read(source) == original
        end
    end

    @testset "directory refresh failure" begin
        mktempdir() do directory
            now = Ref(10000.0)
            fail_directory = Ref(false)
            revision = Ref("v1")
            calls = Ref(0)
            response = write_tle(String, read_tle(TEST_TLES[:ISS]; verify_checksum=false))
            function transport(url, io)
                calls[] += 1
                if endswith(url, "jsonDir.php")
                    if fail_directory[]
                        write(io, "[]")
                    else
                        write(
                            io,
                            JSON.json([(;
                                FILE_NAME="gp-data.csv", FILE_SIZE=1, FILE_MTIME=revision[]
                            ),]),
                        )
                    end
                else
                    write(io, response)
                end
            end
            cache = CelesTrakCache(directory; downloader=transport, clock=() -> now[])
            @test only(get_satellite_TLEs(cache, 25544)).satellite_number == 25544
            now[] += 7200
            fail_directory[] = true
            # A failed directory check falls back to the snapshot and is not repeated.
            fallback_warning = (:warn, r"using the saved snapshot")
            for _ in 1:2
                previous = @test_logs fallback_warning get_satellite_TLEs(cache, 25544)
                @test only(previous).satellite_number == 25544
                @test calls[] == 3
            end
            # A query with no snapshot cannot fall back while the check is blocked.
            @test_throws ErrorException get_satellite_TLEs(cache, "stations")
            @test calls[] == 3
            output = joinpath(directory, "previous.tle")
            save_TLEs(cache, output, 25544)
            @test only(read_tles_from_file(output)).satellite_number == 25544
            @test calls[] == 3
            now[] += 3600
            fail_directory[] = false
            revision[] = "v2"
            @test only(get_satellite_TLEs(cache, 25544)).satellite_number == 25544
            @test calls[] == 5
        end
    end

    @testset "export failure preserves output" begin
        mktempdir() do directory
            cache = CelesTrakCache(directory)
            path = joinpath(directory, "saved.tle")
            write(path, "previous output")
            write(joinpath(directory, "gp-invalid.data"), "Invalid query")
            @test_throws ArgumentError save_TLEs(cache, path, "invalid")
            @test read(path, String) == "previous output"
        end
    end

    @testset "export without provenance" begin
        mktempdir() do directory
            cache = CelesTrakCache(directory)
            text = write_tle(String, read_tle(TEST_TLES[:ISS]; verify_checksum=false))
            source = joinpath(directory, "gp-stations.data")
            write(source, text)
            output = joinpath(directory, "saved.tle")
            # Try no sidecar, then one that records only an interrupted first download.
            for sidecar in (nothing, (; attempted=10000.0, failed=true))
                if !isnothing(sidecar)
                    write(source * ".json", JSON.json(sidecar))
                end
                save_TLEs(cache, output, "stations")
                provenance = JSON.parsefile(output * ".json")
                @test isnothing(provenance["source_url"])
                @test isnothing(provenance["retrieved_at_unix_s"])
                @test provenance["source_sha256"] == bytes2hex(sha256(text))
                @test only(get_satellite_TLEs(output)).satellite_number == 25544
            end
        end
    end

    @testset "hashing large responses" begin
        # SHA-256 test vector from FIPS 180-2, appendix B.1.
        @test SatelliteCatalog._sha256_hex("abc") ==
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        # `sha256(::String)` needs over ten seconds at this size on Julia 1.12, where
        # its time grows quadratically; hashing the bytes takes milliseconds.
        text = repeat("a", 2_000_000)
        @test (@elapsed SatelliteCatalog._sha256_hex(text)) < 5
    end

    @testset "default downloader" begin
        responses = Dict(
            "/ok" => ("200 OK", "payload"),
            "/no-data" => ("404 Not Found", "No GP data found\n"),
            "/missing" => ("404 Not Found", "Not Found"),
            "/error" => ("500 Internal Server Error", "No GP data found"),
        )
        with_local_http_server(responses) do base_url
            function download_text(target)
                return SatelliteCatalog._download_text(
                    SatelliteCatalog._download_response, base_url * target
                )
            end
            @test download_text("/ok") == "payload"
            # CelesTrak reports an empty GP query with status 404; cache it as no data.
            @test isempty(SatelliteCatalog._parse_celestrak_tles(download_text("/no-data")))
            @test_throws RequestError download_text("/missing")
            @test_throws RequestError download_text("/error")
        end
    end
end
