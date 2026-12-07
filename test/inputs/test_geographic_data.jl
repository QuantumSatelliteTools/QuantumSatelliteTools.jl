using Test: @test, @testset, @test_throws

using QuantumSatelliteTools.GeographicData: LAND_SEA_MASK
using QuantumSatelliteTools.GeographicData: LandSeaMask, land_sea_mask

@testset "Lazy geographic data" begin
    mask = LandSeaMask('c', 5)
    @test mask.data[] === nothing
    @test length(mask) == 3
    @test mask.data[] === nothing

    data = land_sea_mask(mask)
    @test mask.data[] === data
    @test land_sea_mask(mask) === data
    @test size(data[3]) == (length(data[1]), length(data[2]))
    @test mask[1] === data[1]
    @test mask[2] === data[2]
    @test mask[3] === data[3]
    @test mask[begin] === data[1]
    @test mask[end] === data[3]
    @test mask[1:2] === data[1:2]
    @test Tuple(mask) === data

    # The exported mask retains its indexing and destructuring interface.
    longitudes, latitudes, values = LAND_SEA_MASK
    @test LAND_SEA_MASK[1] === longitudes
    @test LAND_SEA_MASK[2] === latitudes
    @test LAND_SEA_MASK[3] === values

    @testset "failed loads remain retryable" begin
        for mask in (LandSeaMask('x', 5), LandSeaMask('c', 3))
            @test_throws ErrorException land_sea_mask(mask)
            @test mask.data[] === nothing
            @test_throws ErrorException land_sea_mask(mask)
        end
    end
end
