using Test, Statistics, LinearAlgebra
include("camera.jl")
include("sweep.jl")

@testset "Science focus and annuli" begin
    @test focal_distance([], 0.3) ≈ 0.3
    lens = Dict("op"=>"lens", "focal_length_m"=>1.0)
    drift = Dict("op"=>"propagate", "distance_m"=>0.5)
    # Incident rays converge 0.5 m beyond the second lens. Adding 2 D
    # of optical power moves focus to 0.25 m, not 0.5 m.
    @test focal_distance([lens, drift], 0.5) ≈ 0.25
    bins = annuli(128, -4)
    @test Set(vcat(bins[1:3]...)) == Set(last(bins))
    @test sum(length, bins[1:3]) == length(last(bins))
    @test CartesianIndex(65, 73) in bins[1]
    @test !(CartesianIndex(65, 105) in last(bins))
end

@testset "Signed recovery on a known camera" begin
    fit = (; low=(; K=[1.0 0; 0 2]), high=(; K=[-1.0 0; 0 1]))
    ref = (; low=[4, 2], high=[-2, 5])
    images = (; low=[2, 5], high=[-4, 2])
    @test recover(fit, images, ref) == [-2, 6, 2, -3]
    @test recover(fit, images, images) == zeros(4)
end
