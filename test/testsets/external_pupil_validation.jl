include("../external_exposure_execution_fixture.jl")

@testset "External pupil validation on CPU" begin
    target = Backends.HostComputeDevice()
    test_external_pupil_validation(target)
    test_external_pupil_aliased_intensity(target)
    test_external_pupil_sampling_accessor(target)
    test_external_exposure_callback_mutation(target,
        (intensity, value, _) -> fill!(intensity, value), () -> nothing;
        unrelated_streams=(false,))
end

@testset "Dense host intensity bounds" begin
    for T in (Float32, Float64)
        image = ones(T, 13, 21)
        image[1:4] .= (zero(T), -zero(T), floatmin(T), floatmax(T))
        @test isnothing(AlgorithmGraphs._validate_intensity(image))
        @test (@allocated AlgorithmGraphs._validate_intensity(image)) == 0
        for i in (1, 128, length(image)), bad in (-one(T), T(NaN), T(Inf), T(-Inf))
            old = image[i]
            image[i] = bad
            @test_throws AlgorithmGraphError AlgorithmGraphs._validate_intensity(image)
            image[i] = old
        end
    end
    @test_throws AlgorithmGraphError AlgorithmGraphs._validate_intensity(ones(ComplexF32, 2, 3))
    @test_throws AlgorithmGraphError AlgorithmGraphs._validate_intensity(fill(big"1e400", 1, 1))
end
