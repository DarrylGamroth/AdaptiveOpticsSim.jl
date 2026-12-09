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
