import KernelAbstractions

@testset "Execution strategies are stateless selectors" begin
    for (family, strategies) in (
            (Atmospheres.AbstractAtmosphericFieldExecutionStrategy,
                (Atmospheres.GeometricFieldSynchronousStrategy,
                 Atmospheres.GeometricFieldAsyncStrategy,
                 Atmospheres.LayeredFresnelFieldSynchronousStrategy,
                 Atmospheres.LayeredFresnelFieldAsyncStrategy)),
            (Backends.AbstractReductionExecutionStrategy,
                (Backends.DirectReductionStrategy, Backends.HostMirrorReductionStrategy)),
            (Detectors.AbstractDetectorExecutionStrategy,
                (Detectors.DetectorDirectStrategy, Detectors.DetectorHostMirrorStrategy)),
            (WavefrontSensors.AbstractGroupedAccumulationStrategy,
                (WavefrontSensors.GroupedDirectAccumulateStrategy,
                 WavefrontSensors.GroupedStackReduceStrategy,
                 WavefrontSensors.GroupedStaged2DStrategy)),
            (WavefrontSensors.AbstractPyramidModulationPropagationStrategy,
                (WavefrontSensors.PyramidPupilTiltStrategy,)))
        @test isabstracttype(family)
        for strategy in strategies
            @test strategy <: family
            @test isconcretetype(strategy) && fieldcount(strategy) == 0
        end
    end
end

@testset "Execution strategy inference" begin
    scalar = Backends.ScalarCPUStyle()
    accelerated = Backends.AcceleratorStyle(KernelAbstractions.CPU())

    @test @inferred(Atmospheres.atmospheric_field_execution_strategy(
        scalar,
        Atmospheres.GeometricAtmosphericPropagation(),
    )) isa Atmospheres.GeometricFieldSynchronousStrategy
    @test @inferred(Atmospheres.atmospheric_field_execution_strategy(
        accelerated,
        Atmospheres.LayeredFresnelAtmosphericPropagation(),
    )) isa Atmospheres.LayeredFresnelFieldAsyncStrategy

    values = zeros(2, 2)
    @test @inferred(Backends.reduction_execution_strategy(
        scalar, values)) isa Backends.DirectReductionStrategy
    @test @inferred(Backends.reduction_execution_strategy(
        accelerated, values)) isa Backends.HostMirrorReductionStrategy

    detector = Detector(noise=NoiseNone())
    @test @inferred(Detectors.detector_execution_strategy(
        scalar, detector)) isa Detectors.DetectorDirectStrategy
    @test @inferred(Detectors.counting_output_execution_strategy(
        typeof(scalar),
        Detectors.SPADArrayDetector,
        Matrix{Float64},
    )) isa Detectors.DetectorDirectStrategy

    @test @inferred(WavefrontSensors.grouped_accumulation_strategy(
        typeof(scalar),
        WavefrontSensors.ShackHartmannWFS,
    )) isa WavefrontSensors.GroupedStackReduceStrategy
end
