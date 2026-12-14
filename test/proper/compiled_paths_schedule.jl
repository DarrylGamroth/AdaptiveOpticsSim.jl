@testset "Prepared path schedules retain fixed topology and bounded storage" begin
    fixture=compiled_paths_synthetic_fixture()
    declaration=only(fixture.metadata["propagations"])
    original=copy(declaration["prefix"])
    declaration["prefix"]=copy(original[1:3])
    for _ in 1:6
        append!(declaration["prefix"],[Dict("kind"=>"mult","array"=>"mask"),
            deepcopy(original[4]),deepcopy(original[5])])
    end
    owner=AdaptiveOpticsSim.Optics.prepare_compiled_optical_paths(fixture.metadata,
        key->fixture.arrays[key])
    w=owner.workspace
    propagation=CP._compiled_paths_prepare_propagation(AdaptiveOpticsSim.Backends.CUDABackend(),
        owner.plan.paths,w.wavefront,w.context)
    execution=CP._compiled_paths_prepare_execution(owner.plan,propagation)
    range=execution.unshared[1]
    actions=execution.steps[range.first:range.last]
    @test [step.kind for step in actions]==[CP.ExecuteLiveEntrance,CP.ExecuteNormalize,
        CP.ExecuteLiveDM,CP.ExecutePropagationGroup]
    @test (actions[4].index, actions[4].stop) == (4, 21)
    @test isconcretetype(fieldtype(typeof(execution), :steps))
    @test isbitstype(eltype(execution.steps))
    @test all(isconcretetype,fieldtypes(eltype(execution.steps)))

    # A producer checkpoint after the first pair forbids grouping across it.
    # A consumer can fuse its initial cache read only with prepared propagation.
    sequence=only(owner.plan.paths).prefix
    producer=CP.PathPrefixPlan(0,0,CP._compiled_paths_seal([CP.PathPrefixCheckpoint(6,1)]))
    steps=CP.PathExecutionStep[]
    CP._compiled_paths_prepare_sequence!(steps,sequence,propagation,0,producer)
    @test [step.kind for step in steps[4:6]]==[CP.ExecutePropagationGroup,CP.StoreCheckpoint,CP.ExecutePropagationGroup]
    @test (steps[4].stop, steps[6].index) == (6, 7)
    consumer=CP.PathPrefixPlan(1,3,CP._compiled_paths_seal(CP.PathPrefixCheckpoint[]))
    empty!(steps)
    CP._compiled_paths_prepare_sequence!(steps,sequence,propagation,0,consumer)
    @test first(steps).kind==CP.ExecutePropagationGroup && first(steps).cache==1
    empty!(steps)
    CP._compiled_paths_prepare_sequence!(steps,sequence,w.propagation,0,consumer)
    @test first(steps).kind==CP.LoadCheckpoint
    @test steps[2].kind==CP.ExecuteMultiply

    # A normalization can feed the first FFT read only if no checkpoint
    # requires the normalized field in centered coordinates.
    normalized = [sequence[2], sequence[4], sequence[5]]
    transforms = [nothing, nothing, propagation[5]]
    empty!(steps)
    CP._compiled_paths_prepare_range!(steps, normalized, transforms, 0, 1, 3)
    @test only(steps).kind == CP.ExecutePropagationGroup
    @test (only(steps).index, only(steps).stop) == (1, 3)
    group = only(steps)
    empty!(steps)
    checkpoint = CP.PathPrefixPlan(0, 0, CP._compiled_paths_seal([CP.PathPrefixCheckpoint(1, 1)]))
    CP._compiled_paths_prepare_sequence!(steps, normalized, transforms, 0, checkpoint)
    @test [s.kind for s in steps] == [CP.ExecuteNormalize, CP.StoreCheckpoint, CP.ExecutePropagationGroup]
    @test last(steps).index == 2

    # Compare packing directly with a separately normalized field. A dark
    # entrance must remain exactly zero, even after a nonzero exposure.
    work = (; w.field, w.normalization, w.edge_multiplier, propagation=transforms)
    seed = fixture.arrays["entrance"]
    copyto!(work.field, seed ./ sqrt(sum(abs2, seed)))
    CP._compiled_paths_execute_group!(work, normalized, 0, last(steps))
    expected = copy(work.field)
    copyto!(work.field, seed)
    CP._compiled_paths_execute_group!(work, normalized, 0, group)
    @test work.field ≈ expected rtol=1e-12
    fill!(work.field, 0)
    CP._compiled_paths_execute_group!(work, normalized, 0, group)
    @test all(iszero, work.field)

    # Instruction storage types are independent of geometry, anchor values
    # and program length. Long user prescriptions grow data, not tuple types.
    for n in (7,16), count in (1,40)
        other=compiled_paths_synthetic_fixture(;n)
        prefix=only(other.metadata["propagations"])["prefix"]
        append!(prefix,[deepcopy(prefix[2]) for _ in 1:count])
        candidate=AdaptiveOpticsSim.Optics.prepare_compiled_optical_paths(other.metadata,
            key->other.arrays[key])
        @test typeof(candidate.execution)===typeof(execution)
    end
end

@testset "Repeated entrance maps keep wavelength-specific phase and fresh inputs" begin
    fixture = compiled_paths_shared_fixture()
    # A different complex mapping on one live entrance must stay independent.
    # The DM uses the same array binding as the other entrances.
    fixture.arrays["other"] = fixture.arrays["identity"] .* cis(0.3)
    last(fixture.metadata["propagations"])["prefix"][1]["kernel"] = "other"
    prepare() = AdaptiveOpticsSim.Optics.prepare_compiled_optical_paths(
        fixture.metadata, key -> fixture.arrays[key])
    owner, reference = prepare(), prepare()
    maps = owner.workspace.entrance_maps
    @test length(maps.maps) == 1
    @test count(!iszero, maps.slots) == 5
    # A cancelled CPU step must yield before refreshing even the first map.
    opd = owner.workspace.operations[only(maps.maps)[2]].opd
    fill!(opd, NaN)
    @test_throws InterruptException AdaptiveOpticsSim.Optics.with_propagation_checkpoint(
            () -> throw(InterruptException())) do
        CP._enqueue_compiled_paths!(owner)
    end
    @test all(isnan, opd)
    for i in 1:3
        for input in (owner.inputs, reference.inputs)
            input.entrance_opd .= [i * 1e-8sin(x + y) for y in 1:8, x in 1:8]
            input.entrance_attenuation .= [i * 0.01cos(x - y) for y in 1:8, x in 1:8]
        end
        CP._enqueue_compiled_paths!(reference, false, false, false)
        for work in owner.workspace.operations
            fill!(work.opd, NaN)
        end
        CP._enqueue_compiled_paths!(owner)
        for (a, b) in zip(owner.workspace.closed_sources, reference.workspace.closed_sources)
            @test a ≈ b rtol=1e-12
        end
    end
    @test compiled_paths_allocated(owner) == 0
end

@testset "Only exact identity filters can bypass the image FFT round trip" begin
    for T in (Float32, Float64)
        f = compiled_paths_synthetic_fixture()
        prepare() = AdaptiveOpticsSim.Optics.prepare_compiled_optical_paths(
            f.metadata, key -> f.arrays[key]; T)
        owner = prepare()
        w = owner.workspace
        @test w.fast.image === nothing
        fill!(only(w.closed_envelopes), complex(T(NaN)))
        CP._enqueue_compiled_paths!(owner)
        @test only(w.closed_envelopes) == only(w.closed_sources)
        @test all(isfinite, only(w.closed_envelopes))
        f.arrays["near"] = copy(f.arrays["one"])
        f.arrays["near"][2, 3] += im * eps(T)
        path = only(f.metadata["fast_paths"])
        path["shift_transfer"] = "near"
        @test prepare().workspace.fast.image !== nothing
        path["shift_transfer"] = "one"
        path["phase_multiplier"] = ["near"]
        @test prepare().workspace.fast.image !== nothing
    end
end

@testset "Terminal resampling decisions respect checkpoint materialization" begin
    for distance in (-.004,0.,.004)
        fixture=compiled_paths_resample_fixture(;distance)
        owner=AdaptiveOpticsSim.Optics.prepare_compiled_optical_paths(fixture.metadata,
            key->fixture.arrays[key])
        w=owner.workspace
        propagation=CP._compiled_paths_prepare_propagation(AdaptiveOpticsSim.Backends.CUDABackend(),
            owner.plan.paths,w.wavefront,w.context)
        sequence=only(owner.plan.paths).prefix
        steps=CP.PathExecutionStep[]
        CP._compiled_paths_prepare_range!(steps,sequence,propagation,0,5,7)
        @test only(steps).kind==(distance==0 ? CP.ExecutePropagationResample : CP.ExecuteCancelledResample)
        empty!(steps)
        CP._compiled_paths_prepare_range!(steps,sequence,propagation,0,5,6)
        CP._compiled_paths_prepare_range!(steps,sequence,propagation,0,7,7)
        @test [step.kind for step in steps]==[CP.ExecutePropagationGroup,CP.ExecuteResample]
    end
end
