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
    prepared = (; propagation, w.operations)
    execution = CP._compiled_paths_prepare_execution(owner.plan, prepared)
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
    CP._compiled_paths_prepare_sequence!(steps, sequence, prepared, 0, producer)
    @test [step.kind for step in steps[4:6]]==[CP.ExecutePropagationGroup,CP.StoreCheckpoint,CP.ExecutePropagationGroup]
    @test (steps[4].stop, steps[6].index) == (6, 7)
    consumer=CP.PathPrefixPlan(1,3,CP._compiled_paths_seal(CP.PathPrefixCheckpoint[]))
    empty!(steps)
    CP._compiled_paths_prepare_sequence!(steps, sequence, prepared, 0, consumer)
    @test first(steps).kind==CP.ExecutePropagationGroup && first(steps).cache==1
    empty!(steps)
    CP._compiled_paths_prepare_sequence!(steps, sequence, w, 0, consumer)
    @test first(steps).kind==CP.LoadCheckpoint
    @test steps[2].kind==CP.ExecuteMultiply

    # A normalization can feed the first FFT read only if no checkpoint
    # requires the normalized field in centered coordinates.
    normalized = [sequence[2], sequence[4], sequence[5]]
    work = (; w.field, w.normalization, w.edge_multiplier,
        propagation=[nothing, nothing, propagation[5]],
        operations=[w.operations[i] for i in (2, 4, 5)])
    empty!(steps)
    CP._compiled_paths_prepare_range!(steps, normalized, work, 0, 1, 3)
    @test only(steps).kind == CP.ExecutePropagationGroup
    @test (only(steps).index, only(steps).stop) == (1, 3)
    group = only(steps)
    empty!(steps)
    checkpoint = CP.PathPrefixPlan(0, 0, CP._compiled_paths_seal([CP.PathPrefixCheckpoint(1, 1)]))
    CP._compiled_paths_prepare_sequence!(steps, normalized, work, 0, checkpoint)
    @test [s.kind for s in steps] == [CP.ExecuteNormalize, CP.StoreCheckpoint, CP.ExecutePropagationGroup]
    @test last(steps).index == 2

    # Compare packing directly with a separately normalized field. A dark
    # entrance must remain exactly zero, even after a nonzero exposure.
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
    opd = only(maps.maps)[3]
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
            fill!(work.dense.opd, NaN)
        end
        CP._enqueue_compiled_paths!(owner)
        for (a, b) in zip(owner.workspace.closed_sources, reference.workspace.closed_sources)
            @test a ≈ b rtol=1e-12
        end
    end
    @test compiled_paths_allocated(owner) == 0
end

@testset "Masked live screens retain full diffraction coordinates" begin
    prepare(f, T) = AdaptiveOpticsSim.Optics.prepare_compiled_optical_paths(
        f.metadata, key -> f.arrays[key]; T)
    for T in (Float32, Float64), n in (7, 8)
        f = masked_screen_fixture(; n)
        owner = prepare(f, T)
        w = owner.workspace
        pupil, mirror = w.operations[2], w.operations[6]
        @test pupil.screen.origin == (2, 3)
        @test size(pupil.screen.interpolation.opd) == (5, 4)
        @test mirror.screen.origin == (3, 2)
        @test size(mirror.screen.interpolation.opd) == (4, 4)
        @test pupil.dense.mapped === mirror.dense.mapped
        @test pupil.dense.input !== pupil.dense.mapped
        @test pupil.dense.temporary !== pupil.dense.input
        @test pupil.dense.temporary !== pupil.dense.mapped
        sequence = only(owner.plan.paths).prefix
        steps = owner.execution.steps
        schedule = first(owner.execution.shared)
        @test steps[schedule.first].kind == CP.ExecuteMaskedScreen
        @test steps[schedule.first + 2].kind == CP.ExecuteMaskedScreen
        for k in (1, 2)
            for (i, input) in enumerate(values(owner.inputs))
                scale = i == 3 ? 0.15 : 2e-7
                input .= [scale * sin(k * y + i * x / 3) for y in 1:n, x in 1:n]
            end
            for (work, index) in ((pupil, 2), (mirror, 6))
                copyto!(w.field, f.arrays["entrance"])
                CP._compiled_paths_execute_reference!(owner, sequence, 0, index - 1, index + 1)
                expected = copy(w.field)
                fill!(work.screen.interpolation.opd, T(NaN))
                fill!(work.screen.attenuation, T(NaN))
                copyto!(w.field, f.arrays["entrance"])
                CP._execute_masked_screen!(owner, sequence[index], index,
                    sequence[index - 1].array, sequence[index + 1].array)
                @test w.field ≈ expected rtol=16eps(T)
                @test all(iszero, w.field[iszero.(sequence[index + 1].array)])
            end
        end
        @test compiled_paths_allocated(owner) == 0
    end

    # Any nonzero coefficient, even an isolated imaginary one, extends support.
    f = masked_screen_fixture()
    f.arrays["pupil"][1, end] = im * eps(Float32)
    @test CP._screen_support(f.arrays["pupil"]) == (1:6, 3:8)
    fill!(f.arrays["mirror"], 0)
    @test isnothing(prepare(f, Float32).workspace.operations[6].screen)

    # A sibling consumes the pre-mask checkpoint, so it must still see the
    # entire entrance, including the area rejected by the first branch.
    f = masked_screen_fixture(; shared=true)
    f.metadata["propagations"][3]["prefix"][3]["array"] = "mask"
    owner = prepare(f, Float64)
    @test isnothing(owner.workspace.operations[2].screen)
    @test length(owner.workspace.entrance_maps.maps) >= 2
    CP._enqueue_compiled_paths!(owner, false, false, false)
    expected = copy(owner.products.fringed)
    fill!(owner.products.fringed, NaN)
    CP._enqueue_compiled_paths!(owner)
    @test owner.products.fringed ≈ expected rtol=1e-12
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
        prepared = (; propagation, w.operations)
        CP._compiled_paths_prepare_range!(steps, sequence, prepared, 0, 5, 7)
        @test only(steps).kind==(distance==0 ? CP.ExecutePropagationResample : CP.ExecuteCancelledResample)
        empty!(steps)
        CP._compiled_paths_prepare_range!(steps, sequence, prepared, 0, 5, 6)
        CP._compiled_paths_prepare_range!(steps, sequence, prepared, 0, 7, 7)
        @test [step.kind for step in steps]==[CP.ExecutePropagationGroup,CP.ExecuteResample]
    end
end
