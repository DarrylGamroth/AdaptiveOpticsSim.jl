# Portable numerical gate for the backend-qualified scalar train lowering.
# The ordinary executor computes its own live phases/geometry on every call.
using Test,AdaptiveOpticsSim,Proper,LinearAlgebra
using AdaptiveOpticsSim.AlgorithmGraphs

function prepared_train_fixture(array,target,T,n; p=4, sampled_pupil=true, outside_opd_m=0.0)
    steps=((op="circular_aperture",radius_m=.0035),
        (op="propagate",distance_m=.04),(op="lens",focal_length_m=.08),
        (op="propagate_to_focus",offset_m=0.0),
        (op="add_opd",name="live_dm",input="dm",size=(5,6),axes=(2,1),
            sampling_m=(.00002,.000018),center_pixel=(3.2,2.7),schema="test.opd/1",outside_opd_m=outside_opd_m),
        (op="sampled_mask",name="asymmetric_phasor",amplitude="mask",phase="phase",
            sampling_m=(.00002,.000018),center_pixel=(3.2,2.7),outside_amplitude=1.0,outside_phase_rad=0.0),
        (op="lens",focal_length_m=.06),(op="propagate",distance_m=-.01),
        (op="multiply",amplitude=.93),(op="circular_obscuration",radius_m=.000001),
        (op="propagate_to_focus",offset_m=.004),(op="lens",focal_length_m=-.04),
        (op="propagate",distance_m=.03))
    config=(;resolution=n,pupil_resolution=p,diameter_m=.008,wavelength_um=1.55,steps,
        mask="mask",phase="phase")
    if sampled_pupil
        config=merge(config,(;pupil_grid=(size=(p,p),axes=(2,1),sampling_m=(.0021,.0019),center_pixel=(2.7,2.4))))
    end
    bindings=(mask=T[.7+.1sin(.3i+.1j)^2 for i in 1:5,j in 1:6],
        phase=T[.04i-.02j for i in 1:5,j in 1:6])
    inputs=(opd=array(zeros(T,p,p)),amplitude=array(ones(T,p,p)),dm=array(zeros(T,5,6)))
    function definition()
        node=proper_optical_train_node_factory(;T)(:optics,config,(;),bindings)
        return algorithm_graph((node,);inputs=(graph_input(:opd,:optics=>:pupil_opd,inputs.opd),
            graph_input(:amplitude,:optics=>:pupil_amplitude,inputs.amplitude),
            graph_input(:dm,:optics=>:dm,inputs.dm)),outputs=(graph_output(:intensity,:optics=>:output),))
    end
    prepare() = prepare_algorithm_graph(definition(); target, execution=StreamGraphExecution())
    return (; inputs, prepare, definition, bindings)
end

function force_prepared_train(owner, target, cache; cache_masks)
    ext=Base.get_extension(AdaptiveOpticsSim,:AdaptiveOpticsSimProperExt)
    train=ext._scalar_train(owner);w=train.workspace
    # Without cached surface multipliers, only scalar geometry and plans are
    # needed. A disposable FFT or entrance-field write changes this sentinel.
    sentinel = eltype(w.wavefront.field)(2, -3)
    cache_masks || fill!(w.wavefront.field, sentinel)
    execution=ext._prepare_train_execution(train, target, cache; cache_masks)
    execution===nothing && error("fixture did not establish raw FFT storage")
    if !cache_masks
        @test all(==(sentinel), Array(w.wavefront.field))
    end
    # Exercise the portable phase kernel on every backend, independently of
    # the cold device/shape policy that qualifies production selection.
    if eltype(w.wavefront.field)===ComplexF32
        phase=Proper._PreparedPhase(w.wavefront.wavelength_m,2pi/w.wavefront.wavelength_m)
        execution=ext.PreparedTrainExecution(execution.segments,execution.geometry,
            execution.field,execution.empty,phase)
    end
    workspace = ext.OpticalTrainWorkspace(w.wavefront, w.context, w.padded_opd,
        w.padded_amplitude, w.pupil_only, w.masks, execution)
    replacement = ext.OpticalTrainOwner(train.plan, workspace, train.pupil_opd,
        train.pupil_amplitude, train.output, train.surfaces, train.finish)
    return ext.RuntimeOPDTrainOwner(replacement,owner.interpolation,owner.inputs,owner.entrance)
end

# Subtracting the absolute lens and waist positions in Float32 loses a
# significant part of this short focal distance. Check the complex envelope
# without adjusting its phase or rescaling the final grid.
function focused_relay(array, target, T, execution)
    p = 32
    steps = ((op="propagate", distance_m=127.980123),
        (op="lens", focal_length_m=0.01034123),
        (op="propagate_to_focus", offset_m=0.0))
    config = (; resolution=64, pupil_resolution=p, diameter_m=0.011321127,
        wavelength_um=1.557123, steps, output_quantity=:electric_field)
    node = proper_optical_train_node_factory(; T)(:optics, config, (;))
    opd = array(T[30e-9 * sin(0.3i - 0.1j) for i in 1:p, j in 1:p])
    amplitude = array(ones(T, p, p))
    graph = algorithm_graph((node,);
        inputs=(graph_input(:opd, :optics => :pupil_opd, opd),
            graph_input(:amplitude, :optics => :pupil_amplitude, amplitude)),
        outputs=(graph_output(:field, :optics => :output),))
    prepared = prepare_algorithm_graph(graph; target, execution)
    step_graph!(prepared)
    owner = AlgorithmGraphs.prepared_graph_node(prepared, :optics)
    field = Array(graph_output(prepared, :field))
    @test eltype(field) === Complex{T}
    @test optical_sampling_m(owner) == owner.workspace.wavefront.sampling_m
    return field, optical_sampling_m(owner)
end

function geometry_restore_bytes(restore!, wf, geometry)
    restore!(wf, geometry)
    return @allocated restore!(wf, geometry)
end

function check_lazy_phase_reuse(array)
    ext = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimProperExt)
    if isdefined(Proper, :PhaseAxes)
        @testset "Lazy quadratic phases survive workspace reuse on $array" begin
            for n in (17, 18), kind in (:ptp, :wts, :stw)
                input = array(ComplexF32[cispi((2i - 3j) / n) for i in 1:n, j in 1:n])
                wf = Proper.WaveFront(copy(input), 1.57e-6, 4.11e-5, 0.01, 1.0)
                ctx = Proper.RunContext(wf)
                eager = Proper.prepare_propagation(wf, -0.013, ctx; kind)
                lazy = ext._prepare_train_propagation(wf, -0.013, ctx, kind, Val(:axes))
                @test !isnothing(lazy)
                @test sum(ext._phase_bytes, (lazy.before, lazy.transfer, lazy.after)) ==
                    2 * (fld(n, 2) + 1) * sizeof(ComplexF32)
                out = similar(input)
                Proper.propagate!(out, eager, input)
                eager_field = Array(out)
                fill!(out, ComplexF32(NaN, NaN))
                Proper.propagate!(out, lazy, input)
                expected = Array(out)
                # The folded coefficients agree exactly when materialized. The
                # inline complex products in propagation can round differently.
                @test expected ≈ eager_field rtol=4eps(Float32)
                phase(p) = kind === :ptp ? p.transfer : kind === :wts ? p.before : p.after
                quadrant = similar(phase(eager))
                quadrant .= phase(lazy)
                @test Array(quadrant) == Array(phase(eager))
                # A retained view into either preparation buffer would now read NaNs.
                ws = Proper.qphase_workspace(ctx)
                for buffer in (eager.before, eager.transfer, eager.after, ws.xphase, ws.yphase,
                        eager.field, out)
                    isempty(buffer) || fill!(buffer, ComplexF32(NaN, NaN))
                end
                Proper.propagate!(out, lazy, input)
                @test Array(out) == expected
            end
        end
    end
end

function check_padded_entrance(array, target, execution)
    ext = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimProperExt)
    backend = AdaptiveOpticsSim.Backends
    @testset "Centered and interpolated entrance fields on $array" begin
        n = 1024
        for (T, p, sampled) in ((Float32, 17, false), (Float64, 16, false),
                (Float32, 17, true))
            config = (; resolution=n, pupil_resolution=p, diameter_m=0.012,
                wavelength_um=1.55, output_quantity=:electric_field,
                steps=((op="multiply", amplitude=1.0),))
            origin = fld(p, 2) + 1
            if sampled
                # A twice-coarser input extends beyond the nominal p × p support.
                pitch = 2 * config.diameter_m / p
                grid = (; size=(p, p), axes=(1, 2), sampling_m=(pitch, pitch),
                    center_pixel=(origin, origin))
                config = merge(config, (; pupil_grid=grid))
            end
            node = proper_optical_train_node_factory(; T)(:train, config, (;))
            definition = algorithm_graph((node,);
                inputs=(graph_input(:opd, :train => :pupil_opd, array(zeros(T, p, p))),
                    graph_input(:amplitude, :train => :pupil_amplitude, array(ones(T, p, p)))),
                outputs=(graph_output(:field, :train => :output),))
            graph = prepare_algorithm_graph(definition; target, execution)
            owner = AlgorithmGraphs.prepared_graph_node(graph, :train)
            w = ext._scalar_train(owner).workspace
            @test w.pupil_only == !sampled
            @test captured_graph_node_count(graph) == (array === Array ? 0 : 1)
            center = fld(n, 2) + 1
            indices = (1:p) .+ (center - origin)
            for k in (1, 2)
                opd = T[1e-8 * (k*i - 2j) for i in 1:p, j in 1:p]
                amplitude = T[(i + k*j) / (3p) for i in 1:p, j in 1:p]
                AlgorithmGraphs.copyto_graph_input!(graph, :opd, opd)
                AlgorithmGraphs.copyto_graph_input!(graph, :amplitude, amplitude)
                backend._with_prepared_device_execution_context(graph.context) do
                    fill!(w.wavefront.field, Complex{T}(NaN, NaN))
                end
                step_graph!(graph)
                field = Array(graph_output(graph, :field))
                expected = amplitude .* cis.((2π / 1.55e-6) .* opd)
                if sampled
                    # The last source row lies outside the centered crop.
                    @test field[center + p - 1, center] ≈ expected[end, origin] rtol=8eps(T)
                else
                    @test field[indices, indices] ≈ expected rtol=8eps(T)
                    @test count(!iszero, field) == p^2
                    for (map, input) in ((w.padded_opd, opd), (w.padded_amplitude, amplitude))
                        padded = Array(map)
                        @test padded[indices, indices] == input
                        @test count(!iszero, padded) == count(!iszero, input)
                    end
                end
            end
            reset_graph!(graph)
            @test all(iszero, Array(w.padded_opd))
            @test all(iszero, Array(w.padded_amplitude))
            @test all(iszero, Array(graph_output(graph, :field)))
        end
    end
end

function check_first_transform(array, target, execution)
    ext = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimProperExt)
    backend = AdaptiveOpticsSim.Backends
    @testset "Only the entrance FFT skips zero lines on $array" begin
        # A nonzero support bound must come from preparation. A dark
        # frame cannot make an interpolated or live input eligible.
        function selected_step(steps...; pupil_only=true)
            plan = (; steps, resolution=1024, pupil_resolution=102)
            return ext._pupil_fft_step((; plan, workspace=(; pupil_only)))
        end
        forward = (op=:propagate,)
        @test isnothing(selected_step(forward; pupil_only=false))
        @test isnothing(selected_step((op=:add_opd,), forward))
        @test isnothing(selected_step((op=:sampled_mask,), forward))
        @test selected_step((op=:multiply,), (op=:propagate_to_focus,), forward) == 2

        # One drift uses a transfer pair. A lens before the other causes
        # a waist transition. A second propagation must always be dense.
        for p in (103, 102)
            n = 1024
            drift = (op="propagate", distance_m=0.0014)
            first_optic = isodd(p) ? (op="circular_aperture", radius_m=0.006) :
                (op="lens", focal_length_m=0.768)
            config = (; resolution=n, pupil_resolution=p, diameter_m=0.012,
                wavelength_um=1.55, output_quantity=:intensity,
                steps=(first_optic, drift, (op="propagate", distance_m=0.028)))
            node = proper_optical_train_node_factory(; T=Float32)(:train, config, (;))
            graph_def = algorithm_graph((node,);
                inputs=(graph_input(:opd, :train => :pupil_opd, array(zeros(Float32, p, p))),
                    graph_input(:amplitude, :train => :pupil_amplitude, array(ones(Float32, p, p)))),
                outputs=(graph_output(:image, :train => :output),))
            graph = prepare_algorithm_graph(graph_def; target, execution)
            train = AlgorithmGraphs.prepared_graph_node(graph, :train)
            w = train.workspace
            @test ext._pupil_fft_step(train) == 2
            @test captured_graph_node_count(graph) == (array === Array ? 0 : 1)
            cache = AdaptiveOpticsSim.Optics._optical_train_cache(target, w.wavefront.field)
            if array === Array || !isnothing(cache)
                @test !isnothing(w.execution)
                propagation = if w.execution isa ext.PupilExecution
                    w.execution.optics[2].propagation
                else
                    first(filter(ext._has_transforms, w.execution.segments)).propagation
                end
                @test first(propagation).forward isa ext.PupilFFT
                @test all(t -> !(t.forward isa ext.PupilFFT), Base.tail(propagation))
                strips = first(propagation).forward.first_axis
                if first(strips) isa ext.PupilRows
                    @test (first(strips).scratch === last(strips).scratch) == iseven(p)
                end
            else
                @test isnothing(w.execution)
            end
            # Compare against the independent, ordinary Proper executor.
            # Both paths reuse the same live field and output.
            for k in (1, 2)
                opd = Float32[1e-8 * (k*i - 2j) for i in 1:p, j in 1:p]
                amplitude = Float32[(i + k*j) / (3p) for i in 1:p, j in 1:p]
                AlgorithmGraphs.copyto_graph_input!(graph, :opd, opd)
                AlgorithmGraphs.copyto_graph_input!(graph, :amplitude, amplitude)
                expected = backend._with_prepared_device_execution_context(graph.context) do
                    ext._step_train_execution!(train, nothing)
                    backend._synchronize_context!(graph.context)
                    ref = copy(Array(w.wavefront.field))
                    fill!(w.wavefront.field, ComplexF32(NaN, NaN))
                    fill!(train.output, NaN32)
                    return ref
                end
                step_graph!(graph)
                actual = Array(w.wavefront.field)
                @test actual ≈ expected rtol=3e-5
                @test Array(train.output) ≈ ext.fftshift(abs2.(expected)) rtol=3e-5
                @test sum(abs2, actual) ≈ sum(abs2, expected) rtol=3e-5
                reset_graph!(graph)
                @test all(iszero, Array(train.output))
            end
        end
    end
end

function check_prepared_train(array,target;captured=false)
    ext=Base.get_extension(AdaptiveOpticsSim,:AdaptiveOpticsSimProperExt)
    backend=AdaptiveOpticsSim.Backends
    execution = captured ? CapturedGraphExecution() : StreamGraphExecution()
    check_padded_entrance(array, target, execution)
    check_first_transform(array, target, execution)
    @testset "Optical geometry reuse on $array" begin
        fixture = prepared_train_fixture(array, target, Float32, 16)
        definition = fixture.definition()
        execution = captured ? CapturedGraphExecution() : StreamGraphExecution()
        source = prepare_algorithm_graph(definition; target, execution)
        train(g) = ext._scalar_train(AlgorithmGraphs.prepared_graph_node(g, :optics))
        a = train(source)
        step_graph!(source)
        expected = Array(a.output)
        @test sum(expected) > 0
        other = prepare_algorithm_graph(definition; reuse=source, execution)
        b = train(other)
        @test a.surfaces === b.surfaces
        @test a.workspace.masks === b.workspace.masks
        @test a.workspace.wavefront.field !== b.workspace.wavefront.field
        @test a.workspace.context.workspace.fft.scratch !== b.workspace.context.workspace.fft.scratch
        @test a.output !== b.output
        # Order the poison write before replay, even on a separate graph stream.
        backend._with_prepared_device_execution_context(other.context) do
            fill!(b.output, NaN32)
        end
        step_graph!(other)
        @test Array(b.output) ≈ expected
        reset_graph!(other)
        @test Array(a.output) == expected
        # A changed mask on the same grid and node name must be resampled.
        fill!(fixture.bindings.mask, 0)
        changed = prepare_algorithm_graph(fixture.definition(); reuse=source, execution)
        @test train(changed).workspace.masks !== a.workspace.masks
        step_graph!(changed)
        @test Array(train(changed).output) != expected
        if captured
            @test captured_graph_node_count(other) == 1
            @test_throws AlgorithmGraphError prepare_algorithm_graph(definition;
                reuse=source, target=backend.HostComputeDevice())
        end
    end
    if array === Array
        @testset "Wavefront geometry restoration" begin
            wf = Proper.WaveFront(ones(ComplexF32, 8, 8), 1.57e-6, 4.11e-5, 0.01, 1.0)
            geometry = ext._wavefront_geometry(wf)
            wf.z_m = 0.0
            wf.reference_surface = Proper.SPHERICAL
            @test geometry_restore_bytes(ext._restore_wavefront_geometry!, wf, geometry) == 0
            @test ext._wavefront_geometry(wf) == geometry
        end
    end
    @testset "Exact FFT-ordered mask storage on $array" begin
        # Distinct row and column weights expose a transposed lookup. The
        # last positive frequency occurs twice only on the odd axis.
        rows, cols = [0, 1, 2, 3, 3, 2, 1], [0, 1, 2, 3, 4, 3, 2, 1]
        for T in (Float32, Float64)
            transmission = T[i + 8j for i in rows, j in cols]
            for symmetric in (true, false), phase in (zero(T), -zero(T), eps(T))
                expected = complex.(transmission, phase)
                symmetric || (expected[end, end] = complex(nextfloat(transmission[end, end]), phase))
                field = array(copy(expected))
                scratch = copy(expected)
                mask = ext._prepare_train_multiplier(field, target, scratch)
                fill!(scratch, Complex{T}(NaN))
                @test eltype(mask) === (isequal(phase, zero(T)) ? T : Complex{T})
                @test size(parent(mask)) == (symmetric ? (4, 5) : size(expected))
                if symmetric
                    @test all(axis -> isbits(axis), parentindices(mask))
                end
                fill!(field, Complex{T}(NaN))
                field .= mask
                @test isequal(Array(field), expected)
            end
        end
    end
    check_lazy_phase_reuse(array)
    @testset "Short focus after a long relay on $array" begin
        reference, pitch = focused_relay(Array, backend.HostComputeDevice(), Float64,
            StreamGraphExecution())
        execution = captured ? CapturedGraphExecution() : StreamGraphExecution()
        field, sampling = focused_relay(array, target, Float32, execution)
        @test sampling === pitch
        @test field ≈ reference rtol=5e-6
    end
    @testset "Centered pupil after a live DM on $array" begin
        for T in (Float32, Float64), p in (3, 8)
            n = 8
            fixture = prepared_train_fixture(array, target, T, n; p, sampled_pupil=false, outside_opd_m=3e-8)
            graph = fixture.prepare()
            owner = AlgorithmGraphs.prepared_graph_node(graph, :optics)
            workspace = owner.train.workspace
            center = (1:p) .+ (fld(n,2) - fld(p,2))
            first_image = nothing
            for (frame, sample) in enumerate((1, 2, 1))
                frame == 3 && reset_graph!(graph)
                opd = T[sample * 2e-8 * (i-j) for i in 1:p, j in 1:p]
                amplitude = T[(i + sample*j) / (3p) for i in 1:p, j in 1:p]
                backend._with_prepared_device_execution_context(graph.context) do
                    copyto!(fixture.inputs.opd, opd)
                    copyto!(fixture.inputs.amplitude, amplitude)
                    fill!(fixture.inputs.dm, T(sample * 1e-7))
                    if p < n
                        # Exercise the sparse path even below the GPU launch crossover.
                        ext._begin_padded_pupil!(owner.train, nothing)
                    else
                        ext._begin_optical_train!(owner)
                    end
                    backend._synchronize_context!(graph.context)
                end
                expected_opd, expected_amplitude = zeros(T,n,n), zeros(T,n,n)
                expected_opd[center,center] .= opd
                expected_amplitude[center,center] .= amplitude
                @test Array(workspace.padded_opd) == expected_opd
                @test Array(workspace.padded_amplitude) == expected_amplitude
                wave_number = 2π / workspace.wavefront.wavelength_m
                field = Proper.prop_shift_center(Array(workspace.wavefront.field))
                @test field ≈ expected_amplitude .* cis.(wave_number .* expected_opd) rtol=8eps(T)
                step_graph!(graph)
                @test !iszero(Array(workspace.padded_opd)[1,1]) # The DM reused the entrance scratch.
                image = Array(graph_output(graph, :intensity))
                @test all(isfinite, image) && sum(image) > 0
                if frame == 1
                    first_image = image
                elseif frame == 2
                    @test image != first_image
                else
                    @test image == first_image
                end
            end
        end
    end
    @testset "Prepared scalar train $array" begin
        # 1/12 is inexact in Float32. Moving the FFT normalization to the
        # wrong side of the complex axis product can change this phase.
        folded = isdefined(Proper, :PhaseAxes) ? Val(:axes) : Val(:planes)
        cases = ((Float32, 8, Val(:planes), true), (Float32, 16, Val(:planes), true),
            (Float64, 8, Val(:planes), true), (Float64, 16, Val(:planes), true),
            (Float32, 12, folded, false), (Float32, 12, folded, true))
        for (T, n, cache, cache_masks) in cases
            fixture = prepared_train_fixture(array, target, T, n; outside_opd_m=3e-8)
            reference_graph=fixture.prepare();candidate_graph=fixture.prepare()
            reference=AlgorithmGraphs.prepared_graph_node(reference_graph,:optics)
            owner=backend._with_prepared_device_execution_context(candidate_graph.context) do
                force_prepared_train(AlgorithmGraphs.prepared_graph_node(candidate_graph, :optics),
                    target, cache; cache_masks)
            end
            segments = owner.train.workspace.execution.segments
            fused = count(s -> s isa ext.TrainPropagationSegment && !isnothing(s.screen), segments)
            @test fused == (array === Array ? 0 : 1)
            field=owner.train.workspace.wavefront.field
            operation()=AlgorithmGraphs.step_graph_node!(owner)
            recorded=backend._with_prepared_device_execution_context(candidate_graph.context) do
                operation();backend._synchronize_context!(candidate_graph.context)
                captured ? backend._capture_prepared_device_graph(operation,candidate_graph.context) : nothing
            end
            first_images=nothing
            for state in (1,2,1)
                copyto!(fixture.inputs.opd,array(T[state*2e-8sin(.2i+.3j) for i in 1:4,j in 1:4]))
                copyto!(fixture.inputs.amplitude,array(T[.6+.3cos(state*(.1i+.2j))^2 for i in 1:4,j in 1:4]))
                copyto!(fixture.inputs.dm,array(T[state*3e-8cos(.2i-.1j) for i in 1:5,j in 1:6]))
                backend._synchronize_context!(candidate_graph.context)
                backend._with_prepared_device_execution_context(reference_graph.context) do
                    fill!(reference.train.workspace.wavefront.field,Complex{T}(NaN))
                    ext._step_train_execution!(reference, nothing)
                    backend._synchronize_context!(reference_graph.context)
                end
                backend._with_prepared_device_execution_context(candidate_graph.context) do
                    fill!(field,Complex{T}(NaN))
                    recorded===nothing ? operation() : backend._launch_prepared_device_graph!(recorded,candidate_graph.context)
                    backend._synchronize_context!(candidate_graph.context)
                end
                # An FFT-order write into the centered retained map can leave
                # intensity unchanged while corrupting every OPD coordinate.
                @test Array(owner.train.workspace.padded_opd) == Array(reference.train.workspace.padded_opd)
                expected=Array(reference.train.output);actual=Array(owner.train.output)
                tolerance=T===Float32 ? 1e-5 : 1e-11
                @test norm(actual-expected)/norm(expected)<=tolerance
                @test maximum(abs,actual-expected)/maximum(abs,expected)<=tolerance
                @test sum(Float64, actual) ≈ sum(Float64, expected) rtol=tolerance
                expected_field=Array(reference.train.workspace.wavefront.field)
                @test norm(Array(field)-expected_field)/norm(expected_field)<=tolerance
                @test ext._wavefront_geometry(owner.train.workspace.wavefront)==ext._wavefront_geometry(reference.train.workspace.wavefront)
                @test owner.train.workspace.wavefront.field===field
                first_images===nothing && (first_images=copy(actual))
                state==1 && @test actual==first_images
            end
            # A rejected cache budget preserves the ordinary fallback contract.
            disabled=backend._with_prepared_device_execution_context(reference_graph.context) do
                ext._prepare_train_execution(reference.train, target, cache; cache_masks, cache_limit=0)
            end
            @test disabled===nothing
            backend._with_prepared_device_execution_context(reference_graph.context) do
                ext._step_train_execution!(reference, nothing)
                backend._synchronize_context!(reference_graph.context)
            end
            @test Array(reference.train.output)≈first_images rtol=(T===Float32 ? 1e-5 : 1e-11)
            # Field bindings cannot drift silently into an existing capture.
            owner.train.workspace.wavefront.field=copy(field)
            @test_throws AlgorithmGraphError AlgorithmGraphs.step_graph_node!(owner)
            owner.train.workspace.wavefront.field=field
            AlgorithmGraphs.reset_graph_node!(owner)
            @test all(iszero,Array(owner.train.output))
            @test owner.train.workspace.wavefront.field===field
            backend._with_prepared_device_execution_context(candidate_graph.context) do
                recorded===nothing ? operation() : backend._launch_prepared_device_graph!(recorded,candidate_graph.context)
                backend._synchronize_context!(candidate_graph.context)
            end
            @test Array(owner.train.output)==first_images
        end
    end
end
