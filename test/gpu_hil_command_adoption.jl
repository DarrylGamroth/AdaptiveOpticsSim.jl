using Test
using AdaptiveOpticsSim
using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.Backends
import KernelAbstractions

function _gpu_hil_command_definition(BackendArray, commands)
    resolution = size(commands.uncompensated_opd, 1)
    coordinates = range(-1.0f0, 1.0f0; length=resolution)
    grid(f) = [f(x, y) for x in coordinates, y in coordinates]
    dm_basis = BackendArray(cat(grid((x, y) -> x), grid((x, y) -> y); dims=3))
    offload_basis = BackendArray(cat(
        grid(*), grid((x, y) -> x^2 - y^2), grid((x, y) -> x^2 + y^2); dims=3,
    ))
    pupil_support = BackendArray(fill(true, resolution, resolution))
    opd_schema = "test.hil.pupil-opd-m.f32/1"
    photon_rate_schema = "test.hil.photon-rate.f32/1"
    modal(name, count) = modal_opd_expansion_node(name;
        pupil_rows=resolution, pupil_columns=resolution, mode_count=count,
        coefficients_schema="test.hil.$name.coefficients-m.f32/1", opd_schema,
        basis_schema="test.hil.$name.basis.f32/1", pupil_support_schema="test.hil.support.bool/1")
    compose(name) = pupil_opd_composition_node(name; resolution,
        uncompensated_opd_schema=opd_schema, surface_opd_schema=opd_schema,
        pupil_opd_schema=opd_schema)
    return algorithm_graph((
        modal(:dm, length(commands.dm)),
        modal(:offload, length(commands.offload)),
        compose(:surface),
        compose(:pupil),
        shack_hartmann_rate_node(:shwfs; resolution, telescope_diameter_m=1,
            n_lenslets=4, n_pix_subap=8, pixel_scale_arcsec=0.5,
            source_wavelength_m=0.75e-6, source_photon_irradiance_m2_s=2e8,
            opd_schema, photon_rate_schema),
        ccd_detector_acquisition_node(:ccd; rows=32, columns=32, pixel_scale_arcsec=0.5,
            wavelength_m=0.75e-6, exposure_duration_s=0.001, quantum_efficiency=1,
            photon_noise=false, readout_noise=false, rng_seed=1, photon_rate_schema,
            frame_schema="test.hil.ccd-frame.f32/1"),
    ); name=:multi_command_hil,
        inputs=(
            graph_input(:dm, :dm => :coefficients, commands.dm),
            graph_input(:uncompensated_opd, :pupil => :uncompensated_opd, commands.uncompensated_opd),
            graph_input(:offload, :offload => :coefficients, commands.offload),
        ),
        outputs=(graph_output(:frame, :ccd => :frame),),
        links=(
            link(:dm => :opd, :surface => :uncompensated_opd),
            link(:offload => :opd, :surface => :surface_opd),
            link(:surface => :pupil_opd, :pupil => :surface_opd),
            link(:pupil => :pupil_opd, :shwfs => :opd),
            link(:shwfs => :photon_rate, :ccd => :photon_rate),
        ),
        parameters=(
            sparse_parameter(:dm => :basis, dm_basis),
            sparse_parameter(:dm => :pupil_support, pupil_support),
            sparse_parameter(:offload => :basis, offload_basis),
            sparse_parameter(:offload => :pupil_support, pupil_support),
        ),
    )
end

function _gpu_hil_reference_frame!(cpu, commands)
    for (name, command) in pairs(commands)
        copyto!(graph_input(cpu, name), command)
    end
    step_graph!(cpu)
    return copy(graph_output(cpu, Val(:frame)))
end

function _test_gpu_hil_frame(frame, expected)
    @test size(frame) == size(expected) == (32, 32)
    @test all(isapprox.(frame, expected; rtol=8.0f-5, atol=5.0f-5))
    @test all(>=(0.0f0), frame)
    electrons = sum(Float64, frame)
    @test electrons ≈ sum(Float64, expected) rtol=8eps(Float32)
    # The sampled 1 m pupil transmits 208 of its 16² cells. With unit QE,
    # irradiance × collecting area × exposure gives the total photoelectrons.
    @test electrons ≈ 2e8 * (208 / 16^2) * 0.001 rtol=8eps(Float32)
    return nothing
end

function _prepare_gpu_hil_command_boundary(BackendArray, initial, execution; kwargs...)
    commands = map(BackendArray, initial)
    definition = _gpu_hil_command_definition(BackendArray, commands)
    Backends.synchronize_backend!(Backends.execution_style(commands.dm))
    graph = prepare_algorithm_graph(definition; target=compute_device(commands.dm), execution)
    boundary = prepare_graph_hil_boundary(graph; command_input=keys(initial),
        frame_output=:frame, kwargs...)
    return graph, boundary
end

struct HILTestCopyFailure <: Exception end

mutable struct HILTestFailingDeviceCommand{T,N,A<:AbstractArray{T,N},M,S,Q} <: AbstractArray{T,N}
    const values::A
    const marker::M
    const current_stream::S
    const stream_done::Q
    enabled::Bool
    submitted_on_retained_stream::Bool
    pending_when_thrown::Bool
end

Base.size(command::HILTestFailingDeviceCommand) = size(command.values)

KernelAbstractions.@kernel function _gpu_hil_pending_marker!(marker, rounds)
    value = 0.0f0
    for _ in 1:rounds
        value = muladd(value, 0.999999f0, 0.000001f0)
    end
    marker[1] = value
end

function Backends._copy_prepared_device_buffer!(
    context::Backends._AbstractPreparedDeviceExecutionContext,
    destination::HILTestFailingDeviceCommand,
    source::Array,
)
    Backends._copy_prepared_device_buffer!(context, destination.values, source)
    if destination.enabled
        style = Backends.execution_style(destination.marker)
        Backends.launch_kernel_async!(
            style, _gpu_hil_pending_marker!, destination.marker, 100_000_000; ndrange=1,
        )
        destination.submitted_on_retained_stream = destination.current_stream() == context.stream
        destination.pending_when_thrown = !destination.stream_done(context.stream)
        throw(HILTestCopyFailure())
    end
    return destination
end

function run_gpu_hil_command_adoption(BackendArray, current_stream, stream_done)
    caller_stream = current_stream()
    coordinates = range(-1.0f0, 1.0f0; length=16)
    initial = (
        dm=Float32[0.2e-6, -0.1e-6],
        uncompensated_opd=[0.04f-6 * x * y for x in coordinates, y in coordinates],
        offload=Float32[0.05e-6, 0.07e-6, -0.03e-6],
    )
    adopted = (
        dm=Float32[-0.33e-6, 0.28e-6],
        uncompensated_opd=[0.27f-6 * (x^3 - y^3) for x in coordinates, y in coordinates],
        offload=Float32[0.31e-6, -0.22e-6, 0.11e-6],
    )
    cpu = prepare_algorithm_graph(_gpu_hil_command_definition(Array, map(copy, initial)))
    buffers = map(similar, initial)
    frame = fill(NaN32, 32, 32)
    graph, boundary = _prepare_gpu_hil_command_boundary(BackendArray, initial,
        CapturedGraphExecution(); command_buffer=buffers, frame_buffer=frame)
    commands = NamedTuple{keys(initial)}(map(name -> graph_input(graph, name), keys(initial)))
    initial_frame = _gpu_hil_reference_frame!(cpu, initial)
    adopted_frame = _gpu_hil_reference_frame!(cpu, adopted)

    @testset "GPU HIL complete command adoption" begin
        @test hil_command_buffer(boundary) === buffers
        @test hil_frame_buffer(boundary) === frame
        @test buffers == initial == map(Array, commands)
        @test all(iszero, frame)
        @test step_hil_frame!(boundary) == UInt64(1)
        _test_gpu_hil_frame(frame, initial_frame)

        map(copyto!, buffers, adopted)
        pending = hil_boundary_status(boundary)
        for invalid in (NaN32, Inf32, -Inf32)
            buffers.offload[end] = invalid
            @test_throws AlgorithmGraphError adopt_hil_command!(boundary, UInt64(1))
            @test hil_boundary_status(boundary) == pending
            @test map(Array, commands) == initial
        end
        resize!(buffers.offload, 2)
        @test_throws AlgorithmGraphError adopt_hil_command!(boundary, UInt64(1))
        @test hil_boundary_status(boundary) == pending
        @test map(Array, commands) == initial
        resize!(buffers.offload, length(adopted.offload))
        copyto!(buffers.offload, adopted.offload)
        @test adopt_hil_command!(boundary, UInt64(1)) == UInt64(1)
        # Return the complete host response buffers to the caller immediately.
        map(copyto!, buffers, initial)
        @test stream_done(graph.context.stream)
        @test current_stream() == caller_stream
        @test map(Array, commands) == adopted
        @test step_hil_frame!(boundary) == UInt64(2)
        _test_gpu_hil_frame(frame, adopted_frame)
        for name in keys(adopted)
            without_response = merge(adopted, NamedTuple{(name,)}((initial[name],)))
            @test !isapprox(adopted_frame, _gpu_hil_reference_frame!(cpu, without_response); rtol=0.01)
        end

        pending = hil_boundary_status(boundary)
        @test_throws AlgorithmGraphError adopt_hil_command!(boundary, UInt64(1))
        @test hil_boundary_status(boundary) == pending
        @test map(Array, commands) == adopted
        @test adopt_hil_command!(boundary, UInt64(2)) == UInt64(2)
        @test step_hil_frame!(boundary) == UInt64(3)
        _test_gpu_hil_frame(frame, initial_frame)
        @test reset_hil_boundary!(boundary) === boundary
    end

    @testset "GPU HIL failure during $(name) copy" for name in (:uncompensated_opd, :offload)
        marker = BackendArray(zeros(Float32, 1))
        fault = HILTestFailingDeviceCommand(commands[name], marker, current_stream, stream_done,
            true, false, false)
        # Inject at the same copy seam as normal adoption. The graph's exact
        # input bindings, retained context, and boundary state stay in use.
        failing = PreparedGraphHILBoundary(graph,
            merge(commands, NamedTuple{(name,)}((fault,))),
            boundary.frame_output, buffers, frame, boundary.initial_command, boundary.state)
        @test step_hil_frame!(failing) == UInt64(1)
        map(copyto!, buffers, adopted)
        failure = try
            adopt_hil_command!(failing, UInt64(1))
            nothing
        catch exception
            exception
        end
        done_on_return = stream_done(graph.context.stream)
        @test failure isa HILTestCopyFailure
        @test fault.submitted_on_retained_stream
        @test fault.pending_when_thrown
        @test done_on_return
        @test current_stream() == caller_stream
        @test only(Array(marker)) > 0.9f0
        copied = name === :offload ? adopted : merge(adopted, (offload=initial.offload,))
        @test map(Array, commands) == copied
        @test hil_boundary_status(failing) == (
            frame_sequence=UInt64(1), active_command_sequence=UInt64(0),
            command_response_required=true, failed=true,
        )
        _test_gpu_hil_frame(frame, initial_frame)
        @test_throws AlgorithmGraphError step_hil_frame!(failing)
        @test_throws AlgorithmGraphError adopt_hil_command!(failing, UInt64(1))
        @test_throws AlgorithmGraphError discard_hil_command!(failing, UInt64(1))

        fault.enabled = false
        @test reset_hil_boundary!(failing) === failing
        @test buffers == initial == map(Array, commands)
        @test all(iszero, frame)
        @test hil_boundary_status(failing) == (
            frame_sequence=UInt64(0), active_command_sequence=UInt64(0),
            command_response_required=false, failed=false,
        )
        @test step_hil_frame!(failing) == UInt64(1)
        _test_gpu_hil_frame(frame, initial_frame)
        @test adopt_hil_command!(failing, UInt64(1)) == UInt64(1)
        @test reset_hil_boundary!(failing) === failing
    end

    @testset "GPU HIL stream execution" begin
        stream_graph, stream_boundary = _prepare_gpu_hil_command_boundary(
            BackendArray, initial, StreamGraphExecution(),
        )
        @test step_hil_frame!(stream_boundary) == UInt64(1)
        _test_gpu_hil_frame(hil_frame_buffer(stream_boundary), initial_frame)
        stream_buffers = hil_command_buffer(stream_boundary)
        map(copyto!, stream_buffers, adopted)
        @test adopt_hil_command!(stream_boundary, UInt64(1)) == UInt64(1)
        map(copyto!, stream_buffers, initial)
        @test stream_done(stream_graph.context.stream)
        @test current_stream() == caller_stream
        @test step_hil_frame!(stream_boundary) == UInt64(2)
        _test_gpu_hil_frame(hil_frame_buffer(stream_boundary), adopted_frame)
    end

    @testset "GPU HIL prepared buffer copies" begin
        sources = (
            Float32[1.25, -2, 7.5],
            Float64[1 -2.5; nextfloat(2.0) 5; -3.125 4.5],
            zeros(Float64, 0, 2),
        )
        expected = map(copy, sources)
        destinations = map(similar, sources)
        device = map(BackendArray, map(buffer -> zeros(eltype(buffer), size(buffer)), sources))
        Backends.synchronize_backend!(Backends.execution_style(first(device)))
        AlgorithmGraphs._copy_hil_buffers!(graph, device, sources)
        foreach(buffer -> fill!(buffer, 0), sources)
        @test stream_done(graph.context.stream)
        AlgorithmGraphs._copy_hil_buffers!(graph, destinations, device)
        @test stream_done(graph.context.stream)
        @test destinations == expected
        @test current_stream() == caller_stream
        wrong_shape = fill(99.0, 2, 3)
        @test_throws AdaptiveOpticsSim.DimensionMismatchError AlgorithmGraphs._copy_hil_buffer!(
            graph, device[2], wrong_shape,
        )
        @test_throws AdaptiveOpticsSim.DimensionMismatchError AlgorithmGraphs._copy_hil_buffer!(
            graph, wrong_shape, device[2],
        )
        @test Array(device[2]) == expected[2]
        @test all(==(99.0), wrong_shape)
    end
    return nothing
end
