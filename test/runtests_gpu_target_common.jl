using Test
using AdaptiveOpticsSim
import AdaptiveOpticsCalibration
import KernelAbstractions
using AdaptiveOpticsSim.Optics
using AdaptiveOpticsSim.Backends
using AdaptiveOpticsSim.Detectors
using AdaptiveOpticsSim.Atmospheres
using AdaptiveOpticsSim.WavefrontSensors
using AdaptiveOpticsSim.Calibration
using AdaptiveOpticsSim.Tomography
using AdaptiveOpticsSim.AlgorithmGraphs
using FixedSizeArrays: FixedSizeVector
using LinearAlgebra
using Random
using Statistics
using TOML

const AOCPhaseRetrieval = AdaptiveOpticsCalibration.PhaseRetrieval

# Hardware targets exercise qualified-public and internal backend contracts in
# addition to the routine exported workflow.
for name in names(Backends; all=true)
    s = String(name)
    if Base.isidentifier(s) && !startswith(s, "#") &&
            !isdefined(@__MODULE__, name)
        @eval const $(name) = getfield(Backends, $(QuoteNode(name)))
    end
end

for name in names(Detectors; all=true)
    s = String(name)
    if Base.isidentifier(s) && !startswith(s, "#") &&
            !isdefined(@__MODULE__, name)
        @eval const $(name) = getfield(Detectors, $(QuoteNode(name)))
    end
end

for name in names(Atmospheres; all=true)
    s = String(name)
    if Base.isidentifier(s) && !startswith(s, "#") &&
            !isdefined(@__MODULE__, name)
        @eval const $(name) = getfield(Atmospheres, $(QuoteNode(name)))
    end
end

for name in names(WavefrontSensors; all=true)
    s = String(name)
    if Base.isidentifier(s) && !startswith(s, "#") &&
            !isdefined(@__MODULE__, name)
        @eval const $(name) =
            getfield(WavefrontSensors, $(QuoteNode(name)))
    end
end

include("backend_optional_common.jl")
include("default_streams.jl")
include("detector_adc.jl")
include("layered_fresnel.jl")
include("optical_train_graph.jl")
include("shack_hartmann_fourier.jl")
include("lift_convolution.jl")
include("grouped_sources.jl")
include("pyramid_reuse.jl")
include("opd_composition.jl")
include("bi_o_edge_modulation.jl")
include("physical_replay.jl")
include(normpath(joinpath(@__DIR__, "..", "benchmarks", "support", "revolt_like_hil_common.jl")))
include(normpath(joinpath(@__DIR__, "..", "scripts", "gpu_builder_contract.jl")))

BLAS.set_num_threads(1)
Backends.set_fft_provider_threads!(1)

graph_rng_device_resident(::Type{Backends.CUDABackendTag}) = true
graph_rng_device_resident(::Type{Backends.AMDGPUBackendTag}) = true

# Native captured execution uses a blocking stream completion path on both
# backends. A warmed complete graph step must therefore allocate no Julia heap
# storage; preparation, compilation, capture, and exceptional paths remain
# outside this steady-state gate.
captured_graph_step_allocation_budget(::Type{Backends.CUDABackendTag}) = 0
captured_graph_step_allocation_budget(::Type{Backends.AMDGPUBackendTag}) = 0

function run_graph_rng_capture_replay(
    ::Type{B},
) where {B<:Backends.AbstractGPUBackendTag}
    BackendArray = Backends.gpu_backend_array_type(B)
    output = BackendArray(zeros(Float32, 256))
    poisson_output = BackendArray(fill(8.0f0, 256))
    target = compute_device(output)
    context = Backends._prepare_device_execution_context(target)
    rng = Backends._prepare_graph_rng(target, UInt64(0x5eed))
    style = Backends.execution_style(output)

    @testset "Rare photon and device draw reset ($T)" for (T, tiny) in
            ((Float32, 1f-8), (Float64, 1e-17))
        # Inverting SplitMix64 gives first-pixel uniform 64 / 2^64 on draw one.
        seed = 0xce9a56812d0e1f93
        rare = Backends._prepare_graph_rng(target, seed)
        rates = T[tiny, 0, prevfloat(T(30)), 30, nextfloat(T(30))]
        samples = BackendArray(rates)
        Backends.poisson_noise!(rare, samples)
        first_frame = Array(samples)
        @test first_frame[1:2] == T[1, 0]
        @test all(x -> x >= 0 && isinteger(x), first_frame)
        @test only(Array(rare.state.draw_sequence)) == 1
        Backends._reset_graph_rng!(rare, seed)
        copyto!(samples, rates)
        Backends.poisson_noise!(rare, samples)
        @test Array(samples) == first_frame
    end

    Backends._with_prepared_device_execution_context(context) do
        # Compile every stochastic kernel before native command-graph capture
        # begins. Both kernels consume the same device-resident draw sequence.
        Backends.randn_backend_async!(style, rng, output)
        Backends.poisson_noise_async!(style, rng, poisson_output)
        Backends._synchronize_context!(context)
        Backends._reset_graph_rng!(rng, UInt64(0x5eed))
        Backends._synchronize_context!(context)

        captured = Backends._capture_prepared_device_graph(context) do
            Backends.randn_backend_async!(style, rng, output)
            Backends.poisson_noise_async!(style, rng, poisson_output)
        end

        fill!(poisson_output, 8.0f0)
        Backends._launch_prepared_device_graph!(captured, context)
        Backends._synchronize_context!(context)
        first_draw = Array(output)
        first_poisson_draw = Array(poisson_output)
        @test all(x -> x >= 0 && isinteger(x), first_poisson_draw)

        fill!(poisson_output, 8.0f0)
        Backends._launch_prepared_device_graph!(captured, context)
        Backends._synchronize_context!(context)
        second_draw = Array(output)
        second_poisson_draw = Array(poisson_output)
        @test second_draw != first_draw
        @test second_poisson_draw != first_poisson_draw

        Backends._reset_graph_rng!(rng, UInt64(0x5eed))
        Backends._synchronize_context!(context)
        fill!(poisson_output, 8.0f0)
        Backends._launch_prepared_device_graph!(captured, context)
        Backends._synchronize_context!(context)
        @test Array(output) == first_draw
        @test Array(poisson_output) == first_poisson_draw
    end
    return nothing
end

function require_backend_target!(::Type{B}) where {B<:Backends.AbstractGPUBackendTag}
    pkg = backend_package_name(B)
    pkg_path = Base.find_package(pkg)
    pkg_path === nothing && error("$(backend_label(B)) target requires $(pkg).jl in the active environment")
    backend_preloaded(B) || error("$(backend_label(B)) target requires $(pkg).jl to be imported before AdaptiveOpticsSim; use its dedicated test entry point")
    backend_functional(B) || error("$(backend_label(B)) target requires a functional backend/device on this host")
    Backends.disable_scalar_backend!(B)
    return nothing
end

grouped_allocation_stats(::Type{Backends.CUDABackendTag}) = CUDA.CUDACore.alloc_stats
grouped_allocation_stats(::Type{Backends.AMDGPUBackendTag}) = AMDGPU.alloc_stats

function run_gpu_backend_target(::Type{B}) where {B<:Backends.AbstractGPUBackendTag}
    require_backend_target!(B)
    @testset "$(backend_label(B)) hardware target" begin
        run_captured_coordinate_gaussian_graph_execution_smoke(B)
        run_captured_graph_execution_smoke(B)
        run_dependency_ordered_graph_execution_smoke(B)
        run_captured_atmosphere_replay_smoke(B)
        test_atmosphere_stream(backend_selector(B))
        layered_fresnel_checks(Backends.gpu_backend_array_type(B))
        layered_graph_checks(Backends.gpu_backend_array_type(B))
        test_optical_train_graph(backend_selector(B))
        run_captured_wfs_replay_smoke(B)
        check_pyramid_reuse(Backends.gpu_backend_array_type(B))
        check_opd_composition(Backends.gpu_backend_array_type(B))
        # CUDA synchronization also frees resources retired by earlier fixtures.
        # Drain them before the Bi-O-edge graph lifetime and allocation checks.
        if B === Backends.CUDABackendTag
            CUDA.reclaim()
        end
        check_edge_modulation(backend_selector(B), grouped_allocation_stats(B))
        test_grouped_sources(backend_selector(B), grouped_allocation_stats(B))
        run_pyramid_fft_checks(Backends.gpu_backend_array_type(B))
        run_shack_hartmann_sampling_parity(B)
        test_sh_fourier_sampling(Backends.gpu_backend_array_type(B))
        test_lift_convolution(Backends.gpu_backend_array_type(B), backend_selector(B))
        test_physical_replay(Backends.gpu_backend_array_type(B))
        test_wfs_fft_range(Backends.gpu_backend_array_type(B))
        run_captured_detector_replay_smoke(B)
        run_constant_poisson_frame_checks(Backends.gpu_backend_array_type(B))
        run_emccd_multiplication_checks(Backends.gpu_backend_array_type(B))
        run_algorithm_graph_backend_smoke(B)
        run_grouped_graph_execution_smoke(B)
        run_graph_rng_capture_replay(B)
        run_optional_backend_smoke(B)
        run_gpu_builder_smoke(B)
        run_revolt_like_hil_backend_smoke(B)
    end
    return nothing
end

function _grouped_modal_opd_definition(
    coefficients_a,
    coefficients_b,
    basis,
    pupil_support,
)
    coefficient_schema = "test.graph.grouped-modal-coefficients.f32/1"
    opd_schema = "test.graph.grouped-opd.f32/1"
    expansion(name) = modal_opd_expansion_node(
        name;
        pupil_rows=2,
        pupil_columns=2,
        mode_count=2,
        coefficients_schema=coefficient_schema,
        opd_schema,
        basis_schema="test.graph.grouped-modal-basis.f32/1",
        pupil_support_schema="test.graph.grouped-pupil-support.bool/1",
    )
    compose(name) = pupil_opd_composition_node(name; resolution=2,
        uncompensated_opd_schema=opd_schema, surface_opd_schema=opd_schema,
        pupil_opd_schema=opd_schema)
    initial = similar(pupil_support, Float32)
    fill!(initial, 0.0f0)
    return algorithm_graph(
        (
            expansion(:modal_a),
            expansion(:modal_b),
            compose(:sum),
            compose(:first),
            compose(:second),
        );
        name=:gpu_grouped_modal_opd,
        inputs=(
            graph_input(
                :coefficients_a,
                :modal_a => :coefficients,
                coefficients_a,
            ),
            graph_input(
                :coefficients_b,
                :modal_b => :coefficients,
                coefficients_b,
            ),
        ),
        outputs=(
            graph_output(:opd_a, :first => :pupil_opd),
            graph_output(:opd_b, :second => :pupil_opd),
        ),
        links=(
            link(:modal_a => :opd, :sum => :uncompensated_opd),
            link(:modal_b => :opd, :sum => :surface_opd),
            link(:sum => :pupil_opd, :first => :uncompensated_opd),
            link(:modal_a => :opd, :first => :surface_opd),
            link(:sum => :pupil_opd, :second => :uncompensated_opd),
        ),
        delayed_links=(delayed_link(:second => :pupil_opd, :second => :surface_opd, initial),),
        parameters=(
            sparse_parameter(:modal_a => :basis, basis),
            sparse_parameter(:modal_a => :pupil_support, pupil_support),
            sparse_parameter(:modal_b => :basis, basis),
            sparse_parameter(:modal_b => :pupil_support, pupil_support),
        ),
    )
end

function _grouped_step_host_bytes(graph, count)
    return @allocated for _ in 1:count
        step_graph!(graph)
    end
end

function run_grouped_graph_execution_smoke(
    ::Type{B},
) where {B<:Backends.AbstractGPUBackendTag}
    BackendArray = Backends.gpu_backend_array_type(B)
    grouped_coefficients_a = BackendArray(Float32[1, 2])
    grouped_coefficients_b = BackendArray(Float32[3, 4])
    stream_coefficients_a = BackendArray(Float32[1, 2])
    stream_coefficients_b = BackendArray(Float32[3, 4])
    basis_host = zeros(Float32, 2, 2, 2)
    fill!(@view(basis_host[:, :, 1]), 1.0f0)
    fill!(@view(basis_host[:, :, 2]), 2.0f0)
    basis = BackendArray(basis_host)
    pupil_support = BackendArray(Bool[true false; true true])
    target = compute_device(grouped_coefficients_a)
    grouped_definition = _grouped_modal_opd_definition(
        grouped_coefficients_a,
        grouped_coefficients_b,
        basis,
        pupil_support,
    )
    stream_definition = _grouped_modal_opd_definition(
        stream_coefficients_a,
        stream_coefficients_b,
        basis,
        pupil_support,
    )
    Backends.synchronize_backend!(Backends.execution_style(grouped_coefficients_a))
    policy = GroupedStreamGraphExecution((:modal_a, :modal_b), (:sum,), (:first, :second))
    grouped_graph = prepare_algorithm_graph(
        grouped_definition;
        target,
        execution=policy,
    )
    stream_graph = prepare_algorithm_graph(stream_definition; target)

    @test graph_execution_policy(grouped_graph) === policy
    @test length(grouped_graph.execution.contexts) == 2
    @test getfield(grouped_graph.execution.contexts[1], :stream) !==
        getfield(grouped_graph.execution.contexts[2], :stream)
    ticket = @inferred step_graph_async!(grouped_graph)
    @test @inferred(wait_graph_step!(ticket)) === grouped_graph
    delayed = only(grouped_graph.state.delayed_values)
    @test Array(delayed) == Array(graph_output(grouped_graph, Val(:opd_b)))
    step_graph!(stream_graph)
    @test Array(graph_output(grouped_graph, Val(:opd_a))) ≈
        Array(graph_output(stream_graph, Val(:opd_a)))
    @test Array(graph_output(grouped_graph, Val(:opd_b))) ≈
        Array(graph_output(stream_graph, Val(:opd_b)))

    copyto!(grouped_coefficients_a, Float32[-2, 1])
    next_coefficients_b = BackendArray(Float32[4, -3])
    copyto!(stream_coefficients_a, Float32[-2, 1])
    copyto!(stream_coefficients_b, Float32[4, -3])
    Backends.synchronize_backend!(
        Backends.execution_style(grouped_coefficients_a),
    )
    # The copy runs on the primary stream. The first group's secondary lane
    # consumes it without an intervening host wait.
    AlgorithmGraphs.copyto_graph_input!(grouped_graph, :coefficients_b, next_coefficients_b)
    step_graph!(grouped_graph)
    step_graph!(stream_graph)
    @test Array(graph_output(grouped_graph, Val(:opd_a))) ≈
        Array(graph_output(stream_graph, Val(:opd_a)))
    @test Array(graph_output(grouped_graph, Val(:opd_b))) ≈
        Array(graph_output(stream_graph, Val(:opd_b)))

    reset_graph!(grouped_graph)
    reset_graph!(stream_graph)
    @test all(iszero, Array(delayed))
    step_graph!(grouped_graph)
    step_graph!(stream_graph)
    @test Array(graph_output(grouped_graph, Val(:opd_a))) ≈
        Array(graph_output(stream_graph, Val(:opd_a)))
    @test Array(graph_output(grouped_graph, Val(:opd_b))) ≈
        Array(graph_output(stream_graph, Val(:opd_b)))
    # Measure complete public steps, including the secondary lane's delayed
    # publication and the primary stream's completion.
    _grouped_step_host_bytes(grouped_graph, 20)
    @test _grouped_step_host_bytes(grouped_graph, 256) == 0
    # With fixed coefficients the feedback adds one copy of the first
    # post-reset frame per step. Its values are exactly representable here.
    feedback = Array(delayed)
    @test feedback == (1 + 20 + 256) .* Array(graph_output(stream_graph, Val(:opd_b)))
    @test feedback == Array(graph_output(grouped_graph, Val(:opd_b)))
    return nothing
end

function _coordinate_gaussian_capture_definition(command, coordinates)
    uncompensated = similar(command, Float32, 16, 16)
    fill!(uncompensated, 0.0f0)
    command_schema = "test.graph.coordinate-command.f32/1"
    surface_schema = "test.graph.coordinate-surface.f32/1"
    pupil_schema = "test.graph.coordinate-pupil-opd.f32/1"
    return algorithm_graph(
        (
            gaussian_mirror_node(
                :dm;
                resolution=16,
                telescope_diameter_m=1.22,
                actuator_count=length(command),
                influence_width=0.2f0,
                pdm_command_schema=command_schema,
                surface_opd_schema=surface_schema,
                actuator_coordinates_schema=
                    "test.graph.coordinate-actuator-coordinates.f32/1",
            ),
            pupil_opd_composition_node(
                :compose;
                resolution=16,
                uncompensated_opd_schema=
                    "test.graph.coordinate-uncompensated.f32/1",
                surface_opd_schema=surface_schema,
                pupil_opd_schema=pupil_schema,
            ),
        );
        name=:captured_coordinate_gaussian_dm,
        inputs=(
            graph_input(:command, :dm => :pdm_command, command),
            graph_input(
                :uncompensated,
                :compose => :uncompensated_opd,
                uncompensated,
            ),
        ),
        outputs=(
            graph_output(:surface, :dm => :surface_opd),
            graph_output(:pupil_opd, :compose => :pupil_opd),
        ),
        links=(link(:dm => :surface_opd, :compose => :surface_opd),),
        parameters=(sparse_parameter(
            :dm => :actuator_coordinates,
            coordinates,
        ),),
    )
end

function run_captured_coordinate_gaussian_graph_execution_smoke(
    ::Type{B},
) where {B<:Backends.AbstractGPUBackendTag}
    BackendArray = Backends.gpu_backend_array_type(B)
    first_command = Float32[2, -1, 0.5, 1.5, -0.25] .* 1.0f-8
    second_command = Float32[-1, 2, -0.5, 0.25, 1] .* 1.0f-8
    coordinates_host = Float32[
        -0.47 -0.13 0.08 0.31 0.44
        -0.36 0.27 -0.09 0.41 -0.22
    ]
    stream_command = BackendArray(first_command)
    captured_command = BackendArray(first_command)
    stream_coordinates = BackendArray(coordinates_host)
    captured_coordinates = BackendArray(coordinates_host)
    stream_graph = prepare_algorithm_graph(
        _coordinate_gaussian_capture_definition(
            stream_command,
            stream_coordinates,
        );
        target=compute_device(stream_command),
        execution=StreamGraphExecution(),
    )
    captured_graph = prepare_algorithm_graph(
        _coordinate_gaussian_capture_definition(
            captured_command,
            captured_coordinates,
        );
        target=compute_device(captured_command),
        execution=CapturedGraphExecution(),
    )
    owner = AlgorithmGraphs.prepared_graph_node(captured_graph, Val(:dm))
    @test AlgorithmGraphs.graph_node_capture_capability(owner) isa
        AlgorithmGraphs.GraphNodeCaptureSafe
    @test captured_graph_node_count(captured_graph) == 2

    step_graph!(stream_graph)
    step_graph!(captured_graph)
    first_surface = Array(graph_output(captured_graph, Val(:surface)))
    @test !all(iszero, first_surface)
    @test first_surface ≈
        Array(graph_output(stream_graph, Val(:surface))) rtol = 2.0f-5 atol = 1.0f-12
    @test Array(graph_output(captured_graph, Val(:pupil_opd))) ==
        first_surface

    copyto!(stream_command, second_command)
    copyto!(captured_command, second_command)
    Backends.synchronize_backend!(Backends.execution_style(stream_command))
    step_graph!(stream_graph)
    step_graph!(captured_graph)
    second_surface = Array(graph_output(captured_graph, Val(:surface)))
    @test second_surface != first_surface
    @test second_surface ≈
        Array(graph_output(stream_graph, Val(:surface))) rtol = 2.0f-5 atol = 1.0f-12
    step_graph!(captured_graph)
    @test (@allocated step_graph!(captured_graph)) <=
        captured_graph_step_allocation_budget(B)

    reset_graph!(stream_graph)
    reset_graph!(captured_graph)
    @test all(iszero, Array(graph_output(captured_graph, Val(:surface))))
    step_graph!(stream_graph)
    step_graph!(captured_graph)
    @test Array(graph_output(captured_graph, Val(:surface))) ≈
        Array(graph_output(stream_graph, Val(:surface))) rtol = 2.0f-5 atol = 1.0f-12
    return nothing
end

function _compare_captured_detector_replay!(definition, target)
    stream_graph = prepare_algorithm_graph(
        definition;
        target,
        execution=StreamGraphExecution(),
    )
    captured_graph = prepare_algorithm_graph(
        definition;
        target,
        execution=CapturedGraphExecution(),
    )
    @test captured_graph_node_count(captured_graph) == 1

    owner = AlgorithmGraphs.prepared_graph_node(stream_graph, Val(:detector))
    prepared, output = owner.prepared, owner.output
    supports = Detectors._supports_enqueued_detector_acquisition
    @test supports(prepared, owner.rng, output)
    @test !supports(prepared, MersenneTwister(8), output)
    @test !supports(prepared, owner.rng, Array(output))
    host_counter = Backends._PreparedCounterRNG(owner.rng.plan,
        Backends._CounterRandomState(UInt64[0]))
    @test !supports(prepared, host_counter, output)
    det = prepared.detector
    if det.params.sensor isa CMOSSensor
        scratch = det.workspace.noise_buffer
        try
            det.workspace.noise_buffer = similar(scratch, 1, 1)
            @test !supports(prepared, owner.rng, output)
        finally
            det.workspace.noise_buffer = scratch
        end
    end

    first_frame = nothing
    for frame_index in 1:2
        step_graph!(stream_graph)
        step_graph!(captured_graph)
        stream_frame = Array(graph_output(stream_graph, Val(:frame)))
        captured_frame = Array(graph_output(captured_graph, Val(:frame)))
        if det.params.bits === nothing
            @test captured_frame ≈ stream_frame rtol = 2.0f-5 atol = 1.0f-6
        else
            @test all(isinteger, stream_frame)
            @test captured_frame == stream_frame
        end
        if frame_index == 1
            first_frame = captured_frame
        else
            @test captured_frame != first_frame
        end
    end

    reset_graph!(stream_graph)
    reset_graph!(captured_graph)
    step_graph!(stream_graph)
    step_graph!(captured_graph)
    replayed_frame = Array(graph_output(captured_graph, Val(:frame)))
    @test replayed_frame ≈
        Array(graph_output(stream_graph, Val(:frame))) rtol = 2.0f-5 atol = 1.0f-6
    @test replayed_frame == first_frame
    return nothing
end

function test_detector_stage_storage(backend, BackendArray)
    det = Detector(; noise=NoiseNone(), bits=8, full_well=255, exposure_duration=1,
        qe=1, sensor=CMOSSensor(; T=Float32), response_model=NullFrameResponse(),
        T=Float32, backend)
    rate = Float32[0 0.5 1.5; 2.5 255 270]
    input = BackendArray(rate)
    capture!(det, input)
    fill!(det.workspace.noise_buffer_host, NaN32)
    fill!(det.workspace.output_buffer_host, 99)
    @test Array(capture!(det, input)) == UInt8[0 0 2; 2 255 255]
    @test all(isnan, det.workspace.noise_buffer_host)
    @test all(==(99), det.workspace.output_buffer_host)

    seed = UInt64(0x27)
    for dims in ((3, 5), (2, 3, 5))
        samples = BackendArray(fill(13f0, dims))
        reference = copy(samples)
        target = compute_device(samples)
        rng = Backends._prepare_counter_rng(target, seed)
        expected = Backends._prepare_counter_rng(target, seed)
        host = Detectors._host_noise_buffer!(det, samples)
        fill!(host, NaN32)
        Detectors.poisson_noise_frame!(det, rng, samples)
        Backends.poisson_noise!(expected, reference)
        @test Array(samples) == Array(reference)
        fill!(samples, NaN32)
        Detectors.randn_frame_noise!(det, rng, samples)
        Backends.randn_backend!(expected, reference)
        @test Array(samples) == Array(reference)
        @test only(Array(rng.state.draw_sequence)) == 2
        @test all(isnan, host)
        @test Detectors._host_noise_buffer!(det, samples) === host
    end
end

function run_constant_poisson_frame_checks(BackendArray)
    seed = UInt64(0x1812)
    @testset "Float16 photon noise uses Float32 sampling" begin
        rates = Float16[0, nextfloat(Float16(0)), 12, 17, 18, 25, 29, 30]
        input = repeat(reshape(rates, 1, :), 8192, 1)
        samples = BackendArray(input)
        reference = BackendArray(Float32.(input))
        target = compute_device(samples)
        rng = Backends._prepare_graph_rng(target, seed)
        baseline = Backends._prepare_graph_rng(target, seed)
        Backends.poisson_noise!(rng, samples)
        Backends.poisson_noise!(baseline, reference)
        frame = Array(samples)
        @test frame == Array(reference)
        @test abs(mean(Float64, view(frame, :, 6)) - 25) < 6sqrt(25 / size(frame, 1))
        @test only(Array(rng.state.draw_sequence)) == 1
        Backends._reset_graph_rng!(rng, seed)
        copyto!(samples, input)
        Backends.poisson_noise!(rng, samples)
        @test Array(samples) == frame
    end
    @testset "Seeded Poisson frame ($T, $sensor, dark=$dark, sensor rate=$sensor_rate)" for
            T in (Float32, Float64), sensor in (:emccd, :ingaas),
            dark in (0, 1.75), sensor_rate in (0, 32)
        # Unity gain, QE and exposure leave the fractional input plus the two
        # Poisson samples. The active rates exercise both sampler branches.
        input = reshape(T.(1:85) ./ 8, 5, 17)
        rate = BackendArray(input)
        config = (; rows=5, columns=17, exposure_duration_s=1,
            quantum_efficiency=1, photon_noise=false, dark_current_e_per_pixel_s=dark,
            rng_seed=seed, T, photon_rate_schema="test.poisson.rate/1", frame_schema="test.poisson.frame/1")
        node = if sensor === :emccd
            emccd_acquisition_node(:detector; config..., normalized_pupil_sampling=0.125,
                wavelength_m=0.55e-6, clock_induced_charge_e_per_pixel_frame=sensor_rate)
        else
            ingaas_acquisition_node(:detector; config..., pixel_sampling_m=(12e-6, 14e-6),
                spectral_channel=:infrared, glow_e_per_pixel_s=sensor_rate)
        end
        definition = algorithm_graph((node,); name=:poisson_frame,
            inputs=(graph_input(:rate, :detector => :photon_rate, rate),),
            outputs=(graph_output(:frame, :detector => :frame),))
        target = compute_device(rate)
        graph = prepare_algorithm_graph(definition; target, execution=CapturedGraphExecution())
        rng = AlgorithmGraphs.prepared_graph_node(graph, Val(:detector)).rng
        reference_rng = Backends._prepare_counter_rng(target, seed)
        style = Backends.execution_style(rate)
        samples = similar(rate)
        next_draw = similar(rate)
        for pass in 1:2
            if pass == 2
                reset_graph!(graph)
                Backends._reset_graph_rng!(reference_rng, seed)
                @test all(iszero, Array(graph_output(graph, Val(:frame))))
                @test only(Array(rng.state.draw_sequence)) == 0
            end
            for step in 1:2
                step_graph!(graph)
                expected = copy(input)
                for mean in (dark, sensor_rate)
                    iszero(mean) && continue
                    fill!(samples, T(mean))
                    Backends.poisson_noise_async!(style, reference_rng, samples)
                    expected .+= Array(samples)
                end
                @test Array(graph_output(graph, Val(:frame))) == expected
                @test only(Array(rng.state.draw_sequence)) == step * ((dark > 0) + (sensor_rate > 0))
            end
            Backends.randn_backend_async!(style, rng, next_draw)
            Backends.randn_backend_async!(style, reference_rng, samples)
            @test Array(next_draw) == Array(samples)
        end
    end
end

function run_emccd_multiplication_checks(BackendArray)
    seed = UInt64(0x1813)
    @testset "Seeded EM register ($T)" for T in (Float32, Float64)
        input = reshape(T.(0:84) ./ 32, 5, 17)
        rate = BackendArray(input)
        node = emccd_acquisition_node(:detector; rows=5, columns=17,
            normalized_pupil_sampling=0.125, wavelength_m=0.55e-6, exposure_duration_s=1,
            quantum_efficiency=1, photon_noise=false, gain=4, excess_noise_factor=1.25,
            rng_seed=seed, T, photon_rate_schema="test.em.rate/1", frame_schema="test.em.frame/1")
        definition = algorithm_graph((node,); name=:em_register,
            inputs=(graph_input(:rate, :detector => :photon_rate, rate),),
            outputs=(graph_output(:frame, :detector => :frame),))
        target = compute_device(rate)
        graph = prepare_algorithm_graph(definition; target, execution=CapturedGraphExecution())
        rng = AlgorithmGraphs.prepared_graph_node(graph, Val(:detector)).rng
        style = Backends.execution_style(rate)
        samples, next_draw = similar(rate), similar(rate)
        # Compare to a separate normal draw. √(1.25² - 1) = 0.75 exactly.
        for pass in 1:2
            pass == 2 && reset_graph!(graph)
            reference = Backends._prepare_counter_rng(target, seed)
            for step in 1:2
                step_graph!(graph)
                Backends.randn_backend_async!(style, reference, samples)
                noise = Array(samples)
                expected = @. 4 * max(input + T(0.75) * sqrt(input) * noise, zero(T))
                @test Array(graph_output(graph, Val(:frame))) ≈ expected rtol = 8eps(T)
                @test only(Array(rng.state.draw_sequence)) == step
            end
            Backends.randn_backend_async!(style, rng, next_draw)
            Backends.randn_backend_async!(style, reference, samples)
            @test Array(next_draw) == Array(samples)
        end
    end
end

function run_captured_detector_replay_smoke(
    ::Type{B},
) where {B<:Backends.AbstractGPUBackendTag}
    BackendArray = Backends.gpu_backend_array_type(B)
    target = compute_device(BackendArray(zeros(Float32, 1)))

    check_detector_adc(BackendArray, StreamGraphExecution())
    check_detector_adc(BackendArray, CapturedGraphExecution())
    ccd_rate = BackendArray(fill(1_000.0f0, 8, 8))
    ccd_definition = algorithm_graph(
        (
            ccd_acquisition_node(
                :detector;
                rows=8,
                columns=8,
                pixel_scale_arcsec=0.1,
                wavelength_m=0.75e-6,
                exposure_duration_s=0.01,
                quantum_efficiency=0.5,
                readout_noise_e=2.0,
                photon_noise=true,
                readout_noise=true,
                rng_seed=0x1810,
                photon_rate_schema="test.graph.captured-rate.f32/1",
                frame_schema="test.graph.captured-frame.f32/1",
            ),
        );
        name=:captured_ccd_acquisition,
        inputs=(graph_input(
            :rate,
            :detector => :photon_rate,
            ccd_rate,
        ),),
        outputs=(graph_output(:frame, :detector => :frame),),
    )
    _compare_captured_detector_replay!(ccd_definition, target)

    cmos_rate = BackendArray(fill(200_000.0f0, 8, 8))
    cmos_definition = algorithm_graph(
        (
            cmos_acquisition_node(
                :detector;
                rows=8,
                columns=8,
                pixel_scale_arcsec=0.697,
                wavelength_m=0.8e-6,
                exposure_duration_s=0.001896,
                quantum_efficiency=0.27,
                gain=15.848931924611133,
                dark_current_e_per_pixel_s=0.96,
                bits=12,
                full_well_e=94_000,
                photon_noise=true,
                readout_noise=true,
                readout_noise_e=2.33,
                column_readout_noise_e=0.25,
                row_readout_noise_e=0.5,
                rng_seed=0x1811,
                photon_rate_schema="test.graph.captured-rate.f32/1",
                frame_schema="test.graph.captured-frame.f32/1",
            ),
        );
        name=:captured_cmos_acquisition,
        inputs=(graph_input(
            :rate,
            :detector => :photon_rate,
            cmos_rate,
        ),),
        outputs=(graph_output(:frame, :detector => :frame),),
    )
    _compare_captured_detector_replay!(cmos_definition, target)

    emccd_rate = BackendArray(fill(4_000.0f0, 8, 8))
    emccd_definition = algorithm_graph(
        (
            emccd_acquisition_node(
                :detector;
                rows=8,
                columns=8,
                normalized_pupil_sampling=0.125,
                wavelength_m=0.55e-6,
                exposure_duration_s=0.002,
                quantum_efficiency=0.95,
                gain=4,
                dark_current_e_per_pixel_s=20,
                bits=14,
                full_well_e=16_000,
                photon_noise=true,
                readout_noise=true,
                readout_noise_e=1,
                excess_noise_factor=1.4,
                clock_induced_charge_e_per_pixel_frame=0.1,
                rng_seed=0x1812,
                photon_rate_schema="test.graph.captured-rate.f32/1",
                frame_schema="test.graph.captured-frame.f32/1",
            ),
        );
        name=:captured_emccd_acquisition,
        inputs=(graph_input(
            :rate,
            :detector => :photon_rate,
            emccd_rate,
        ),),
        outputs=(graph_output(:frame, :detector => :frame),),
    )
    _compare_captured_detector_replay!(emccd_definition, target)
    return nothing
end

function _set_captured_wfs_opd!(opd, values)
    copyto!(opd, values)
    Backends.synchronize_backend!(Backends.execution_style(opd))
    return opd
end

function _compare_captured_wfs_frame!(
    stream_graph,
    captured_graph,
    output_name::Val,
)
    step_graph!(stream_graph)
    step_graph!(captured_graph)
    stream_frame = Array(graph_output(stream_graph, output_name))
    captured_frame = Array(graph_output(captured_graph, output_name))
    @test captured_frame ≈ stream_frame rtol = 3.0f-4 atol = 1.0f-8
    return captured_frame
end

# Bounded parity qualification for the centered fractional detector sampler.
function run_shack_hartmann_sampling_parity(
    ::Type{B},
) where {B<:Backends.AbstractGPUBackendTag}
    BackendArray = Backends.gpu_backend_array_type(B)
    for resolution in (15, 16), scale in (0.937, 0.697, 1e25),
            half_pixel_shift in (false, true)
        scale > 1 && half_pixel_shift && continue
        cpu_opd = zeros(Float32, resolution, resolution)
        gpu_opd = BackendArray(cpu_opd)
        target = compute_device(gpu_opd)
        node = shack_hartmann_rate_node(:shwfs;
            resolution, telescope_diameter_m=1.22 / 16,
            n_lenslets=1, n_pix_subap=22, diffraction_padding=3,
            pixel_scale_arcsec=scale, half_pixel_shift,
            source_wavelength_m=0.8e-6,
            source_photon_irradiance_m2_s=10.0,
            opd_schema="test.sh-sampling.opd.f32/1",
            photon_rate_schema="test.sh-sampling.rate.f32/1")
        definition(opd) = algorithm_graph((node,);
            name=:sh_sampling,
            inputs=(graph_input(:opd, :shwfs => :opd, opd),),
            outputs=(graph_output(:rate, :shwfs => :photon_rate),))
        cpu = prepare_algorithm_graph(definition(cpu_opd))
        stream = prepare_algorithm_graph(definition(gpu_opd);
            target, execution=StreamGraphExecution())
        captured = prepare_algorithm_graph(definition(gpu_opd);
            target, execution=CapturedGraphExecution())
        @test captured_graph_node_count(captured) == 1
        owner = AlgorithmGraphs.prepared_graph_node(cpu, Val(:shwfs))
        @test owner.prepared.output.metadata.sampling[1] ≈
            Float32(scale / (180 * 3600 / π)) rtol=2eps(Float32)
        for tilt in (0.0f0, 0.007f0, -0.011f0)
            cpu_opd .= Float32[0.8f-6 * tilt * (i - 2j)
                for i in 1:resolution, j in 1:resolution]
            _set_captured_wfs_opd!(gpu_opd, cpu_opd)
            step_graph!(cpu)
            step_graph!(stream)
            step_graph!(captured)
            expected = Array(graph_output(cpu, Val(:rate)))
            streamed = Array(graph_output(stream, Val(:rate)))
            replayed = Array(graph_output(captured, Val(:rate)))
            @test streamed ≈ expected rtol=8.0f-5 atol=2.0f-9
            @test replayed ≈ expected rtol=8.0f-5 atol=2.0f-9
            @test replayed ≈ streamed rtol=3.0f-5 atol=2.0f-9
            @test sum(replayed) ≈ sum(expected) rtol=3.0f-6
            if iszero(tilt) && !half_pixel_shift
                coordinates = Float32.(1:22) .- 11.5f0
                centroid = dot(vec(sum(replayed; dims=2)), coordinates) / sum(replayed)
                @test abs(centroid) < 1.0f-4
            end
        end
        step_graph!(captured)
        @test @allocated(step_graph!(captured)) <=
            captured_graph_step_allocation_budget(B)
    end
    return nothing
end

function run_pyramid_fft_checks(BackendArray)
    rng = Xoshiro(0x94e7)
    @testset "Pyramid masked FFT ($n)" for n in (35, 480, 512)
        input = randn(rng, ComplexF32, n, n, 2)
        # An asymmetric complex mask distinguishes transpose from adjoint.
        mask = cispi.(rand(rng, Float32, n, n))
        expected = Backends.bfft(Backends.fft(input, (1, 2)) .* mask, (1, 2))
        stack = BackendArray(input)
        style = Backends.execution_style(stack)
        # Exercise partial tiles even when the device selects native 2-D plans.
        plans = if n == 35
            WavefrontSensors._prepare_pyramid_transpose_fft(stack)
        else
            choice = WavefrontSensors._pyramid_batch_selection(style,
                similar(stack, n, n), size(stack, 3), n)
            @test choice.stack_bytes == sizeof(stack)
            WavefrontSensors._prepare_pyramid_modulation_fft(
                choice.fft, stack, size(stack, 3), n)
        end
        fft_plan, bfft_plan, workspace = plans
        batch = (; field_stack=stack, batch_size=size(stack, 3), fft_plan, bfft_plan)
        copyto!(stack, input)
        WavefrontSensors._pyramid_fft_mask_bfft!(workspace, batch, BackendArray(mask),
            style, Backends.launch_kernel!, Backends.execute_fft_plan!)
        @test Array(stack) ≈ expected rtol = 5.0f-5
    end
    @testset "Pyramid forward FFT skips zero columns ($n, $columns)" for
            (n, columns) in ((35, 16), (64, 31), (96, 32))
        offset = (n - columns) ÷ 2
        input = zeros(ComplexF32, n, n, 2)
        active = view(input, :, offset .+ (1:columns), :)
        randn!(rng, active)
        mask = cispi.(rand(rng, Float32, n, n))
        expected = Backends.bfft(Backends.fft(input, (1, 2)) .* mask, (1, 2))
        stack = BackendArray(copy(input))
        forward, backward, workspace = WavefrontSensors._prepare_pyramid_transpose_fft(
            stack, columns)
        @test size(workspace.forward_input) == size(active)
        @test pointer(workspace.forward_input) == pointer(stack)
        fill!(stack, ComplexF32(NaN, NaN))
        fill!(workspace.field_stack, ComplexF32(NaN, NaN))
        copyto!(workspace.forward_input, Array(active))
        batch = (; field_stack=stack, batch_size=2, fft_plan=forward, bfft_plan=backward)
        WavefrontSensors._pyramid_fft_mask_bfft!(workspace, batch, BackendArray(mask),
            Backends.execution_style(stack), Backends.launch_kernel!, Backends.execute_fft_plan!)
        @test Array(stack) ≈ expected rtol=5f-5
        if n == 35
            unpadded = similar(stack, columns, columns, 2)
            _, _, resized = WavefrontSensors._resize_pyramid_modulation_fft(workspace, unpadded)
            @test typeof(resized) === typeof(workspace)
            @test pointer(resized.forward_input) == pointer(unpadded)
            _, _, restored = WavefrontSensors._resize_pyramid_modulation_fft(resized, stack)
            @test size(restored.forward_input) == size(active)
            @test restored.padding == offset
        end
    end
end

function run_captured_wfs_replay_smoke(
    ::Type{B},
) where {B<:Backends.AbstractGPUBackendTag}
    BackendArray = Backends.gpu_backend_array_type(B)

    sh_opd = BackendArray(zeros(Float32, 16, 16))
    sh_target = compute_device(sh_opd)
    sh_definition = algorithm_graph(
        (
            shack_hartmann_rate_node(
                :shwfs;
                resolution=16,
                telescope_diameter_m=8.0,
                n_lenslets=4,
                n_pix_subap=6,
                pixel_scale_arcsec=0.1,
                source_wavelength_m=0.75e-6,
                source_photon_irradiance_m2_s=1.0,
                opd_schema="test.graph.captured-pupil-opd.f32/1",
                photon_rate_schema=
                    "test.graph.captured-shwfs-rate.f32/1",
            ),
        );
        name=:captured_shack_hartmann_rate,
        inputs=(graph_input(:opd, :shwfs => :opd, sh_opd),),
        outputs=(graph_output(:rate, :shwfs => :photon_rate),),
    )
    sh_stream = prepare_algorithm_graph(
        sh_definition;
        target=sh_target,
        execution=StreamGraphExecution(),
    )
    sh_captured = prepare_algorithm_graph(
        sh_definition;
        target=sh_target,
        execution=CapturedGraphExecution(),
    )
    @test captured_graph_node_count(sh_captured) == 1
    sh_flat = _compare_captured_wfs_frame!(
        sh_stream,
        sh_captured,
        Val(:rate),
    )
    sh_aberrated_opd = Float32[
        (axis_1 - axis_2) * 1.0f-8 for axis_1 in 1:16, axis_2 in 1:16
    ]
    _set_captured_wfs_opd!(sh_opd, sh_aberrated_opd)
    sh_aberrated = _compare_captured_wfs_frame!(
        sh_stream,
        sh_captured,
        Val(:rate),
    )
    @test sh_aberrated != sh_flat
    reset_graph!(sh_stream)
    reset_graph!(sh_captured)
    _set_captured_wfs_opd!(sh_opd, zeros(Float32, 16, 16))
    @test _compare_captured_wfs_frame!(
        sh_stream,
        sh_captured,
        Val(:rate),
    ) ≈ sh_flat rtol = 3.0f-4 atol = 1.0f-8

    for (strategy_name, strategy) in (
        (:pupil_tilt, PyramidPupilTiltStrategy()),
    )
        @testset "captured Pyramid $(strategy_name) replay" begin
            pyramid_opd = BackendArray(zeros(Float32, 8, 8))
            pyramid_target = compute_device(pyramid_opd)
            pyramid_definition = algorithm_graph(
                (
                    pyramid_rate_node(
                        :pwfs;
                        resolution=8,
                        telescope_diameter_m=1.22,
                        pupil_samples=4,
                        modulation=2,
                        modulation_points=4,
                        modulation_propagation_strategy=strategy,
                        n_pix_separation=2,
                        n_pix_edge=1,
                        source_wavelength_m=0.55e-6,
                        source_photon_irradiance_m2_s=1.0,
                        opd_schema="test.graph.captured-pupil-opd.f32/1",
                        photon_rate_schema=
                            "test.graph.captured-pwfs-rate.f32/1",
                    ),
                );
                name=Symbol(:captured_pyramid_rate_, strategy_name),
                inputs=(graph_input(:opd, :pwfs => :opd, pyramid_opd),),
                outputs=(graph_output(:rate, :pwfs => :photon_rate),),
            )
            pyramid_stream = prepare_algorithm_graph(
                pyramid_definition;
                target=pyramid_target,
                execution=StreamGraphExecution(),
            )
            pyramid_captured = prepare_algorithm_graph(
                pyramid_definition;
                target=pyramid_target,
                execution=CapturedGraphExecution(),
            )
            @test captured_graph_node_count(pyramid_captured) == 1
            pyramid_flat = _compare_captured_wfs_frame!(
                pyramid_stream,
                pyramid_captured,
                Val(:rate),
            )
            pyramid_aberrated_opd = Float32[
                (axis_1 + 2 * axis_2) * 1.0f-8
                for axis_1 in 1:8, axis_2 in 1:8
            ]
            _set_captured_wfs_opd!(pyramid_opd, pyramid_aberrated_opd)
            pyramid_aberrated = _compare_captured_wfs_frame!(
                pyramid_stream,
                pyramid_captured,
                Val(:rate),
            )
            @test pyramid_aberrated != pyramid_flat
            step_graph!(pyramid_captured)
            @test (@allocated step_graph!(pyramid_captured)) <=
                captured_graph_step_allocation_budget(B)
            reset_graph!(pyramid_stream)
            reset_graph!(pyramid_captured)
            _set_captured_wfs_opd!(pyramid_opd, zeros(Float32, 8, 8))
            @test _compare_captured_wfs_frame!(
                pyramid_stream,
                pyramid_captured,
                Val(:rate),
            ) ≈ pyramid_flat rtol = 3.0f-4 atol = 1.0f-8
        end
    end
    return nothing
end

# Cross the dynamic fixture setup boundary before measuring the concrete owner.
@noinline function _captured_atmosphere_completion_allocations(owner)
    return @allocated AlgorithmGraphs._complete_captured_graph_node!(owner)
end

function run_captured_atmosphere_replay_smoke(
    ::Type{B},
) where {B<:Backends.AbstractGPUBackendTag}
    BackendArray = Backends.gpu_backend_array_type(B)
    target = compute_device(BackendArray(zeros(Float32, 1)))
    @testset "Seeded atmosphere replay ($T)" for T in (Float32, Float64)
        native_frame, native_draws = _check_captured_atmosphere_replay(target, false, T)
        completed_frame, completed_native_draws =
            _check_captured_atmosphere_replay(target, true, T)
        @test completed_native_draws == native_draws
        @test completed_frame != native_frame
    end
    return nothing
end

function check_screen_draws(host, device)
    tolerance = 8eps(eltype(host.noise_re))
    @test Array(device.noise_re) ≈ host.noise_re rtol=tolerance
    @test Array(device.noise_im) ≈ host.noise_im rtol=tolerance
    @test Array(device.phase_rad) ≈ host.phase_rad rtol=160eps(eltype(host.phase_rad))
end

function _check_captured_atmosphere_replay(target, low_frequency_completion, T)
    atmosphere_step = T(0.001)
    tolerance = 160eps(T)
    node = multilayer_atmosphere_opd_node(
        :atmosphere;
        resolution=16,
        telescope_diameter_m=1.22,
        r0=0.15,
        reference_wavelength_m=500e-9,
        L0=30.0,
        fractional_cn2=(0.7, 0.3),
        wind_speed=(5.0, 9.0),
        wind_direction_deg=(0.0, 90.0),
        altitude=(0.0, 5000.0),
        layer_ids=(:ground, :high),
        low_frequency_completion,
        source_separation_arcsec=8.0,
        source_position_angle_deg=35.0,
        atmosphere_step,
        rng_seed=UInt64(0x1701),
        atmosphere_opd_schema="test.graph.captured-atmosphere-opd-m.$T/1",
        T,
    )
    definition = algorithm_graph(
        (node,);
        name=:captured_atmosphere_replay,
        outputs=(graph_output(
            :atmosphere_opd,
            :atmosphere => :atmosphere_opd,
        ),),
    )
    cpu_graph = prepare_algorithm_graph(definition)
    stream_graph = prepare_algorithm_graph(
        definition;
        target,
        execution=StreamGraphExecution(),
    )
    captured_graph = prepare_algorithm_graph(
        definition;
        target,
        execution=CapturedGraphExecution(),
    )
    @test captured_graph_node_count(captured_graph) == 1

    # Compare the coefficients before the FFT as well as the advected OPD.
    # Equal seeds must select the same realization on every backend.
    cpu = AlgorithmGraphs.prepared_graph_node(cpu_graph, Val(:atmosphere))
    gpu = AlgorithmGraphs.prepared_graph_node(captured_graph, Val(:atmosphere))
    for (host, device) in zip(cpu.atmosphere.layers, gpu.atmosphere.layers)
        check_screen_draws(host.generator.state, device.generator.state)
        if low_frequency_completion
            check_screen_draws(host.low_frequency.state, device.low_frequency.state)
        end
    end

    first_captured_frame = nothing
    for frame_index in 1:3
        step_graph!(cpu_graph)
        step_graph!(stream_graph)
        step_graph!(captured_graph)
        stream_frame = Array(graph_output(
            stream_graph,
            Val(:atmosphere_opd),
        ))
        captured_frame = Array(graph_output(
            captured_graph,
            Val(:atmosphere_opd),
        ))
        @test captured_frame ≈ graph_output(cpu_graph, Val(:atmosphere_opd)) rtol=tolerance
        @test captured_frame ≈ stream_frame rtol=tolerance
        if frame_index == 1
            first_captured_frame = captured_frame
        else
            @test captured_frame != first_captured_frame
        end
        epoch = current_epoch(gpu.atmosphere)
        @test epoch_sequence(epoch) == UInt64(frame_index + 1)
        @test epoch_time(epoch) ≈ T(frame_index) * atmosphere_step
    end
    if low_frequency_completion
        for layer in gpu.atmosphere.layers
            @test compute_device(layer.low_frequency.state.phase_rad) == target
        end
        for offsets in (gpu.replay.state.offset_x, gpu.replay.state.offset_y)
            host_offsets = Array(offsets)
            @test host_offsets[1:2:end] == host_offsets[2:2:end]
        end
    end
    AlgorithmGraphs._preflight_captured_graph_node!(gpu)
    _captured_atmosphere_completion_allocations(gpu)
    AlgorithmGraphs._preflight_captured_graph_node!(gpu)
    @test _captured_atmosphere_completion_allocations(gpu) == 0

    reset_graph!(cpu_graph)
    step_graph!(cpu_graph)
    @test first_captured_frame ≈ graph_output(cpu_graph, Val(:atmosphere_opd)) rtol=tolerance
    reset_graph!(stream_graph)
    reset_graph!(captured_graph)
    @test all(iszero, Array(graph_output(
        captured_graph,
        Val(:atmosphere_opd),
    )))
    step_graph!(stream_graph)
    step_graph!(captured_graph)
    @test Array(graph_output(captured_graph, Val(:atmosphere_opd))) ≈
        Array(graph_output(stream_graph, Val(:atmosphere_opd))) rtol=tolerance
    @test Array(graph_output(captured_graph, Val(:atmosphere_opd))) ==
        first_captured_frame
    native_draws = map(gpu.atmosphere.layers) do layer
        state = layer.generator.state
        (Array(state.noise_re), Array(state.noise_im))
    end
    return first_captured_frame, native_draws
end

function run_captured_graph_execution_smoke(
    ::Type{B},
) where {B<:Backends.AbstractGPUBackendTag}
    BackendArray = Backends.gpu_backend_array_type(B)
    command = BackendArray(Float32[2, -1, 0.5, 1.5, -0.25] .* 1.0f-8)
    actuator_grid_indices = BackendArray(Int32[1, 3, 5, 7, 9])
    uncompensated = BackendArray(zeros(Float32, 16, 16))
    command_schema = "test.graph.captured-command.f32/1"
    surface_schema = "test.graph.captured-surface.f32/1"
    pupil_schema = "test.graph.captured-pupil-opd.f32/1"
    definition = algorithm_graph(
        (
            grid_gaussian_mirror_node(
                :dm;
                resolution=16,
                telescope_diameter_m=1.22,
                actuator_count=length(command),
                actuator_axis_count=3,
                actuator_pitch=0.4f0,
                influence_width=0.2f0,
                pdm_command_schema=command_schema,
                surface_opd_schema=surface_schema,
                actuator_grid_indices_schema=
                    "test.graph.captured-grid-indices.i32/1",
            ),
            pupil_opd_composition_node(
                :compose;
                resolution=16,
                uncompensated_opd_schema=
                    "test.graph.captured-uncompensated.f32/1",
                surface_opd_schema=surface_schema,
                pupil_opd_schema=pupil_schema,
            ),
        );
        name=:captured_gpu_dm,
        inputs=(
            graph_input(:command, :dm => :pdm_command, command),
            graph_input(
                :uncompensated,
                :compose => :uncompensated_opd,
                uncompensated,
            ),
        ),
        outputs=(
            graph_output(:surface, :dm => :surface_opd),
            graph_output(:pupil_opd, :compose => :pupil_opd),
        ),
        links=(link(:dm => :surface_opd, :compose => :surface_opd),),
        parameters=(sparse_parameter(
            :dm => :actuator_grid_indices,
            actuator_grid_indices,
        ),),
    )
    graph = prepare_algorithm_graph(
        definition;
        target=compute_device(command),
        execution=CapturedGraphExecution(),
    )
    @test graph_execution_policy(graph) isa CapturedGraphExecution
    @test captured_graph_node_count(graph) == 2
    @test all(iszero, Array(graph_output(graph, Val(:surface))))

    ticket = step_graph_async!(graph)
    @test graph_step_pending(graph)
    wait_graph_step!(ticket)
    first_surface = Array(graph_output(graph, Val(:surface)))
    @test !all(iszero, first_surface)
    @test Array(graph_output(graph, Val(:pupil_opd))) == first_surface

    copyto!(command, Float32[-1, 2, -0.5, 0.25, 1] .* 1.0f-8)
    Backends.synchronize_backend!(Backends.execution_style(command))
    dm_owner = AlgorithmGraphs.prepared_graph_node(graph, Val(:dm))
    AlgorithmGraphs.step_graph_node!(dm_owner)
    direct_surface = Array(graph_output(graph, Val(:surface)))
    step_graph!(graph)
    second_surface = Array(graph_output(graph, Val(:surface)))
    @test second_surface != first_surface
    @test second_surface ≈ direct_surface rtol = 2.0f-5 atol = 1.0f-12
    @test Array(graph_output(graph, Val(:pupil_opd))) == second_surface
    step_graph!(graph)
    @test (@allocated step_graph!(graph)) <=
        captured_graph_step_allocation_budget(B)

    reset_graph!(graph)
    @test captured_graph_node_count(graph) == 2
    @test all(iszero, Array(graph_output(graph, Val(:surface))))
    return nothing
end

_dependency_graph_step_allocation_bytes(graph) = @allocated step_graph!(graph)

function run_dependency_ordered_graph_execution_smoke(
    ::Type{B},
) where {B<:Backends.AbstractGPUBackendTag}
    BackendArray = Backends.gpu_backend_array_type(B)
    schema = "test.graph.dependency-opd-m.f32/1"
    input_host = reshape(Float32[2, 4, -1, 3], 2, 2) .* 1.0f-8
    offset_host = reshape(Float32[1, -2, 3, -4], 2, 2) .* 1.0f-8
    initial_host = fill(0.25f-8, 2, 2)
    node(name) = pupil_opd_composition_node(name; resolution=2,
        uncompensated_opd_schema=schema, surface_opd_schema=schema,
        pupil_opd_schema=schema)
    for execution in (StreamGraphExecution(), CapturedGraphExecution())
        input = BackendArray(input_host)
        offset = BackendArray(offset_host)
        initial = BackendArray(initial_host)
        Backends.synchronize_backend!(Backends.execution_style(input))
        definition = algorithm_graph((node(:second), node(:first));
            inputs=(graph_input(:input, :first => :uncompensated_opd, input),
                graph_input(:offset, :second => :surface_opd, offset)),
            outputs=(graph_output(:result, :second => :pupil_opd),),
            links=(link(:first => :pupil_opd, :second => :uncompensated_opd),),
            delayed_links=(delayed_link(:second => :pupil_opd,
                :first => :surface_opd, initial),))
        graph = prepare_algorithm_graph(definition; target=compute_device(input), execution)
        @test keys(graph.nodes) == (:first, :second)
        @test graph_input(graph, :input) === input
        @test graph_input(graph, :offset) === offset
        result = graph_output(graph, Val(:result))
        delayed = only(graph.state.delayed_values)
        # The first sum has one consumer and no observer. Its operands stay
        # bound to the original input and the previous frame's delay buffer.
        @test AlgorithmGraphs.prepared_graph_node(graph, Val(:first)) isa
            AlgorithmGraphs._DeferredOPDSum
        second = AlgorithmGraphs.prepared_graph_node(graph, Val(:second))
        @test second.uncompensated_opd === Base.broadcasted(+, input, delayed)
        for _ in 1:2
            reset_graph!(graph)
            @test graph_output(graph, Val(:result)) === result
            @test only(graph.state.delayed_values) === delayed
            @test Array(delayed) == initial_host
            expected = copy(initial_host)
            for frame in 1:3
                published_input = Float32(frame) .* input_host
                copyto!(input, published_input)
                Backends.synchronize_backend!(Backends.execution_style(input))
                @. expected = (published_input + expected) + offset_host
                ticket = @inferred step_graph_async!(graph)
                @test graph_step_sequence(graph) == UInt64(frame - 1)
                @test @inferred(wait_graph_step!(ticket)) === graph
                @test graph_step_sequence(graph) == UInt64(frame)
                @test Array(result) ≈ expected rtol=2.0f-5 atol=1.0f-12
                @test Array(delayed) == Array(result)
            end
        end
        if execution isa CapturedGraphExecution
            @test captured_graph_node_count(graph) == 2
            _dependency_graph_step_allocation_bytes(graph)
            @test _dependency_graph_step_allocation_bytes(graph) <=
                captured_graph_step_allocation_budget(B)
        end
    end
    return nothing
end

function run_algorithm_graph_backend_smoke(
    ::Type{B},
) where {B<:Backends.AbstractGPUBackendTag}
    BackendArray = Backends.gpu_backend_array_type(B)
    coefficients = BackendArray(Float32[0.1, 0.2])
    basis_host = zeros(Float32, 2, 2, 2)
    fill!(@view(basis_host[:, :, 1]), 1.0f0)
    fill!(@view(basis_host[:, :, 2]), 2.0f0)
    basis = BackendArray(basis_host)
    pupil_support = BackendArray(Bool[true false; true true])
    coefficient_schema = "test.graph.modal-coefficients.f32/1"
    target = compute_device(coefficients)

    definition = algorithm_graph(
        (
            modal_opd_expansion_node(
                :modal_opd;
                pupil_rows=2,
                pupil_columns=2,
                mode_count=2,
                coefficients_schema=coefficient_schema,
                opd_schema="test.graph.opd.f32/1",
                basis_schema="test.graph.modal-basis.f32/1",
                pupil_support_schema="test.graph.pupil-support.bool/1",
            ),
        );
        name=:gpu_native_modal_opd,
        inputs=(graph_input(
            :coefficients,
            :modal_opd => :coefficients,
            coefficients,
        ),),
        outputs=(graph_output(:opd, :modal_opd => :opd),),
        parameters=(
            sparse_parameter(:modal_opd => :basis, basis),
            sparse_parameter(:modal_opd => :pupil_support, pupil_support),
        ),
    )
    graph = prepare_algorithm_graph(definition; target)
    ticket = @inferred step_graph_async!(graph)
    @test graph_step_pending(graph)
    @test iszero(graph_step_sequence(graph))
    @test_throws AlgorithmGraphError step_graph_async!(graph)
    @test @inferred(wait_graph_step!(ticket)) === graph
    @test !graph_step_pending(graph)
    @test graph_step_sequence(graph) == UInt64(1)

    @test compute_device(graph) == target
    @test compute_device(graph_output(graph, Val(:opd))) == target
    @test Array(graph_output(graph, Val(:opd))) ≈ Float32[0.5 0.0; 0.5 0.5]

    atmosphere_definition = algorithm_graph(
        (
            multilayer_atmosphere_opd_node(
                :atmosphere;
                resolution=8,
                telescope_diameter_m=1.22,
                r0=0.15,
                reference_wavelength_m=500e-9,
                L0=30.0,
                fractional_cn2=(1.0,),
                wind_speed=(5.0,),
                wind_direction_deg=(0.0,),
                altitude=(0.0,),
                layer_ids=(:ground,),
                atmosphere_step=0.001,
                rng_seed=17,
                atmosphere_opd_schema=
                    "test.graph.atmosphere-opd-m.f32/1",
            ),
        );
        name=:gpu_multilayer_atmosphere_opd,
        outputs=(
            graph_output(
                :atmosphere_opd,
                :atmosphere => :atmosphere_opd,
            ),
        ),
    )
    atmosphere_graph = prepare_algorithm_graph(
        atmosphere_definition;
        target,
    )
    step_graph!(atmosphere_graph)
    atmosphere_opd = graph_output(
        atmosphere_graph,
        Val(:atmosphere_opd),
    )
    first_atmosphere_opd = Array(atmosphere_opd)
    @test compute_device(atmosphere_graph) == target
    @test compute_device(atmosphere_opd) == target
    @test all(isfinite, first_atmosphere_opd)
    @test !all(iszero, first_atmosphere_opd)
    step_graph!(atmosphere_graph)
    @test Array(atmosphere_opd) != first_atmosphere_opd
    reset_graph!(atmosphere_graph)
    step_graph!(atmosphere_graph)
    @test Array(atmosphere_opd) == first_atmosphere_opd

    pdm_command = BackendArray(Float32[2, 3])
    actuator_coordinates = BackendArray(Float32[-0.5 0.5; 0 0])
    influence_functions = BackendArray(Float32[
        1 0
        0 1
        0 1
        1 0
    ])
    uncompensated_opd = BackendArray(fill(4.0f0, 2, 2))
    dm_definition = algorithm_graph(
        (
            deformable_mirror_surface_node(
                :dm;
                resolution=2,
                telescope_diameter_m=1.22,
                actuator_count=2,
                pdm_command_schema="test.graph.pdm-command.f32/1",
                surface_opd_schema="test.graph.dm-surface-opd.f32/1",
                actuator_coordinates_schema=
                    "test.graph.dm-actuator-coordinates.f32/1",
                influence_functions_schema=
                    "test.graph.dm-influence-functions.f32/1",
            ),
            pupil_opd_composition_node(
                :composition;
                resolution=2,
                uncompensated_opd_schema=
                    "test.graph.uncompensated-opd.f32/1",
                surface_opd_schema="test.graph.dm-surface-opd.f32/1",
                pupil_opd_schema="test.graph.pupil-opd.f32/1",
            ),
        );
        name=:gpu_measured_deformable_mirror,
        inputs=(
            graph_input(:pdm_command, :dm => :pdm_command, pdm_command),
            graph_input(
                :uncompensated_opd,
                :composition => :uncompensated_opd,
                uncompensated_opd,
            ),
        ),
        outputs=(
            graph_output(:surface_opd, :dm => :surface_opd),
            graph_output(:pupil_opd, :composition => :pupil_opd),
        ),
        links=(
            link(:dm => :surface_opd, :composition => :surface_opd),
        ),
        parameters=(
            sparse_parameter(
                :dm => :actuator_coordinates,
                actuator_coordinates,
            ),
            sparse_parameter(
                :dm => :influence_functions,
                influence_functions,
            ),
        ),
    )
    dm_graph = prepare_algorithm_graph(dm_definition; target)
    dm_boundary = prepare_graph_hil_boundary(
        dm_graph;
        command_input=:pdm_command,
        frame_output=:pupil_opd,
    )
    @test step_hil_frame!(dm_boundary) == UInt64(1)
    dm_owner = AlgorithmGraphs.prepared_graph_node(dm_graph, Val(:dm))
    dm_surface = graph_output(dm_graph, Val(:surface_opd))
    pupil_opd = graph_output(dm_graph, Val(:pupil_opd))
    @test compute_device(
        influence_model(dm_owner.deformable_mirror).modes,
    ) == target
    @test influence_model(dm_owner.deformable_mirror).modes !==
        influence_functions
    @test compute_device(dm_surface) == target
    @test compute_device(pupil_opd) == target
    @test Array(dm_surface) == Float32[2 3; 3 2]
    @test Array(pupil_opd) == Float32[6 7; 7 6]
    @test hil_frame_buffer(dm_boundary) == Float32[6 7; 7 6]
    hil_command_buffer(dm_boundary) .= Float32[1, 1]
    @test adopt_hil_command!(dm_boundary, UInt64(1)) == UInt64(1)
    @test Array(graph_input(dm_graph, Val(:pdm_command))) == Float32[1, 1]

    gaussian_command = BackendArray(Float32[2.0f-8, -1.0f-8])
    gaussian_coordinates = BackendArray(Float32[-0.25 0.25; -0.25 0.25])
    gaussian_definition = algorithm_graph(
        (
            gaussian_mirror_node(
                :dm;
                resolution=4,
                telescope_diameter_m=1.22,
                actuator_count=2,
                influence_width=0.2,
                pdm_command_schema=
                    "test.graph.pdm-actuator-opd-m.f32/1",
                surface_opd_schema=
                    "test.graph.dm-surface-opd-m.f32/1",
                actuator_coordinates_schema=
                    "test.graph.dm-normalized-pupil-coordinates.f32/1",
            ),
        );
        name=:gpu_analytic_gaussian_deformable_mirror,
        inputs=(
            graph_input(
                :pdm_command,
                :dm => :pdm_command,
                gaussian_command,
            ),
        ),
        outputs=(
            graph_output(:surface_opd, :dm => :surface_opd),
        ),
        parameters=(
            sparse_parameter(
                :dm => :actuator_coordinates,
                gaussian_coordinates,
            ),
        ),
    )
    gaussian_graph = prepare_algorithm_graph(gaussian_definition; target)
    step_graph!(gaussian_graph)
    gaussian_surface = graph_output(
        gaussian_graph,
        Val(:surface_opd),
    )
    gaussian_surface_host = Array(gaussian_surface)
    diagonal_response = exp(-0.5f0 / (2 * 0.2f0^2))
    cross_response = exp(-0.25f0 / (2 * 0.2f0^2))
    @test compute_device(gaussian_surface) == target
    @test gaussian_surface_host[2, 2] ≈
        2.0f-8 - 1.0f-8 * diagonal_response
    @test gaussian_surface_host[3, 3] ≈
        2.0f-8 * diagonal_response - 1.0f-8
    @test gaussian_surface_host[2, 3] ≈ 1.0f-8 * cross_response

    cmos_photon_rate = BackendArray(fill(1_000.0f0, 4, 4))
    cmos_target = compute_device(cmos_photon_rate)
    cmos_definition = algorithm_graph(
        (
            cmos_acquisition_node(
                :cmos_detector;
                rows=4,
                columns=4,
                pixel_scale_arcsec=0.1,
                wavelength_m=0.8e-6,
                exposure_duration_s=0.01,
                quantum_efficiency=0.5,
                gain=2,
                bits=12,
                full_well_e=1_000,
                photon_noise=false,
                rng_seed=0x7ff,
                photon_rate_schema="test.graph.shwfs-photon-rate.f32/1",
                frame_schema="test.graph.shwfs-frame.f32/1",
            ),
        );
        name=:gpu_cmos_detector_acquisition,
        inputs=(
            graph_input(
                :photon_rate,
                :cmos_detector => :photon_rate,
                cmos_photon_rate,
            ),
        ),
        outputs=(
            graph_output(:frame, :cmos_detector => :frame),
        ),
    )
    cmos_graph = prepare_algorithm_graph(cmos_definition; target=cmos_target)
    step_graph!(cmos_graph)
    cmos_frame = graph_output(cmos_graph, Val(:frame))
    @test compute_device(cmos_frame) == cmos_target
    @test Array(cmos_frame) == fill(41.0f0, 4, 4)

    stochastic_rate = BackendArray(fill(1_000.0f0, 8, 8))
    stochastic_definition = algorithm_graph(
        (
            ccd_acquisition_node(
                :detector;
                rows=8,
                columns=8,
                pixel_scale_arcsec=0.1,
                wavelength_m=0.75e-6,
                exposure_duration_s=0.01,
                quantum_efficiency=0.5,
                readout_noise_e=2.0,
                photon_noise=true,
                readout_noise=true,
                rng_seed=0x810,
                photon_rate_schema=
                    "test.graph.shwfs-photon-rate.f32/1",
                frame_schema="test.graph.shwfs-frame.f32/1",
            ),
        );
        name=:gpu_stochastic_ccd,
        inputs=(
            graph_input(
                :photon_rate,
                :detector => :photon_rate,
                stochastic_rate,
            ),
        ),
        outputs=(graph_output(:frame, :detector => :frame),),
    )
    stochastic_graph = prepare_algorithm_graph(
        stochastic_definition;
        target=compute_device(stochastic_rate),
    )
    stochastic_owner = AlgorithmGraphs.prepared_graph_node(
        stochastic_graph,
        Val(:detector),
    )
    if graph_rng_device_resident(B)
        @test stochastic_owner.rng isa Backends._PreparedCounterRNG
        @test compute_device(
            stochastic_owner.rng.state.draw_sequence,
        ) == compute_device(stochastic_rate)
    else
        @test stochastic_owner.rng isa SplitMix64RNG
    end
    step_graph!(stochastic_graph)
    stochastic_frame = graph_output(stochastic_graph, Val(:frame))
    first_stochastic_frame = Array(stochastic_frame)
    step_graph!(stochastic_graph)
    @test Array(stochastic_frame) != first_stochastic_frame
    reset_graph!(stochastic_graph)
    step_graph!(stochastic_graph)
    @test Array(stochastic_frame) == first_stochastic_frame

    pyramid_opd = BackendArray(zeros(Float32, 8, 8))
    pyramid_target = compute_device(pyramid_opd)
    pyramid_definition = algorithm_graph(
        (
            pyramid_rate_node(
                :pwfs;
                resolution=8,
                telescope_diameter_m=1.22,
                pupil_samples=4,
                modulation=2,
                modulation_points=4,
                n_pix_separation=2,
                n_pix_edge=1,
                source_wavelength_m=0.55e-6,
                source_photon_irradiance_m2_s=1.0,
                opd_schema="test.graph.pupil-opd.f32/1",
                photon_rate_schema=
                    "test.graph.pwfs-photon-rate.f32/1",
            ),
            emccd_acquisition_node(
                :pwfs_detector;
                rows=12,
                columns=12,
                normalized_pupil_sampling=0.25,
                wavelength_m=0.55e-6,
                exposure_duration_s=0.5,
                quantum_efficiency=0.5,
                rng_seed=0x800,
                photon_noise=false,
                photon_rate_schema=
                    "test.graph.pwfs-photon-rate.f32/1",
                frame_schema="test.graph.pwfs-frame.f32/1",
            ),
        );
        name=:gpu_pwfs,
        inputs=(graph_input(:pupil_opd, :pwfs => :opd, pyramid_opd),),
        outputs=(
            graph_output(:pwfs_photon_rate, :pwfs => :photon_rate),
            graph_output(:pwfs_frame, :pwfs_detector => :frame),
        ),
        links=(
            link(
                :pwfs => :photon_rate,
                :pwfs_detector => :photon_rate,
            ),
        ),
    )
    pyramid_graph = prepare_algorithm_graph(
        pyramid_definition;
        target=pyramid_target,
    )
    step_graph!(pyramid_graph)
    pyramid_rate = graph_output(pyramid_graph, Val(:pwfs_photon_rate))
    pyramid_frame = graph_output(pyramid_graph, Val(:pwfs_frame))
    @test compute_device(pyramid_rate) == pyramid_target
    @test compute_device(pyramid_frame) == pyramid_target
    @test size(pyramid_rate) == (12, 12)
    @test size(pyramid_frame) == (12, 12)
    @test sum(Array(pyramid_rate)) > 0
    @test sum(Array(pyramid_frame)) ≈ sum(Array(pyramid_rate)) * 0.25f0

    pupil_opd = BackendArray(zeros(Float32, 16, 16))
    shwfs_target = compute_device(pupil_opd)
    shwfs_definition = algorithm_graph(
        (
            shack_hartmann_rate_node(
                :shwfs;
                resolution=16,
                telescope_diameter_m=8.0,
                n_lenslets=4,
                n_pix_subap=6,
                pixel_scale_arcsec=0.1,
                source_wavelength_m=0.75e-6,
                source_photon_irradiance_m2_s=1.0,
                opd_schema="test.graph.pupil-opd.f32/1",
                photon_rate_schema="test.graph.shwfs-photon-rate.f32/1",
            ),
            ccd_acquisition_node(
                :detector;
                rows=24,
                columns=24,
                pixel_scale_arcsec=0.1,
                wavelength_m=0.75e-6,
                exposure_duration_s=0.5,
                quantum_efficiency=0.5,
                rng_seed=0x801,
                photon_rate_schema="test.graph.shwfs-photon-rate.f32/1",
                frame_schema="test.graph.shwfs-frame.f32/1",
                photon_noise=false,
            ),
        );
        name=:gpu_shwfs_plant,
        inputs=(graph_input(:pupil_opd, :shwfs => :opd, pupil_opd),),
        outputs=(
            graph_output(:shwfs_photon_rate, :shwfs => :photon_rate),
            graph_output(:shwfs_frame, :detector => :frame),
        ),
        links=(
            link(:shwfs => :photon_rate, :detector => :photon_rate),
        ),
    )
    shwfs_graph = prepare_algorithm_graph(
        shwfs_definition;
        target=shwfs_target,
    )
    step_graph!(shwfs_graph)
    photon_rate = graph_output(shwfs_graph, Val(:shwfs_photon_rate))
    frame = graph_output(shwfs_graph, Val(:shwfs_frame))
    @test compute_device(photon_rate) == shwfs_target
    @test compute_device(frame) == shwfs_target
    @test size(photon_rate) == (24, 24)
    @test size(frame) == (24, 24)
    @test sum(Array(photon_rate)) > 0
    @test sum(Array(frame)) ≈ sum(Array(photon_rate)) * 0.25f0
    @test all(isfinite, Array(frame))
    step_graph!(shwfs_graph)
    @test all(isfinite, Array(frame))
    return nothing
end

"""
    run_gpu_detector_target(::Type{<:Backends.AbstractGPUBackendTag})

Run the maintained detector qualification surface on a required hardware
backend. This target deliberately excludes unrelated optics, WFS, control, and
orchestration checks so a failure in another subsystem cannot hide detector
qualification evidence. The complete hardware target remains the release
integration gate.
"""
function run_gpu_detector_target(::Type{B}) where {B<:Backends.AbstractGPUBackendTag}
    require_backend_target!(B)
    BackendArray = Backends.gpu_backend_array_type(B)
    @test BackendArray !== nothing

    @testset "$(backend_label(B)) detector hardware target" begin
        test_uniform_conversion(BackendArray)
        test_detector_stream(backend_selector(B), BackendArray)
        test_detector_stage_storage(backend_selector(B), BackendArray)
        check_adc_readout(BackendArray, backend_selector(B))
        run_constant_poisson_frame_checks(BackendArray)
        run_optional_cmos_family_checks(B, BackendArray)
        run_optional_shared_detector_ipc_checks(B, BackendArray)
        run_optional_avalanche_detector_parity(B, BackendArray)
        run_optional_skipper_ccd_checks(B, BackendArray)
        run_optional_ingaas_checks(B, BackendArray)
        run_optional_spad_qualification_checks(B, BackendArray)
        run_optional_counting_detector_parity(B, BackendArray)
    end
    return nothing
end

function run_revolt_like_hil_backend_smoke(
    ::Type{B},
) where {B<:Backends.AbstractGPUBackendTag}
    config_dir = normpath(joinpath(@__DIR__, "..", "benchmarks", "assets", "revolt_like"))
    backend_name = lowercase(backend_label(B))
    cpu_ctx = build_revolt_like_hil_context(;
        backend_name="cpu",
        config_dir,
        sensor=CMOSSensor(T=Float32),
        T=Float32,
        rng=runtime_rng(20260713),
    )
    ctx = build_revolt_like_hil_context(;
        backend_name,
        config_dir,
        sensor=CMOSSensor(T=Float32),
        T=Float32,
        rng=runtime_rng(20260713),
    )
    revolt_like_step!(cpu_ctx)
    revolt_like_step!(ctx)
    @test size(ctx.tiled_frame) == (352, 352)
    @test all(isfinite, Array(ctx.tiled_frame))
    @test sum(Array(ctx.tiled_frame)) > 0
    @test isapprox(Array(ctx.tiled_frame), cpu_ctx.tiled_frame;
        rtol=1f-5, atol=1f-3)
    return nothing
end
