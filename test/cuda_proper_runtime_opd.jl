# Run explicitly with this checkout, Proper and CUDA in the selected environment.
# JULIA_NUM_THREADS=1 julia --startup-file=no --project=<environment> test/cuda_proper_runtime_opd.jl
using Test, AdaptiveOpticsSim, Proper, CUDA, LinearAlgebra
using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.Backends

CUDA.allowscalar(false)
BLAS.set_num_threads(1)
Backends.set_fft_provider_threads!(1)
const CUDA_OPD_EXT = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimProperExt)

function cuda_opd_definition(config, opd, amplitude, screens; bindings=(;))
    node = proper_optical_train_node_factory(T=eltype(opd))(:optics, config, (;), bindings)
    inputs = (graph_input(:opd, :optics=>:pupil_opd, opd),
        graph_input(:amplitude, :optics=>:pupil_amplitude, amplitude),
        map(keys(screens)) do role
            graph_input(role, :optics=>role, getproperty(screens,role))
        end...)
    return algorithm_graph((node,);name=:cuda_runtime_opd,inputs,
        outputs=(graph_output(:intensity,:optics=>:output),))
end

cuda_opd_host_allocations(graph) = @allocated step_graph!(graph)
cuda_opd_device_allocations(graph) = CUDA.@allocated step_graph!(graph)

function compare_cuda_opd_capture(::Type{T}, config, initial_screens; bindings=(;)) where {T}
    p = config.pupil_resolution
    initial_opd = T[2e-8sin(0.3i-0.7j) for i in 1:p,j in 1:p]
    initial_amplitude = T[0.2+0.6sin(0.5i+0.2j)^2 for i in 1:p,j in 1:p]
    host_opd, host_amplitude = copy(initial_opd), copy(initial_amplitude)
    host_screens = map(copy, initial_screens)
    opd, amplitude = CuArray(initial_opd), CuArray(initial_amplitude)
    screens = map(CuArray, initial_screens)
    target = compute_device(opd)
    definition = cuda_opd_definition(config,opd,amplitude,screens;bindings)
    streamed = prepare_algorithm_graph(definition;target,execution=StreamGraphExecution())
    captured = prepare_algorithm_graph(definition;target,execution=CapturedGraphExecution())
    host = prepare_algorithm_graph(cuda_opd_definition(config,host_opd,host_amplitude,
        host_screens;bindings);target=Backends.HostComputeDevice())
    owner = AlgorithmGraphs.prepared_graph_node(captured,:optics)
    @test captured_graph_node_count(captured) == 1
    @test AlgorithmGraphs.graph_node_capture_capability(owner) isa AlgorithmGraphs.GraphNodeCaptureSafe
    workspace = owner.train.workspace
    field, scratch, maps, entrance = workspace.wavefront.field,
        workspace.context.workspace.fft.scratch, owner.interpolation, owner.entrance
    padded_opd, padded_amplitude = workspace.padded_opd, workspace.padded_amplitude
    fft_plans = (workspace.context.workspace.fft.forward_plan,
        workspace.context.workspace.fft.backward_plan)
    for plan in (maps...,entrance)
        plan === nothing && continue
        @test compute_device(plan.row_indices) == target
        @test compute_device(plan.column_weights) == target
    end
    rtol, atol = T === Float32 ? (8e-4,8e-6) : (8e-11,8e-12)
    first_image = zeros(T,config.resolution,config.resolution)
    for frame in 1:4
        host_opd .= initial_opd .+ T(frame-1) .* T[5e-8*(i-0.3j)/p for i in 1:p,j in 1:p]
        host_amplitude .= initial_amplitude .* T(1-0.13*(frame-1))
        for role in keys(host_screens)
            values, initial = getproperty(host_screens,role), getproperty(initial_screens,role)
            values .= initial .* T(1+0.23*(frame-1))
            copyto!(getproperty(screens,role),values)
        end
        copyto!(opd,host_opd); copyto!(amplitude,host_amplitude)
        CUDA.synchronize()
        step_graph!(host); step_graph!(streamed); step_graph!(captured)
        actual = Array(graph_output(captured,:intensity))
        @test actual ≈ Array(graph_output(streamed,:intensity)) rtol=rtol atol=atol
        @test actual ≈ graph_output(host,:intensity) rtol=rtol atol=atol
        @test all(isfinite,actual) && sum(actual)>0
        @test workspace.wavefront.field === field
        @test workspace.context.workspace.fft.scratch === scratch
        @test workspace.context.workspace.fft.forward_plan === fft_plans[1]
        @test workspace.context.workspace.fft.backward_plan === fft_plans[2]
        @test workspace.padded_opd === padded_opd && workspace.padded_amplitude === padded_amplitude
        @test owner.interpolation === maps && owner.entrance === entrance
        if frame == 1
            first_image .= actual
        else
            @test !isapprox(actual,first_image;rtol=1e-3,atol=atol)
        end
    end
    # A screen-only mutation must reach the retained executable, independently
    # of changes to entrance amplitude or OPD.
    if !isempty(keys(host_screens))
        before = copy(graph_output(host,:intensity))
        role = first(keys(host_screens))
        values = getproperty(host_screens,role)
        values .*= -1
        copyto!(getproperty(screens,role),values)
        CUDA.synchronize()
        step_graph!(host); step_graph!(captured)
        @test Array(graph_output(captured,:intensity)) ≈ graph_output(host,:intensity) rtol=rtol atol=atol
        @test !isapprox(graph_output(host,:intensity),before;rtol=1e-3,atol=atol)
    end
    for _ in 1:32
        step_graph!(captured)
    end
    cuda_opd_host_allocations(captured)
    @test cuda_opd_host_allocations(captured) == 0
    @test cuda_opd_device_allocations(captured) == 0
    @test cuda_opd_device_allocations(streamed) == 0
    copyto!(opd,initial_opd); copyto!(amplitude,initial_amplitude)
    for role in keys(screens)
        copyto!(getproperty(screens,role),getproperty(initial_screens,role))
    end
    CUDA.synchronize()
    reset_graph!(streamed); reset_graph!(captured)
    @test all(iszero,Array(graph_output(captured,:intensity)))
    @test workspace.wavefront.field === field
    step_graph!(streamed); step_graph!(captured)
    @test Array(graph_output(captured,:intensity)) ≈ first_image rtol=rtol atol=atol
    @test Array(graph_output(captured,:intensity)) ≈ Array(graph_output(streamed,:intensity)) rtol=rtol atol=atol
    return nothing
end

# Independent tent-basis interpolation of real samples, including outside OPD.
function cuda_opd_grid_reference(input, grid, n, pitch, outside)
    source = permutedims(input,grid.axes)
    return [begin
        y = (row-fld(n,2)-1)*pitch/grid.sampling_m[1]+grid.center_pixel[1]
        x = (column-fld(n,2)-1)*pitch/grid.sampling_m[2]+grid.center_pixel[2]
        outside+sum(max(0,1-abs(y-i))*max(0,1-abs(x-j))*(source[i,j]-outside)
            for i in axes(source,1),j in axes(source,2))
    end for row in 1:n,column in 1:n]
end

@testset "CUDA real sampled OPD interpolation" begin
    for T in (Float32,Float64), permutation in ((1,2),(2,1))
        input = T[2e-7*(i^2-2j) for i in 1:3,j in 1:5]
        grid = (size=size(input),axes=permutation,sampling_m=(T(0.0013),T(0.0007)),
            center_pixel=(T(2.2),T(3.4)))
        device_input = CuArray(input)
        plan = CUDA_OPD_EXT._bilinear_interpolation_plan(grid,16,T(0.001),T(3e-8))
        device_plan = CUDA_OPD_EXT._prepare_grid_interpolation(plan,compute_device(device_input))
        output = CUDA.zeros(T,16,16)
        CUDA_OPD_EXT._interpolate_grid!(output,device_input,device_plan)
        @test Array(output) ≈ cuda_opd_grid_reference(input,grid,16,T(0.001),T(3e-8)) rtol=20eps(T)
    end
end

@testset "CUDA runtime OPD and entrance-grid capture" begin
    for T in (Float32,Float64)
        base = (resolution=32,pupil_resolution=16,diameter_m=0.008,wavelength_um=1.55)
        pupil_grid = (size=(16,16),axes=(2,1),sampling_m=(0.0006,0.0004),center_pixel=(8.5,8.5))
        first_step = (op="add_opd",name="upstream corrector",input="upstream",size=(13,17),
            axes=(2,1),sampling_m=(0.0007,0.00035),center_pixel=(8.4,6.7),
            schema="test.opd-metres/1",outside_opd_m=0.0)
        second_step = (op="add_opd",name="downstream corrector",input="downstream",size=(9,7),
            axes=(1,2),sampling_m=(0.000015,0.00001),center_pixel=(4.4,3.8),
            schema="test.opd-metres/1",outside_opd_m=-3e-8)
        mask = (op="sampled_mask",name="sampled focal mask",amplitude="transmission",
            sampling_m=(0.000012,0.00001),center_pixel=(3.2,4.4),
            outside_amplitude=0.8,outside_phase_rad=0.0)
        propagation = ((op="lens",focal_length_m=0.12),(op="propagate",distance_m=0.12),
            mask,(op="propagate",distance_m=0.03))
        calibration = T[0.5+0.4sin(0.2i+0.4j)^2 for i in 1:5,j in 1:7]
        initial = (upstream=T[2e-7sin(0.3i-0.4j) for i in 1:13,j in 1:17],
            downstream=T[1e-7cos(0.5i+0.2j) for i in 1:9,j in 1:7])
        steps = (first_step,propagation[1:3]...,second_step,propagation[4])
        compare_cuda_opd_capture(T,merge(base,(;steps,transmission="calibration")),initial;
            bindings=(;calibration))
        compare_cuda_opd_capture(T,merge(base,(;steps,pupil_grid,transmission="calibration")),initial;
            bindings=(;calibration))
        compare_cuda_opd_capture(T,merge(base,(;steps=propagation,pupil_grid,transmission="calibration")),(;);
            bindings=(;calibration))
    end
end

# A generic two-path plant with an optional live phase screen and one noisy camera.
# The second path can invalidate the frame after the first intensity is valid.
function cuda_frame_plant(; second_period=ModelDuration(1_000_000), live_screen=true,
        rectangular=false)
    screen = (op="add_opd", name="correction", input="correction", size=(17,17),
        axes=(1,2), sampling_m=(0.00025,0.00025), center_pixel=(9.0,9.0),
        schema="test.opd-metres/1", outside_opd_m=0.0)
    relay = ((op="lens", focal_length_m=0.12), (op="propagate", distance_m=0.12))
    prefix = live_screen ? (screen, relay...) : relay
    function path(scale; integrate=false)
        config = (resolution=32, pupil_resolution=16, diameter_m=0.008, wavelength_um=1.55,
            steps=(prefix..., (op="multiply", amplitude=scale)))
        opd = CUDA.zeros(Float32, 16, 16)
        screens = live_screen ? (; correction=CUDA.zeros(Float32, 17, 17)) : (;)
        definition = cuda_opd_definition(config, opd, CUDA.ones(Float32, 16, 16), screens)
        if integrate
            optics = only(definition.nodes)
            pitch = optical_sampling_m(optics.config)
            pixels = pixel_integration_node(:pixels; input_shape=(32,32), output_shape=(32,32),
                input_sampling_m=(pitch,pitch), output_sampling_m=(pitch,rectangular ? 2pitch : pitch),
                input_center_pixel=(17,17), output_center_pixel=(17,17),
                input_schema="org.adaptiveopticssim.optical-intensity/1",
                output_schema="test.relative-pixel-flux/1", T=Float32)
            definition = algorithm_graph((optics, pixels); inputs=definition.inputs,
                links=(link(:optics => :output, :pixels => :input),),
                outputs=(graph_output(:intensity, :pixels => :output),))
        end
        return prepare_algorithm_graph(definition; target=compute_device(opd),
            execution=CapturedGraphExecution())
    end
    a, b = path(1.0; integrate=true), path(0.5)
    pitch = optical_sampling_m(AlgorithmGraphs.prepared_graph_node(a, :optics))
    sampling = (pitch, pitch)
    rate = CUDA.zeros(Float32, 32, 32)
    camera = ingaas_acquisition_node(:camera; rows=32, columns=32, pixel_sampling_m=sampling,
        spectral_channel=:band, exposure_duration_s=0.001, quantum_efficiency=0.6,
        rng_seed=42, photon_rate_schema="test.rate/1", frame_schema="test.frame/1")
    graph = prepare_algorithm_graph(algorithm_graph((camera,);
        inputs=(graph_input(:rate, :camera => :photon_rate, rate),),
        outputs=(graph_output(:frame, :camera => :frame),)); target=compute_device(rate),
        execution=CapturedGraphExecution())
    response = (; graph, input=:rate, output=:frame, normalized_to_photon_rate=1e4,
        pixel_sampling_m=sampling, exposure_duration_s=0.001, frame_schema="test.frame/1")
    observation = (output=:intensity, sampling_node=:optics)
    period = ModelDuration(1_000_000)
    pixel_observation = merge(observation, (; sampling_node=:pixels))
    observations = rectangular ? (a=pixel_observation, b=merge(observation, (; response))) :
        (a=merge(pixel_observation, (; response)), b=observation)
    return prepare_external_pupil((; a, b); input_names=(opd=:opd, amplitude=:amplitude),
        observations,
        exposure_durations=(a=period, b=second_period))
end

function test_cuda_delivery(plant, opd, amplitude, domain)
    # Observe the second camera's sequence when the first callback runs.
    completed = UInt64[]
    function record(name, image, metadata)
        name === :a && push!(completed, plant.exposures.b.sequence)
        return nothing
    end
    function feed(sequence, start, duration; kwargs...)
        return step_external_pupil!(record, plant, opd, amplitude,
            ModelTimestamp(start), ModelDuration(duration);
            domain, generation=UInt64(1), sequence=UInt64(sequence), kwargs...)
    end
    @test feed(1, 0, 500_000)
    @test isempty(completed)
    @test feed(2, 500_000, 1_000_000)
    @test plant.exposures.b.covered_ns == 500_000
    @test feed(3, 1_500_000, 500_000)
    @test feed(4, 2_000_000, 1_000_000)
    @test feed(5, 3_000_000, 1_000_000; interleave_callbacks=true)
    @test feed(6, 4_000_000, 1_000_000)
    @test completed == [0, 1, 3, 3, 5]
    @test all(e -> e.covered_ns == 0 && e.sequence == 5, values(plant.exposures))
    reset_external_pupil!(plant)
end

function test_cuda_frame(plant)
    @test plant.frames !== nothing
    opd, amplitude = zeros(Float32, 16, 16), ones(Float32, 16, 16)
    domain = ntuple(_ -> UInt8(1), 16)
    test_cuda_delivery(plant, opd, amplitude, domain)
    function submit(sequence, emit::F=Returns(nothing)) where {F}
        return step_external_pupil!(emit, plant, opd, amplitude,
            ModelTimestamp((sequence - 1) * 1_000_000), ModelDuration(1_000_000);
            domain, generation=UInt64(1), sequence=UInt64(sequence))
    end
    camera = plant.observations.a.response.graph
    draw = AlgorithmGraphs.prepared_graph_node(camera, :camera).rng.state.draw_sequence
    screen = graph_input(plant.graphs.b, :correction)
    @test submit(1)
    initial = Array(graph_output(camera, :frame))
    @test any(!iszero, initial)
    @test !submit(1)
    @test submit(2)
    @test (@allocated submit(3)) == 0
    @test graph_step_sequence(plant.propagation.graph) == 3
    @test Array(plant.exposures.b.image) ≈ 0.25 .* Array(plant.exposures.a.image)
    previous = (Array(draw), Array(graph_output(camera, :frame)), Array(plant.exposures.b.image))
    CUDA.stream!(CUDA.CuStream()) do
        fill!(screen, Float32(NaN))
    end
    @test_throws "intensity must be" submit(4)
    @test previous == (Array(draw), Array(graph_output(camera, :frame)), Array(plant.exposures.b.image))
    @test graph_step_sequence(camera) == plant.state.sequence == 3
    @test all(exposure -> exposure.sequence == 3, values(plant.exposures))
    fill!(screen, 2f-7)
    @test submit(4)
    @test (@allocated submit(5)) == 0
    @test AlgorithmGraphs.optical_execution_graph(plant, :b) === plant.graphs.b
    @test graph_step_sequence(camera) == 5
    fill!(screen, 0)
    @test_throws "callback" submit(6, (args...) -> error("callback"))
    @test plant.state.sequence == graph_step_sequence(camera) == plant.exposures.b.sequence == 6
    @test !submit(6)
    # A raw-plane validation failure stops the graph and suppresses the camera.
    first_screen = graph_input(plant.graphs.a, :correction)
    fill!(first_screen, Float32(NaN))
    last_draw = Array(draw)
    @test_throws "pixel integration requires" submit(7)
    @test graph_failed(plant.graphs.a)
    @test Array(draw) == last_draw
    fill!(first_screen, 0)
    @test_throws AlgorithmGraphError submit(7)
    reset_external_pupil!(plant)
    @test iszero(only(Array(draw)))
    @test submit(1)
    @test Array(graph_output(camera, :frame)) == initial
    # Overflow on the shared path must not replace the last good branch products.
    previous_images = map(g -> Array(graph_output(g, :intensity)), plant.graphs)
    previous_draw = Array(draw)
    fill!(amplitude, 1f20)
    @test_throws "pixel integration requires" submit(2)
    @test graph_failed(plant.propagation.graph)
    @test map(g -> Array(graph_output(g, :intensity)), plant.graphs) == previous_images
    @test Array(draw) == previous_draw
    @test Array(graph_output(camera, :frame)) == initial
end

@testset "Conditional CUDA exposure and detector commit" begin
    @test cuda_frame_plant(; second_period=ModelDuration(2_000_000)).frames === nothing
    plant = cuda_frame_plant()
    if CUDA.driver_version() >= v"12.8" && CUDA.compiler_version() >= v"12.3"
        test_cuda_frame(plant)
        # Pupil-only trains have no runtime comparison graph before propagation.
        fixed = cuda_frame_plant(; live_screen=false)
        @test fixed.frames !== nothing
        @test step_external_pupil!(Returns(nothing), fixed, zeros(Float32, 16, 16),
            ones(Float32, 16, 16), ModelTimestamp(0), ModelDuration(1_000_000);
            domain=ntuple(_ -> UInt8(1), 16), generation=UInt64(1), sequence=UInt64(1))
        @test graph_step_sequence(fixed.propagation.graph) == 1
        @test Array(fixed.exposures.b.image) ≈ 0.25 .* Array(fixed.exposures.a.image)
        # The first observation cannot publish a scalar pitch. Its error must
        # precede admission and the second observation's noisy detector.
        invalid = cuda_frame_plant(; rectangular=true)
        for _ in 1:2
            @test_throws "square output pixels" step_external_pupil!(Returns(nothing),
                invalid, zeros(Float32, 16, 16), ones(Float32, 16, 16),
                ModelTimestamp(0), ModelDuration(1_000_000);
                domain=ntuple(_ -> UInt8(1), 16), generation=UInt64(1), sequence=UInt64(1))
            @test iszero(invalid.state.sequence)
            @test all(e -> iszero(e.sequence), values(invalid.exposures))
            @test iszero(graph_step_sequence(invalid.observations.b.response.graph))
        end
    else
        @test plant.frames === nothing
    end
end
