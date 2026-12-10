# Explicit optional selector: julia --project=<source AMDGPU/Proper environment> test/amdgpu_proper_runtime_opd.jl
using Test, AdaptiveOpticsSim, Proper, AMDGPU, LinearAlgebra
using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.Backends
AMDGPU.allowscalar(false)
BLAS.set_num_threads(1)
Backends.set_fft_provider_threads!(1)
const AMD_SHARED_DOMAIN = ntuple(_ -> UInt8(1), 16)

function sampled_opd_definition(config, opd, amplitude, screen)
    node=proper_optical_train_node_factory(T=eltype(opd))(:optics,config,(;))
    return algorithm_graph((node,);inputs=(graph_input(:opd,:optics=>:pupil_opd,opd),
        graph_input(:amplitude,:optics=>:pupil_amplitude,amplitude),
        graph_input(:screen,:optics=>:correction,screen)),
        outputs=(graph_output(:intensity,:optics=>:output),))
end

@testset "AMDGPU captured sampled OPD and entrance registration" begin
    for T in (Float32,Float64)
        screen_step=(op="add_opd",name="sampled correction",input="correction",size=(9,7),axes=(2,1),
            sampling_m=(0.0007,0.0004),center_pixel=(4.3,3.8),
            schema="test.sampled-opd-metres/1",outside_opd_m=-2e-8)
        config=(resolution=32,pupil_resolution=16,diameter_m=.008,wavelength_um=1.55,
            pupil_grid=(size=(16,16),axes=(2,1),sampling_m=(.0006,.0004),center_pixel=(8.5,8.5)),
            steps=(screen_step,(op="lens",focal_length_m=.12),(op="propagate",distance_m=.12)))
        opd=T[2e-8sin(.3i-.7j) for i in 1:16,j in 1:16]
        amplitude=T[.2+.6sin(.5i+.2j)^2 for i in 1:16,j in 1:16]
        screen=T[2e-7sin(.3i-.4j) for i in 1:9,j in 1:7]
        device=map(ROCArray,(opd,amplitude,screen))
        cpu=prepare_algorithm_graph(sampled_opd_definition(config,opd,amplitude,screen))
        gpu=prepare_algorithm_graph(sampled_opd_definition(config,device...);
            target=compute_device(first(device)),execution=CapturedGraphExecution())
        @test captured_graph_node_count(gpu)==1
        owner=AlgorithmGraphs.prepared_graph_node(gpu,:optics)
        maps,entrance=owner.interpolation,owner.entrance
        @test compute_device(entrance.row_indices)==compute_device(first(device))
        first_image=nothing
        rtol,atol=T===Float32 ? (8e-4,8e-6) : (8e-11,8e-12)
        for factor in (T(1),T(-1))
            screen .*= factor
            copyto!(device[3],screen);AMDGPU.synchronize()
            step_graph!(cpu);step_graph!(gpu)
            image=Array(graph_output(gpu,:intensity))
            @test image ≈ graph_output(cpu,:intensity) rtol=rtol atol=atol
            @test all(isfinite,image) && sum(image)>0
            @test owner.interpolation===maps && owner.entrance===entrance
            if first_image===nothing
                first_image=copy(image)
            else
                @test !isapprox(image,first_image;rtol=1e-3,atol=atol)
            end
        end
        reset_graph!(gpu)
        @test all(iszero,Array(graph_output(gpu,:intensity)))
        step_graph!(gpu)
        @test Array(graph_output(gpu,:intensity)) ≈ graph_output(cpu,:intensity) rtol=rtol atol=atol
    end
end

function delayed_amd_screen_write!(screen, iterations)
    value = 0.9f0
    for _ in 1:iterations
        value = sin(value) + 0.001f0
    end
    screen[end] = value * 1f-6
    return nothing
end

function amd_shared_sample!(owner, opd, amplitude, sequence)
    return step_external_pupil!((args...) -> nothing, owner, opd, amplitude,
        ModelTimestamp(2 * (sequence - 1)), ModelDuration(2);
        domain=AMD_SHARED_DOMAIN, generation=UInt64(1), sequence=UInt64(sequence))
end

function amd_shared_allocations(owner, opd, amplitude, sequence)
    before = AMDGPU.alloc_stats.alloc_count
    host = @allocated amd_shared_sample!(owner, opd, amplitude, sequence)
    return host, AMDGPU.alloc_stats.alloc_count - before
end

@testset "AMDGPU coordinated Proper prefix validation" begin
    opd, amplitude, screen = zeros(Float32, 16, 16), ones(Float32, 16, 16), zeros(Float32, 17, 17)
    screen_step = (op="add_opd", name="sampled correction", input="correction", size=size(screen),
        axes=(1,2), sampling_m=(0.00025,0.00025), center_pixel=(9.0,9.0),
        schema="test.sampled-opd-metres/1", outside_opd_m=0.0)
    prefix = (screen_step, (op="lens", focal_length_m=0.12), (op="propagate", distance_m=0.12))
    config(scale) = (resolution=32, pupil_resolution=16, diameter_m=0.008, wavelength_um=1.55,
        steps=(prefix..., (op="multiply", amplitude=scale)))
    function captured(scale)
        inputs = map(ROCArray, (opd, amplitude, screen))
        return prepare_algorithm_graph(sampled_opd_definition(config(scale), inputs...);
            target=compute_device(inputs[1]), execution=CapturedGraphExecution())
    end
    first, second = captured(1.0), captured(0.5)
    observation = (output=:intensity, sampling_node=:optics)
    owner = prepare_external_pupil((; first, second); input_names=(opd=:opd, amplitude=:amplitude),
        observations=(first=observation, second=observation),
        exposure_durations=(first=ModelDuration(4), second=ModelDuration(4)))
    joint = AlgorithmGraphs.optical_execution_graph(owner, :second)
    @test joint !== second
    propagation = AlgorithmGraphs.prepared_graph_node(joint, :propagation)
    @test length(propagation.validation.runtime.device) == length(propagation.validation.runtime.host) == 2
    @test length(propagation.validation.full.device) == length(propagation.validation.full.host) == 4
    changed_amplitude = copy(amplitude)
    changed_amplitude[end] = 0.5f0
    copyto!(graph_input(second, :amplitude), changed_amplitude)
    @test AlgorithmGraphs._shared_prefix_inputs_match(propagation, false)
    @test !AlgorithmGraphs._shared_prefix_inputs_match(propagation)
    copyto!(graph_input(second, :amplitude), amplitude)
    @test AlgorithmGraphs._shared_prefix_inputs_match(propagation)
    for sequence in 1:8
        @test amd_shared_sample!(owner, opd, amplitude, sequence)
    end
    amd_shared_allocations(owner, opd, amplitude, 9)
    @test amd_shared_allocations(owner, opd, amplitude, 10) == (0, 0)
    @test amd_shared_allocations(owner, opd, amplitude, 11) == (0, 0)
    @test graph_step_sequence(joint) == 11

    # The last element is in the second validation block. Leave the producer
    # pending on another stream when the public step decides whether to share.
    writer = AMDGPU.HIPStream()
    device_screen = graph_input(second, :screen)
    AMDGPU.@roc stream=writer delayed_amd_screen_write!(device_screen, 1)
    fill!(device_screen, 0)
    AMDGPU.@roc stream=writer delayed_amd_screen_write!(device_screen, 5_000_000)
    @test amd_shared_sample!(owner, opd, amplitude, 12)
    @test AlgorithmGraphs.optical_execution_graph(owner, :second) === second
    @test graph_step_sequence(joint) == 11
    @test graph_step_sequence(second) == 1
    copyto!(screen, device_screen)
    @test screen[end] > 0
    cpu = prepare_algorithm_graph(sampled_opd_definition(config(0.5), opd, amplitude, screen))
    step_graph!(cpu)
    @test Array(graph_output(second, :intensity)) ≈ graph_output(cpu, :intensity) rtol=8e-4 atol=8e-6

    fill!(device_screen, 0)
    for graph in (first, second)
        fill!(graph_input(graph, :opd), Float32(NaN))
    end
    @test_throws AlgorithmGraphError step_graph!(joint)
    @test graph_failed(joint)
    @test_throws AlgorithmGraphError amd_shared_sample!(owner, opd, amplitude, 13)
    AlgorithmGraphs.reset_external_pupil!(owner)
    @test !graph_failed(joint)
    @test amd_shared_sample!(owner, opd, amplitude, 1)
    @test AlgorithmGraphs.optical_execution_graph(owner, :second) === joint
end
@test !any(id->id.name=="CUDA",keys(Base.loaded_modules))
