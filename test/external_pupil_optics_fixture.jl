function optical_graph(target; spectrum=false, output_amplitude=nothing, execution=StreamGraphExecution())
    steps=((op="lens",focal_length_m=0.14),(op="propagate",distance_m=0.14))
    if output_amplitude !== nothing
        steps = (steps..., (op="multiply", amplitude=output_amplitude))
    end
    config=(resolution=32,pupil_resolution=16,diameter_m=0.008,wavelength_um=1.55,steps)
    if spectrum
        config=merge(config,(channels=((wavelength_um=1.5,weight=1.0,steps),
            (wavelength_um=1.6,weight=2.0,transmission=0.4,steps)),))
    end
    node=proper_optical_train_node_factory()(:optics,config,(;))
    opd=Backends.allocate_device_array(target,Float64,16,16);fill!(opd,0)
    amplitude=similar(opd);fill!(amplitude,0)
    return prepare_algorithm_graph(algorithm_graph((node,);
        inputs=(graph_input(:pupil_opd,:optics=>:pupil_opd,opd),
            graph_input(:pupil_amplitude,:optics=>:pupil_amplitude,amplitude)),
        outputs=(graph_output(:intensity,:optics=>:output),));target,execution)
end

function optical_owner(target; spectrum=false, response=false, shared_execution=nothing)
    graphs = if shared_execution !== nothing
        (slow=optical_graph(target; output_amplitude=1.0, execution=shared_execution),
         fast=optical_graph(target; output_amplitude=0.5, execution=shared_execution))
    else
        (slow=optical_graph(target;spectrum),fast=optical_graph(target;spectrum))
    end
    durations=(slow=ModelDuration(10),fast=ModelDuration(4))
    observations=map(keys(graphs)) do name
        selection=(output=:intensity,sampling_node=:optics)
        response || return selection
        graph=getproperty(graphs,name)
        step_graph!(graph)
        pitch=optical_sampling_m(AlgorithmGraphs.prepared_graph_node(graph,:optics))
        reset_graph!(graph)
        duration=AlgorithmGraphs.model_nanoseconds(getproperty(durations,name))*1e-9
        detector=ingaas_acquisition_node(:detector;rows=32,columns=32,
            pixel_sampling_m=(pitch,pitch),spectral_channel=:reference,
            exposure_duration_s=duration,quantum_efficiency=0.5,
            photon_noise=false,rng_seed=17,photon_rate_schema="test.rate/1",
            frame_schema="test.frame/1",T=Float32)
        input=Backends.allocate_device_array(target,Float32,32,32);fill!(input,0)
        detector_graph=prepare_algorithm_graph(algorithm_graph((detector,);
            inputs=(graph_input(:photon_rate,:detector=>:photon_rate,input),),
            outputs=(graph_output(:frame,:detector=>:frame),));target)
        merge(selection,(response=(graph=detector_graph,input=:photon_rate,output=:frame,
            normalized_to_photon_rate=1e9,pixel_sampling_m=(pitch,pitch),
            exposure_duration_s=duration,frame_schema="test.frame/1"),))
    end
    return prepare_external_pupil(graphs;exposure_durations=durations,
        observations=NamedTuple{keys(graphs)}(observations))
end

include("external_pupil_layout.jl")

function test_external_pupil_optics(target)
    test_external_pupil_layout(target, CapturedGraphExecution())
    @testset "External-pupil propagation and exposures" begin
        trains = ((false, nothing), (true, nothing),
            (false, StreamGraphExecution()), (false, CapturedGraphExecution()))
        for (spectrum, shared_execution) in trains, response in (false,true)
            coordinated = shared_execution !== nothing
            cpu=optical_owner(Backends.HostComputeDevice();spectrum,response)
            gpu=optical_owner(target;spectrum,response,shared_execution)
            @test cpu.propagation === nothing
            @test (gpu.propagation !== nothing) == coordinated
            @test all(e->Backends.compute_device(e.integrated)==target,values(gpu.exposures))
            @test all(e->Backends.compute_device(e.image)==target,values(gpu.exposures))
            host_products=NamedTuple[];device_products=NamedTuple[]
            opd=[3e-8sin(0.3i+0.7j) for i in 1:16,j in 1:16]
            amplitude=[0.2+0.6sin(0.1i+0.3j)^2 for i in 1:16,j in 1:16]
            amplitude[1:2,1] .= 0
            opd[1:2,1] .= (NaN,Inf)
            pupil_power = Dict{Tuple{Int,Int},Float64}()
            domain=ntuple(_->UInt8(1),16)
            function feed(owner,products,time,sequence,generation)
                return step_external_pupil!(owner,opd,amplitude,ModelTimestamp(time),ModelDuration(2);
                        domain,generation=UInt64(generation),sequence=UInt64(sequence)) do name,image,metadata
                    @test Backends.compute_device(image)==(owner===gpu ? target : Backends.HostComputeDevice())
                    push!(products,(;name,image=Array(image),metadata))
                end
            end
            for (time,sequence,generation) in ((0,1,1),(2,2,1),(4,3,1),(6,4,1),(8,5,1),
                    (12,7,1),(14,8,1),(0,1,2),(2,2,2))
                amplitude .*= 0.95
                pupil_power[(generation,time)] = sum(abs2,amplitude)
                @test feed(cpu,host_products,time,sequence,generation)
                @test feed(gpu,device_products,time,sequence,generation)
                if coordinated
                    @test AlgorithmGraphs.optical_execution_graph(gpu,:fast) === gpu.propagation.graph
                end
            end
            @test length(host_products)==length(device_products)==5
            for (host,device) in zip(host_products,device_products)
                @test host.name==device.name
                @test host.metadata.pts==device.metadata.pts
                @test host.metadata.duration==device.metadata.duration
                @test host.metadata.generation==device.metadata.generation
                @test host.metadata.sequence==device.metadata.sequence
                @test host.metadata.sampling_m≈device.metadata.sampling_m
                # The independent CPU paths use unit transmission. Halving
                # the field amplitude after the shared lens quarters the flux.
                transmission = coordinated && device.name === :fast ? 0.25 : 1.0
                reference = transmission .* host.image
                rtol = response ? 2e-6 : 2e-10
                flux = sum(Float64, device.image)
                @test reference ≈ device.image rtol=rtol atol=1e-11
                @test flux ≈ sum(reference) rtol=rtol
                @test all(isfinite, device.image) && flux > 0
                if !spectrum
                    # Lossless lens and unitary propagation preserve total
                    # intensity. The detector integrates with QE 0.5 and no noise.
                    (; generation, pts, duration) = device.metadata
                    power = sum(pupil_power[(generation,time)] for time in pts:2:pts+Int(duration)-2)
                    expected = response ? power * 2e-9 * 1e9 * 0.5 : power / (duration / 2)
                    @test sum(Float64, host.image) ≈ expected rtol=rtol
                    @test flux ≈ transmission * expected rtol=rtol
                end
            end
            @test !feed(gpu,device_products,2,2,2) # duplicate
            @test !feed(gpu,device_products,100,100,1) # old generation
            @test gpu.state.discontinuities==cpu.state.discontinuities
            @test gpu.exposures.slow.incomplete==cpu.exposures.slow.incomplete
            @test_throws AlgorithmGraphError step_external_pupil!((args...)->nothing,gpu,
                graph_input(gpu.graphs.fast,:pupil_opd),graph_input(gpu.graphs.fast,:pupil_amplitude),
                ModelTimestamp(4),ModelDuration(2);
                domain,generation=UInt64(2),sequence=UInt64(3))
            if coordinated && !response
                # A direct submission immediately after a matched sample must
                # validate even the pupil planes staged by the coordinator.
                joint = AlgorithmGraphs.optical_execution_graph(gpu,:fast)
                committed = graph_step_sequence(joint)
                fast_amplitude = graph_input(gpu.graphs.fast,:pupil_amplitude)
                fill!(fast_amplitude,0)
                Backends.synchronize_backend!(Backends.execution_style(fast_amplitude))
                @test_throws AlgorithmGraphError step_graph_async!(joint)
                @test graph_failed(joint) && !graph_step_pending(joint)
                @test graph_step_sequence(joint) == committed
                @test_throws AlgorithmGraphError feed(gpu,device_products,4,3,2)
                reset_external_pupil!(gpu)
                @test !graph_failed(joint) && graph_step_sequence(joint) == 0
                @test feed(gpu,device_products,0,1,1)
                ticket = step_graph_async!(joint)
                @test_throws AlgorithmGraphError feed(gpu,device_products,2,2,1)
                wait_graph_step!(ticket)
                @test feed(gpu,device_products,2,2,1)
            end
        end
        @test_throws AlgorithmGraphError prepare_external_pupil(
            (slow=optical_graph(target),fast=optical_graph(Backends.HostComputeDevice()));
            exposure_durations=(slow=ModelDuration(10),fast=ModelDuration(4)),
            observations=(slow=(output=:intensity,sampling_node=:optics),fast=(output=:intensity,sampling_node=:optics)))
    end
end
