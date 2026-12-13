struct ExposureExecutionTestNode end
struct ExposureExecutionTestOwner{V,O}
    value::V
    output::O
end
function AlgorithmGraphs.graph_node_ports(::Type{ExposureExecutionTestNode}, value)
    port(name,direction) = AlgorithmGraphs.graph_port_contract(name,direction,:data,
        Float32,(4,4),"test.external-intensity/1",:column_major)
    return (port(:pupil_opd,:input),port(:pupil_amplitude,:input),port(:output,:output))
end
AlgorithmGraphs.prepare_graph_node(::Type{ExposureExecutionTestNode},value,props,
    inputs::NamedTuple,outputs::NamedTuple,parameters::NamedTuple,target) =
    ExposureExecutionTestOwner(value,outputs.output)
AlgorithmGraphs.step_graph_node!(owner::ExposureExecutionTestOwner) = (fill!(owner.output,owner.value[]);nothing)
AlgorithmGraphs.reset_graph_node!(owner::ExposureExecutionTestOwner) = (fill!(owner.output,0);nothing)
AlgorithmGraphs.optical_sampling_m(::ExposureExecutionTestOwner) = 1.0
AlgorithmGraphs._readonly_optical_sampling(::ExposureExecutionTestOwner) = true

struct OverwriteIntensityTestNode end
struct OverwriteIntensityTestOwner{V,A}
    value::V
    earlier_intensity::A
    output::A
end
function AlgorithmGraphs.graph_node_ports(::Type{OverwriteIntensityTestNode},config)
    ports = AlgorithmGraphs.graph_node_ports(ExposureExecutionTestNode,config.value)
    config.earlier_intensity === nothing || return ports
    return (ports...,
        AlgorithmGraphs.graph_port_contract(:earlier_intensity,:input,:data,
            Float32,(4,4),"test.external-intensity/1",:column_major))
end
AlgorithmGraphs.prepare_graph_node(::Type{OverwriteIntensityTestNode},config,props,
    inputs::NamedTuple,outputs::NamedTuple,parameters::NamedTuple,target) =
    OverwriteIntensityTestOwner(config.value,get(inputs,:earlier_intensity,config.earlier_intensity),outputs.output)
function AlgorithmGraphs.step_graph_node!(owner::OverwriteIntensityTestOwner)
    fill!(owner.earlier_intensity,owner.value[])
    fill!(owner.output,3f0)
    return nothing
end
AlgorithmGraphs.reset_graph_node!(owner::OverwriteIntensityTestOwner) = (fill!(owner.output,0);nothing)
AlgorithmGraphs.optical_sampling_m(::OverwriteIntensityTestOwner) = 1.0
AlgorithmGraphs._readonly_optical_sampling(::OverwriteIntensityTestOwner) = true

struct SamplingAccessorTestNode end
struct SamplingAccessorTestOwner{F,A}
    accessor::F
    output::A
end
AlgorithmGraphs.graph_node_ports(::Type{SamplingAccessorTestNode},accessor) =
    AlgorithmGraphs.graph_node_ports(ExposureExecutionTestNode,accessor)
AlgorithmGraphs.prepare_graph_node(::Type{SamplingAccessorTestNode},accessor,props,
    inputs::NamedTuple,outputs::NamedTuple,parameters::NamedTuple,target) =
    SamplingAccessorTestOwner(accessor,outputs.output)
AlgorithmGraphs.step_graph_node!(owner::SamplingAccessorTestOwner) = (fill!(owner.output,2f0);nothing)
AlgorithmGraphs.reset_graph_node!(owner::SamplingAccessorTestOwner) = (fill!(owner.output,0);nothing)
AlgorithmGraphs.optical_sampling_m(owner::SamplingAccessorTestOwner) = owner.accessor(owner.output)

function exposure_execution_optical(target,value;earlier_intensity=nothing,hidden_binding=false,
        sampling_accessor=nothing)
    node = if sampling_accessor !== nothing
        algorithm_node(:optics,SamplingAccessorTestNode,sampling_accessor)
    elseif earlier_intensity === nothing
        algorithm_node(:optics,ExposureExecutionTestNode,value)
    else
        config = (;value,earlier_intensity=hidden_binding ? earlier_intensity : nothing)
        algorithm_node(:optics,OverwriteIntensityTestNode,config)
    end
    opd = Backends.allocate_device_array(target,Float32,4,4); fill!(opd,0)
    amplitude = Backends.allocate_device_array(target,Float32,4,4); fill!(amplitude,1)
    inputs = (graph_input(:pupil_opd,:optics=>:pupil_opd,opd),
        graph_input(:pupil_amplitude,:optics=>:pupil_amplitude,amplitude))
    if earlier_intensity !== nothing && !hidden_binding
        inputs = (inputs...,graph_input(:earlier_intensity,:optics=>:earlier_intensity,earlier_intensity))
    end
    return prepare_algorithm_graph(algorithm_graph((node,);inputs,
        outputs=(graph_output(:intensity,:optics=>:output),));target)
end

function exposure_detector_response(target, pixel_sampling_m)
    detector = ingaas_acquisition_node(:detector;rows=4,columns=4,
        pixel_sampling_m,spectral_channel=:reference,
        exposure_duration_s=4e-9,quantum_efficiency=0.5,photon_noise=false,
        rng_seed=17,photon_rate_schema="test.rate/1",frame_schema="test.frame/1",T=Float32)
    rate = Backends.allocate_device_array(target,Float32,4,4); fill!(rate,0)
    response = prepare_algorithm_graph(algorithm_graph((detector,);
        inputs=(graph_input(:photon_rate,:detector=>:photon_rate,rate),),
        outputs=(graph_output(:frame,:detector=>:frame),));target)
    return (graph=response,input=:photon_rate,output=:frame,
        normalized_to_photon_rate=1e9,pixel_sampling_m,
        exposure_duration_s=4e-9,frame_schema="test.frame/1")
end

function exposure_execution_owner(target;captured=true,response_on_second=false)
    values = (first=Ref(2f0),fringed=Ref(3f0),unfringed=Ref(7f0))
    first = exposure_execution_optical(target,values.first)
    second = exposure_execution_optical(target,values.fringed)
    alternate = exposure_execution_optical(target,values.unfringed)
    spec = exposure_detector_response(target, (1.0, 1.0))
    optical = (output=:intensity,sampling_node=:optics)
    chopped = merge(optical,(chopping=(unfringed=alternate,initial_phase=:fringed),))
    observations = response_on_second ?
        (first=optical,second=merge(chopped,(response=spec,))) :
        (first=merge(optical,(response=spec,)),second=chopped)
    owner = prepare_external_pupil((;first,second);
        exposure_durations=(first=ModelDuration(4),second=ModelDuration(4)),observations)
    captured && return owner,values
    # Compare the captured device execution with the ordinary device path.
    execution = map(variants -> map(_ -> nothing,variants),owner.exposure_execution)
    return PreparedExternalPupil(owner.graphs,owner.exposures,owner.pupil_opd,
        owner.pupil_amplitude,owner.observations,owner.input_names,owner.propagation,
        execution,owner.state),values
end

function execution_snapshot(owner)
    exposures = map(owner.exposures) do e
        (e.start_ns,e.covered_ns,e.next_ns,Array(e.integrated),Array(e.image),e.sequence,e.incomplete)
    end
    s = owner.state
    return (exposures,(s.last_end_ns,s.generation,s.sequence,s.domain,s.lost_samples,s.discontinuities,s.rejected))
end
function execution_feed!(emit, owner, start, span, sequence; generation=UInt64(1),
        opd=zeros(Float32, 4, 4), amplitude=ones(Float32, 4, 4), kwargs...)
    return step_external_pupil!(emit, owner, opd, amplitude,
        ModelTimestamp(start), ModelDuration(span); domain=ntuple(_ -> UInt8(1), 16),
        generation, sequence=UInt64(sequence), kwargs...)
end

function test_external_pupil_validation(target)
    @testset "Host pupil and observation validation" begin
        owner,values = exposure_execution_owner(target;response_on_second=true)
        opd = fill(2e-8,4,4)
        amplitude = ones(4,4)
        amplitude[1:3,1] .= 0
        opd[1:3,1] .= (NaN,Inf,-Inf)
        products = Symbol[]
        emit = (name,image,metadata) -> push!(products,name)
        @test execution_feed!(emit,owner,0,2,1;opd,amplitude)
        @test owner.pupil_opd[1:3,1] == zeros(Float32,3)
        @test owner.pupil_opd[4,1] == Float32(opd[4,1])
        @test owner.pupil_amplitude == Float32.(amplitude)
        before = execution_snapshot(owner)
        pupil = (copy(owner.pupil_opd),copy(owner.pupil_amplitude))
        too_large = 2Float64(floatmax(Float32))
        for value in (-1.0,NaN,Inf,too_large)
            bad_amplitude = copy(amplitude)
            bad_amplitude[end] = value
            @test_throws AlgorithmGraphError execution_feed!(emit,owner,2,2,1;
                generation=UInt64(2),opd,amplitude=bad_amplitude)
            @test execution_snapshot(owner) == before
            @test (owner.pupil_opd,owner.pupil_amplitude) == pupil
        end
        for value in (NaN,Inf,too_large)
            bad_opd = copy(opd)
            bad_opd[end] = value
            @test_throws AlgorithmGraphError execution_feed!(emit,owner,2,2,1;
                generation=UInt64(2),opd=bad_opd,amplitude)
            @test execution_snapshot(owner) == before
            @test (owner.pupil_opd,owner.pupil_amplitude) == pupil
        end
        # A later invalid intensity or scaled rate must fail before the first
        # observation can integrate and publish a complete exposure.
        for value in (-1f0,Float32(NaN),Float32(Inf),1f35)
            values.fringed[] = value
            @test_throws AlgorithmGraphError execution_feed!(emit,owner,2,2,2;opd,amplitude)
            @test execution_snapshot(owner) == before
            @test isempty(products)
        end
        values.fringed[] = 3f0
        values.unfringed[] = -1f0
        @test_throws AlgorithmGraphError execution_feed!(emit,owner,2,4,2;opd,amplitude)
        @test execution_snapshot(owner) == before
        @test isempty(products)
        values.unfringed[] = 7f0
        @test execution_feed!(emit,owner,2,2,2;opd,amplitude)
        @test products == [:first,:second]
    end
end

function test_external_pupil_aliased_intensity(target)
    @testset "Later propagation changes previously validated intensity" begin
        for hidden_binding in (false,true)
            first = exposure_execution_optical(target,Ref(2f0))
            earlier_intensity = graph_output(first,:intensity)
            value = Ref(2f0)
            second = exposure_execution_optical(target,value;earlier_intensity,hidden_binding)
            observation = (output=:intensity,sampling_node=:optics)
            owner = prepare_external_pupil((;first,second);
                exposure_durations=(first=ModelDuration(4),second=ModelDuration(4)),
                observations=(first=observation,second=observation))
            published = Symbol[]
            emit = (name,image,metadata) -> push!(published,name)
            @test execution_feed!(emit,owner,0,2,1)
            before = execution_snapshot(owner)
            value[] = -1f0
            @test_throws "intensity must be" execution_feed!(emit,owner,2,2,2)
            @test execution_snapshot(owner) == before
            @test isempty(published)
            @test Array(earlier_intensity) == fill(-1f0,4,4)
            value[] = 2f0
            @test execution_feed!(emit,owner,2,2,2)
            @test published == [:first,:second]
        end
    end
end

function test_external_pupil_sampling_accessor(target)
    @testset "Sampling accessor runs before partial exposure integration" begin
        action = Ref(:read)
        accessor = function (intensity)
            action[] === :overwrite && fill!(intensity,-1f0)
            action[] === :throw && error("sampling unavailable")
            return 1.0
        end
        graph = exposure_execution_optical(target,nothing;sampling_accessor=accessor)
        owner = prepare_external_pupil((;optics=graph);
            exposure_durations=(optics=ModelDuration(4),),
            observations=(optics=(output=:intensity,sampling_node=:optics),))
        products = Matrix{Float64}[]
        emit = (name,image,metadata) -> push!(products,Array(image))
        @test execution_feed!(emit,owner,0,1,1)
        before = execution_snapshot(owner)
        action[] = :throw
        @test_throws "sampling unavailable" execution_feed!(emit,owner,1,1,2)
        @test execution_snapshot(owner) == before
        action[] = :overwrite
        @test_throws "intensity must be" execution_feed!(emit,owner,1,1,2)
        @test execution_snapshot(owner) == before
        @test isempty(products)
        action[] = :read
        @test execution_feed!(emit,owner,1,3,2)
        @test only(products) == fill(2.0,4,4)
    end
end
function test_external_exposure_pipeline(target)
    @testset "external exposure response, chopping, admission and reset" begin
        captured,values = exposure_execution_owner(target)
        original,reference_values = exposure_execution_owner(target;captured=false)
        products = NamedTuple[];reference = NamedTuple[]
        collect_product(destination) = (name,image,metadata) -> push!(destination,(;name,image=Array(image),metadata))
        for (sequence,(start,span,value)) in enumerate(((0,1,2f0),(1,2,4f0),(3,2,6f0),(5,2,8f0),(7,1,10f0)))
            values.first[] = reference_values.first[] = value
            @test execution_feed!(collect_product(products),captured,start,span,sequence)
            @test execution_feed!(collect_product(reference),original,start,span,sequence)
            @test execution_snapshot(captured) == execution_snapshot(original)
            @test products == reference
        end
        @test [p.image[1] for p in products if p.name == :second] == [3.0,7.0]
        @test [p.metadata.chopped_image_kind for p in products if p.name == :second] == [:fringed,:unfringed]
        @test Array(graph_input(captured.observations.first.response.graph,:photon_rate)) ==
            Array(graph_input(original.observations.first.response.graph,:photon_rate))
        # Both observations use a full overlap. The chopped observation is back
        # in its first phase, and the retained partial-overlap inputs are untouched.
        first_overlap = only(captured.exposure_execution.first).host_overlap
        fringed_overlap = first(captured.exposure_execution.second).host_overlap
        partial_overlaps = (only(first_overlap),only(fringed_overlap))
        @test execution_feed!(collect_product(products),captured,8,4,6)
        @test execution_feed!(collect_product(reference),original,8,4,6)
        @test (only(first_overlap),only(fringed_overlap)) == partial_overlaps
        @test products == reference
        @test execution_snapshot(captured) == execution_snapshot(original)
        before = execution_snapshot(captured)
        values.first[] = 1f35
        @test_throws AlgorithmGraphError execution_feed!((args...) -> nothing,captured,12,2,7)
        @test execution_snapshot(captured) == before
        @test length(products) == 6
        reset_external_pupil!(captured);reset_external_pupil!(original)
        @test execution_snapshot(captured) == execution_snapshot(original)
        @test all(e -> all(iszero,Array(e.integrated)) && all(iszero,Array(e.image)),Base.values(captured.exposures))
    end
end

function test_external_exposure_callback_failure(target)
    @testset "Interleaved callback failure preserves partial commit and reset" begin
        snapshots = map((false,true)) do captured
            owner,_ = exposure_execution_owner(target;captured)
            @test execution_feed!((args...) -> nothing,owner,0,2,1)
            before_later = execution_snapshot(owner)[1].second
            reject = (args...) -> error("consumer rejected frame")
            @test_throws "consumer rejected frame" execution_feed!(reject, owner, 2, 2, 2;
                interleave_callbacks=true)
            after = execution_snapshot(owner)
            @test after[1].second == before_later
            @test owner.exposures.first.covered_ns == 4 && owner.exposures.first.start_ns == 0
            @test owner.exposures.first.sequence == 1 && owner.state.sequence == 1
            reset_external_pupil!(owner)
            @test all(e -> e.sequence == 0 && all(iszero,Array(e.image)),values(owner.exposures))
            return after
        end
        @test snapshots[1] == snapshots[2]
    end
end

function test_external_exposure_callback_mutation(target,mutate!,finish!;
        unrelated_streams=(false,true))
    @testset "Callback mutations are validated before integrating later intensity" begin
        for unrelated_stream in unrelated_streams, (mutation,value) in
                ((:later_observation,-1f0),(:chopped_phase,-1f0),
                    (:later_observation,1f35),(:same_observation,-1f0))
            snapshots = map((false,true)) do captured
                response_on_second = value > 0
                chopped_phase = mutation === :chopped_phase
                owner,_ = exposure_execution_owner(target;captured,response_on_second)
                @test execution_feed!((args...) -> nothing,owner,0,2,1)
                before_later = execution_snapshot(owner)[1].second
                published = Symbol[]
                callback = function (name,image,metadata)
                    push!(published,name)
                    name == (chopped_phase ? :second : :first) || return nothing
                    graph = if chopped_phase
                        owner.observations.second.chopping.unfringed
                    elseif mutation === :same_observation
                        owner.graphs.first
                    else
                        owner.graphs.second
                    end
                    mutate!(graph_output(graph,:intensity),value,unrelated_stream)
                    return nothing
                end
                message = response_on_second ? "scaled photon rate" : "intensity must be"
                try
                    span = mutation === :later_observation ? 2 : 4
                    @test_throws message execution_feed!(callback, owner, 2, span, 2;
                        interleave_callbacks=true)
                finally
                    finish!()
                end
                after = execution_snapshot(owner)
                if chopped_phase
                    exposure = owner.exposures.second
                    @test published == [:first,:second]
                    @test exposure.start_ns == exposure.next_ns == 4
                    @test exposure.covered_ns == 0 && exposure.sequence == 1
                    @test all(iszero,Array(exposure.integrated))
                    @test Array(exposure.image) == fill(3.0,4,4)
                else
                    @test published == [:first]
                    @test after[1].second == before_later
                end
                @test owner.state.sequence == 1 && owner.state.last_end_ns == 2
                @test owner.exposures.first.sequence == 1
                @test owner.exposures.first.next_ns == (chopped_phase ? 6 : 4)
                if mutation === :same_observation
                    @test owner.exposures.first.start_ns == 4
                    @test owner.exposures.first.covered_ns == 0
                    @test all(iszero,Array(owner.exposures.first.integrated))
                end
                return after
            end
            @test snapshots[1] == snapshots[2]
        end
    end
end
