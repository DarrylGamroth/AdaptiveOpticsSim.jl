"""
    external_pupil_contract(; pupil_resolution, diameter_m, plane, curvature,
        registration="provisional", spectral_model="grey_pupil_amplitude",
        wavelength_um=nothing)

Return the transport-neutral `schema`, string `properties`, and `(2,p,p)`
`shape` of a Float32 external pupil packet. Logical axes are `(quantity,y,x)`;
quantities are OPD in metres and relative field amplitude. The origin is at
`fld(p,2)+1`, and sample spacing is `diameter_m/p` metres. Native AOS pupil
arrays use `[x,y]`: publishers copy `opd[x,y]` to `packet[1,y,x]` and amplitude
to `packet[2,y,x]`. Storage layout and transport belong to the caller.

The grey OPD/amplitude pair is shared by every receiving wavelength. The
collimated pupil excludes nominal convergence, which the receiving optical
train introduces. Registration is descriptive metadata and does not change
the existing schema hash. This contract does not infer a relay registration
or flux calibration. `wavelength_um` preserves the original monochromatic
packet contract for existing callers; omit it for a grey pupil.
"""
function external_pupil_contract(; pupil_resolution, diameter_m, plane, curvature,
        registration="provisional", spectral_model="grey_pupil_amplitude", wavelength_um=nothing)
    pupil_resolution isa Integer && !(pupil_resolution isa Bool) &&
        0 < pupil_resolution <= typemax(Int) ||
        throw(ArgumentError("external pupil_resolution must be a positive Int"))
    diameter_m isa Real && !(diameter_m isa Bool) && isfinite(diameter_m) && diameter_m > 0 ||
        throw(ArgumentError("external pupil diameter_m must be positive and finite"))
    all(value -> value isa AbstractString && !isempty(strip(value)) && !occursin('\n', value),
        (plane, curvature, registration)) ||
        throw(ArgumentError("external pupil plane, curvature and registration require nonempty single-line text"))
    curvature == "collimated" || throw(ArgumentError("unsupported external pupil curvature"))
    spectral_model == "grey_pupil_amplitude" || throw(ArgumentError("unsupported external pupil spectral_model"))
    if wavelength_um !== nothing
        wavelength_um isa Real && !(wavelength_um isa Bool) && isfinite(wavelength_um) && wavelength_um > 0 ||
            throw(ArgumentError("external pupil wavelength_um must be positive and finite"))
    end
    p = Int(pupil_resolution)
    spectral_contract = wavelength_um === nothing ? spectral_model : wavelength_um
    # Keep field order and numeric spelling identical to the original CAL2
    # publisher/receiver contract, independently of YAML mapping order.
    contract = join(("org.adaptiveopticssim.pupil-field/1", p, diameter_m, spectral_contract,
        plane, curvature, "quantity,y,x", "opd_m,amplitude",
        "relative_field_amplitude", "input_owned", "simulation_nanoseconds", "piecewise_constant"), "\n")
    digest = bytes2hex(sha256(contract))
    schema = "org.adaptiveopticssim.pupil-field/1;sha256=" * digest
    properties = Dict("optics.contract-sha256" => digest,
        "optics.sampling-m" => string(diameter_m/p), "optics.plane" => String(plane),
        "optics.axis-order" => "quantity,y,x", "optics.quantities" => "opd_m,amplitude",
        "optics.amplitude-units" => "relative_field_amplitude", "optics.pts-units" => "simulation_nanoseconds",
        "optics.registration" => String(registration))
    if wavelength_um === nothing
        properties["optics.spectral-model"] = String(spectral_model)
    else
        properties["optics.wavelength-m"] = string(wavelength_um*1e-6)
    end
    return (; schema, properties, shape=(2,p,p))
end

"""
    IntensityExposure

Single-writer storage for duration-weighted relative intensity over exactly
covered model intervals. `image` is borrowed output storage; copy an emitted
image before retaining it across subsequent integrations.
"""
mutable struct IntensityExposure{A<:AbstractMatrix{Float64}}
    duration_ns::Int64
    start_ns::Int64
    covered_ns::Int64
    next_ns::Int64
    integrated::A
    image::A
    sequence::UInt64
    incomplete::UInt64
end

"""
    IntensityExposure(shape, duration::ModelDuration; target=HostComputeDevice())

Create an exposure on the declared compute device with positive matrix dimensions
and a positive integer-nanosecond duration. Accumulation uses Float64; exposure
boundaries align to model time zero.
"""
function IntensityExposure(shape::Tuple{Int,Int}, duration::ModelDuration;
        target::AbstractComputeDevice=HostComputeDevice())
    ns=model_nanoseconds(duration)
    ns>0 && all(>(0),shape) || throw(AlgorithmGraphError("exposure duration and shape must be positive"))
    integrated=allocate_device_array(target,Float64,shape...)
    image=allocate_device_array(target,Float64,shape...)
    Backends._with_compute_device(target) do
        fill!(integrated,0);fill!(image,0)
    end
    return IntensityExposure(ns,0,0,0,integrated,image,UInt64(0),UInt64(0))
end

"""
    reset_intensity_exposure!(exposure, time::ModelTimestamp)

Discard partial coverage and align to the exposure containing `time`. Preserve
the emitted sequence and last borrowed image; integration resumes at `time`.
"""
function reset_intensity_exposure!(exposure::IntensityExposure,time::ModelTimestamp)
    return Backends._with_compute_device(compute_device(exposure.integrated)) do
        _reset_intensity_exposure!(exposure,time,nothing)
    end
end

function _reset_intensity_exposure!(exposure,time,execution)
    exposure.covered_ns>0 && (exposure.incomplete+=1)
    exposure.start_ns=fld(model_nanoseconds(time),exposure.duration_ns)*exposure.duration_ns
    exposure.covered_ns=0
    exposure.next_ns=model_nanoseconds(time)
    _clear_exposure!(execution,exposure)
    return exposure
end

# Both types widen exactly to Float64. Ordered comparisons reject NaN and
# infinities while accepting either sign of zero. Reduce across the whole
# dense image so the common valid case can use SIMD.
function _intensity_valid(intensity::Matrix{T}) where {T<:Union{Float32,Float64}}
    valid = true
    @inbounds @simd for i in eachindex(intensity)
        value = intensity[i]
        valid &= (value >= zero(T)) & (value <= floatmax(T))
    end
    return valid
end

function _intensity_valid(intensity)
    return all(intensity) do value
        value isa Real && isfinite(value) && isfinite(Float64(value)) && value >= 0
    end
end

function _validate_intensity(intensity)
    _intensity_valid(intensity) ||
        throw(AlgorithmGraphError("intensity must be real, finite, nonnegative and representable as Float64"))
    return nothing
end

_scaled_intensity_valid(::Type{T},intensity,scale) where {T} =
    all(value -> isfinite(T(value*scale)),intensity)

# Exact graph bindings and replaceable scratch belong to this owner, separate
# from the scientific Float64 exposure state. Each owner is externally serialized
# together with its optical graphs and uses their prepared publication stream.
struct _ExternalExposureExecution{C,V,H,D,O,G,A,B,F,R,S}
    context::C
    validation::V
    host_validation::H
    overlap::D
    host_overlap::O
    duration_ns::Int64
    validate::G
    accumulate::A
    accumulate_full::B
    finish::F
    clear::R
    finish_response::S
end

@kernel function _validate_external_intensity_kernel!(flags, intensity, ::Type{T}, scale) where {T}
    index = @index(Global, Linear)
    lane = @index(Local, Linear)
    block = @index(Group, Linear)
    partial = @localmem UInt32 (256,)
    status = UInt32(0)
    if index <= length(intensity)
        value = intensity[index]
        if !(value isa Real && isfinite(value) && isfinite(Float64(value)) && value >= 0)
            status |= UInt32(1)
        end
        isfinite(T(value*scale)) || (status |= UInt32(2))
    end
    partial[lane] = status
    @synchronize
    # One fixed block owns each flag. Every lane participates in each barrier,
    # including padding beyond the image, and every replay overwrites all flags.
    for offset in (128,64,32,16,8,4,2,1)
        if lane <= offset
            partial[lane] |= partial[lane+offset]
        end
        @synchronize
    end
    if lane == 1
        flags[block] = UInt8(partial[1])
    end
end

_exposure_overlap_ns(overlap::Int64) = overlap
_exposure_overlap_ns(overlap) = overlap[1]

@kernel function _accumulate_external_intensity_kernel!(integrated, intensity, overlap)
    index = @index(Global, Linear)
    if index <= length(integrated)
        integrated[index] = integrated[index] + Float64(intensity[index]) * _exposure_overlap_ns(overlap)
    end
end

_prepare_external_exposure_execution(target, graph, exposure, intensity, response) = nothing

function _prepare_external_exposure_execution(target::Union{
        AcceleratorComputeDevice{Backends.CUDABackend},
        AcceleratorComputeDevice{Backends.AMDGPUBackend}}, graph, exposure, intensity, response)
    # Unusual real representations keep the ordinary portable validation path.
    return _prepare_external_exposure_execution(eltype(intensity), graph, exposure, intensity, response)
end

_prepare_external_exposure_execution(::Type, graph, exposure, intensity, response) = nothing
function _prepare_external_exposure_execution(::Type{T}, graph, exposure, intensity, response) where {T<:Union{Float32,Float64}}
    context = graph.context
    return _with_prepared_device_execution_context(context) do
        target = compute_device(intensity)
        validation = allocate_device_array(target, UInt8, cld(length(intensity),256))
        host_validation = FixedSizeVector{UInt8,Vector{UInt8}}(undef,length(validation))
        overlap = allocate_device_array(target, Int64, 1)
        host_overlap = FixedSizeVector{Int64,Vector{Int64}}(undef,1)
        fill!(overlap,0)
        duration_ns = exposure.duration_ns
        style = execution_style(intensity)
        rate_type = response === nothing ? Float64 : eltype(graph_input(response.graph,response.input))
        rate_scale = response === nothing ? 1 : response.normalized_to_photon_rate
        validate = () -> launch_kernel_async!(style, _validate_external_intensity_kernel!,
            validation,intensity,rate_type,rate_scale;ndrange=256length(validation))
        accumulate = () -> launch_kernel_async!(style, _accumulate_external_intensity_kernel!,
            exposure.integrated,intensity,overlap;ndrange=length(intensity))
        accumulate_full = () -> launch_kernel_async!(style, _accumulate_external_intensity_kernel!,
            exposure.integrated,intensity,duration_ns;ndrange=length(intensity))
        finish = () -> (exposure.image .= exposure.integrated ./ exposure.duration_ns; nothing)
        clear = () -> (fill!(exposure.integrated,0); nothing)
        # Publish the mean image and the derived photon rate on the same stream.
        function finish_response()
            finish()
            graph_input(response.graph,response.input) .= exposure.image .* rate_scale
            return nothing
        end
        # Compile and warm each exact enqueue before capture. Only scratch and
        # zero-valued cold exposure buffers are touched; no history/RNG advances.
        validate(); accumulate(); accumulate_full(); clear(); finish()
        response === nothing || finish_response()
        _synchronize_context!(context)
        capture = f -> Backends._capture_prepared_device_kernel_graph(f,context)
        return _ExternalExposureExecution(context,validation,host_validation,overlap,host_overlap,duration_ns,
            capture(validate),capture(accumulate),capture(accumulate_full),capture(finish),capture(clear),
            response === nothing ? nothing : capture(finish_response))
    end
end

function _validate_external_intensity!(execution::_ExternalExposureExecution, intensity, response)
    _with_prepared_device_execution_context(execution.context) do
        _launch_prepared_device_graph!(execution.validate,execution.context,
            (intensity,execution.validation))
        Backends._copy_prepared_device_buffer!(
            execution.context, parent(execution.host_validation), execution.validation)
        Backends._synchronize_context_blocking!(execution.context)
    end
    _check_intensity_flags(reduce(|, execution.host_validation; init=UInt8(0)))
    return nothing
end

function _check_intensity_flags(flags)
    iszero(flags & UInt8(1)) ||
        throw(AlgorithmGraphError("intensity must be real, finite, nonnegative and representable as Float64"))
    iszero(flags & UInt8(2)) ||
        throw(AlgorithmGraphError("scaled photon rate exceeds response input precision"))
    return nothing
end

function _validate_external_intensity!(::Nothing, intensity, response)
    _validate_intensity(intensity)
    if response !== nothing
        target_type = eltype(graph_input(response.graph,response.input))
        _scaled_intensity_valid(target_type,intensity,response.normalized_to_photon_rate) ||
            throw(AlgorithmGraphError("scaled photon rate exceeds response input precision"))
    end
    return nothing
end

_accumulate_exposure!(::Nothing,exposure,intensity,overlap) =
    (exposure.integrated .+= Float64.(intensity) .* overlap; nothing)
function _accumulate_exposure!(execution::_ExternalExposureExecution,exposure,intensity,overlap)
    # A full overlap can replay with the prepared duration passed by value.
    if overlap == execution.duration_ns
        _launch_prepared_device_graph!(execution.accumulate_full,execution.context,
            (exposure.integrated,intensity))
        return nothing
    end
    execution.host_overlap[1] = overlap
    copyto!(execution.overlap,parent(execution.host_overlap))
    _launch_prepared_device_graph!(execution.accumulate,execution.context,
        (exposure.integrated,intensity,execution.overlap))
    return nothing
end
_finish_exposure!(::Nothing,exposure) =
    (exposure.image .= exposure.integrated ./ exposure.duration_ns; nothing)
_finish_exposure!(execution::_ExternalExposureExecution,exposure) =
    _launch_prepared_device_graph!(execution.finish,execution.context,
        (exposure.integrated,exposure.image))
_finish_exposure!(execution,exposure,response) = _finish_exposure!(execution,exposure)
_finish_exposure!(execution::_ExternalExposureExecution,exposure,response::NamedTuple) =
    _launch_prepared_device_graph!(execution.finish_response,execution.context,
        (exposure.integrated,exposure.image,graph_input(response.graph,response.input)))
_synchronize_exposure_image!(::Nothing, image) =
    Backends.synchronize_backend!(execution_style(image))
_synchronize_exposure_image!(execution::_ExternalExposureExecution, image) =
    _synchronize_context_blocking!(execution.context)
_clear_exposure!(::Nothing,exposure) = (fill!(exposure.integrated,0); nothing)
_clear_exposure!(execution::_ExternalExposureExecution,exposure) =
    _launch_prepared_device_graph!(execution.clear,execution.context,(exposure.integrated,))

"""
    integrate_intensity!(emit, exposure, intensity, timestamp, duration)

Integrate piecewise-constant relative intensity over exact model-time overlaps.
`intensity` must be a one-based matrix matching the exposure shape, with real,
finite, nonnegative values representable as finite Float64 values. It must not
alias `exposure.integrated` or `exposure.image`, including through a view.
Validate these input contracts before changing exposure state.

Coverage must be positive and contiguous; call `reset_intensity_exposure!` after
a gap. For each complete exposure, synchronously call
`emit(image, timestamp, duration, sequence)` with its duration-weighted mean.
The emitted image is borrowed and may change again within this same call; copy
it before retaining it. Return `exposure`.
"""
function integrate_intensity!(emit,exposure::IntensityExposure,intensity::AbstractMatrix,
        timestamp::ModelTimestamp,duration::ModelDuration)
    _check_exposure_binding(exposure, intensity)
    return Backends._with_compute_device(compute_device(exposure.image)) do
        _integrate_intensity!(emit,exposure,intensity,timestamp,duration)
        exposure
    end
end

function _check_exposure_binding(exposure, intensity)
    size(intensity)==size(exposure.image) || throw(DimensionMismatch("intensity exposure shape"))
    Base.require_one_based_indexing(intensity)
    compute_device(intensity)==compute_device(exposure.image) ||
        throw(AlgorithmGraphError("intensity and exposure must use the same compute device"))
    (Base.mightalias(intensity,exposure.integrated) || Base.mightalias(intensity,exposure.image)) &&
        throw(AlgorithmGraphError("intensity input must not alias exposure storage"))
    return nothing
end

function _integrate_intensity!(emit::F,exposure,intensity,timestamp,duration,execution=nothing;
        validated=false, observation=nothing) where {F}
    response = observation === nothing ? nothing : _observation_response(observation)
    validated || _validate_external_intensity!(execution,intensity,response)
    start=model_nanoseconds(timestamp);span=model_nanoseconds(duration)
    span>0 || throw(AlgorithmGraphError("input coverage must be positive"))
    start==exposure.next_ns || throw(AlgorithmGraphError("intensity coverage must be contiguous; reset after a gap"))
    finish=Base.checked_add(start,span);cursor=start
    emitted_any = false
    while cursor<finish
        boundary=Base.checked_add(exposure.start_ns,exposure.duration_ns)
        overlap=min(finish,boundary)-cursor
        overlap>0 || throw(AlgorithmGraphError("nonmonotonic exposure input"))
        _accumulate_exposure!(execution,exposure,intensity,overlap)
        exposure.covered_ns+=overlap;cursor+=overlap
        exposure.next_ns=cursor
        if cursor==boundary
            emitted = exposure.covered_ns==exposure.duration_ns
            if emitted
                _finish_exposure!(execution,exposure,response)
                # Complete the borrowed image and any prepared detector input
                # before advancing the sequence or invoking the consumer.
                _synchronize_exposure_image!(execution, exposure.image)
                exposure.sequence+=1
                emit(exposure.image,ModelTimestamp(exposure.start_ns),ModelDuration(exposure.duration_ns),exposure.sequence)
                emitted_any = true
            else
                exposure.incomplete+=1
            end
            exposure.start_ns=boundary;exposure.covered_ns=0
            _clear_exposure!(execution,exposure)
            # A callback can change this same intensity before the remainder of
            # the sample enters the next exposure.
            if observation !== nothing && emitted && cursor < finish
                _validate_external_intensity!(execution,intensity,response)
            end
        end
    end
    return emitted_any
end

mutable struct _ExternalPupilState
    last_end_ns::Int64
    generation::UInt64
    sequence::UInt64
    domain::Union{Nothing,NTuple{16,UInt8}}
    lost_samples::UInt64
    discontinuities::UInt64
    rejected::UInt64
end

"""Prepared graph observations driven by coherent host OPD/amplitude samples.

The graphs use ordinary AOS preparation, stepping and reset. `observations` binds
one intensity output and sampling node per graph; input names bind the two
pupil quantities explicitly. Transport adapters retain ownership of packet
formats and convert their metadata to model timestamps/durations.
"""
struct PreparedExternalPupil{G,E,A,O,I,P,X,S,F}
    graphs::G
    exposures::E
    pupil_opd::A
    pupil_amplitude::A
    observations::O
    input_names::I
    propagation::P
    exposure_execution::X
    sampling_nodes::S
    readonly_sampling::Bool
    frames::F
    state::_ExternalPupilState
end

# A custom sampling query can reach optical products through its node state.
# Only reuse validation across a query known to leave those products untouched.
_readonly_optical_sampling(owner) = false
_readonly_optical_sampling(::_PixelIntegrationOwner) = true

function PreparedExternalPupil(graphs, exposures, pupil_opd, pupil_amplitude,
        observations, input_names, propagation, exposure_execution, state)
    # Graph topology is fixed, but sampling is read from the live node each exposure.
    sampling_nodes = map(observation -> Val(observation.sampling_node), values(observations))
    readonly_sampling = all(pairs(observations)) do (name, observation)
        all(_observation_graphs(graphs[name], observation)) do graph
            _readonly_optical_sampling(prepared_graph_node(graph, observation.sampling_node))
        end
    end
    frames = readonly_sampling ? _prepare_external_frames(propagation,
        (; graphs, exposures, observations, input_names, propagation, exposure_execution)) : nothing
    return PreparedExternalPupil(graphs, exposures, pupil_opd, pupil_amplitude,
        observations, input_names, propagation, exposure_execution, sampling_nodes,
        readonly_sampling, frames, state)
end

# Optional numerical extensions may prepare coordinated propagation for a
# bounded compatible topology. Ordinary graph owners remain the fallback.
_prepare_external_pupil_propagation(owners::Tuple, graphs, observations) = nothing
function _shared_prefix_inputs_match end
function _enqueue_matched_prefix! end

mutable struct _ExternalPupilPropagationState
    shared::Bool
end

function _prepare_external_pupil_propagation(graphs::NamedTuple, observations, input_names)
    branches = Tuple(variant for (name, graph) in pairs(graphs)
        for variant in _observation_graphs(graph, getproperty(observations, name)))
    all(graph -> 1 <= length(graph.nodes) <= 2 && isempty(graph.delayed_links), branches) || return nothing
    # Boundary names may be renamed, but coordinated pupil staging must target
    # the scalar root's actual pupil ports rather than another runtime screen.
    all(branches) do graph
        inputs = first(values(graph.nodes)).inputs
        haskey(inputs,:pupil_opd) && haskey(inputs,:pupil_amplitude) &&
            graph_input(graph,input_names.opd) === inputs.pupil_opd &&
            graph_input(graph,input_names.amplitude) === inputs.pupil_amplitude
    end || return nothing
    owners = map(graph -> first(values(graph.nodes)).owner, branches)
    return _prepare_external_pupil_propagation(owners, branches, observations)
end

"""
    optical_execution_graph(prepared, name; unfringed=false)

Return the graph that actually propagates this observation. Compatible scalar
Proper paths may share one captured graph; their original graphs retain their
standalone input/output bindings but are not stepped by the coordinated owner.
Use this graph for execution-policy, capture-coverage and failure queries.
`unfringed=true` selects the alternate graph when propagation is independent.
Cold preparation and reset select the shared graph. An admitted sample with
unequal prefix inputs selects the original independent graphs for that sample.
Metadata snapshotted before input processing describes prepared execution;
query after an admitted sample to describe its selected execution instead.
"""
function optical_execution_graph(prepared::PreparedExternalPupil, name::Symbol;
        unfringed=false)
    graph = getproperty(prepared.graphs, name)
    if unfringed
        observation = getproperty(prepared.observations, name)
        haskey(observation, :chopping) || throw(ArgumentError("observation has no unfringed graph"))
        graph = observation.chopping.unfringed
    end
    return _external_pupil_execution_graph(prepared.propagation, graph)
end

_external_pupil_execution_graph(::Nothing, graph) = graph
_external_pupil_execution_graph(propagation, graph) =
    propagation.state.shared ? propagation.graph : graph

_observation_response(observation) = get(observation, :response, nothing)

_observation_graphs(graph, observation) = haskey(observation, :chopping) ?
    (graph, observation.chopping.unfringed) : (graph,)

function _validate_chopping(graph, observation, input_names)
    haskey(observation, :chopping) || return nothing
    chopping = observation.chopping
    chopping isa NamedTuple || throw(AlgorithmGraphError("chopping must be a named tuple"))
    _require_named_fields(chopping, (:unfringed, :initial_phase),
        (:unfringed, :initial_phase), "chopping")
    chopping.initial_phase in (:fringed, :unfringed) ||
        throw(AlgorithmGraphError("initial_phase must be :fringed or :unfringed"))
    other = chopping.unfringed
    other isa PreparedAlgorithmGraph || throw(AlgorithmGraphError("unfringed must be a prepared graph"))
    compute_device(other) == compute_device(graph) ||
        throw(AlgorithmGraphError("chopping graphs must use the same compute device"))
    output, alternate = graph_output(graph, observation.output), graph_output(other, observation.output)
    size(output) == size(alternate) && eltype(output) == eltype(alternate) ||
        throw(AlgorithmGraphError("chopping output shape and element type must match"))
    for input in values(input_names)
        a, b = graph_input(graph, input), graph_input(other, input)
        size(a) == size(b) && eltype(a) == eltype(b) ||
            throw(AlgorithmGraphError("chopping pupil input contracts must match"))
    end
    return nothing
end

"""
    optical_sampling_requires_step(owner)

Return whether a prepared optical sampling owner needs a graph step before
`optical_sampling_m(owner)` reports its output pitch. Owners with a pitch
fixed during preparation may return `false`.
"""
optical_sampling_requires_step(owner) = true
public optical_sampling_requires_step

function _validate_chopping_sampling(graph, observation)
    haskey(observation, :chopping) || return nothing
    other = observation.chopping.unfringed
    first_owner = prepared_graph_node(graph, observation.sampling_node)
    other_owner = prepared_graph_node(other, observation.sampling_node)
    try
        optical_sampling_requires_step(first_owner) && step_graph!(graph)
        optical_sampling_requires_step(other_owner) && step_graph!(other)
        first_pitch = optical_sampling_m(first_owner)
        other_pitch = optical_sampling_m(other_owner)
        isfinite(first_pitch) && first_pitch > 0 && isfinite(other_pitch) && other_pitch > 0 &&
            isapprox(first_pitch, other_pitch; rtol=8eps(Float32), atol=0) ||
            throw(AlgorithmGraphError("chopping optical sampling must match"))
    finally
        reset_graph!(graph); reset_graph!(other)
    end
    return nothing
end

function _chopped_image_kind(chopping, start, duration)
    even = iseven(fld(start, duration))
    return even == (chopping.initial_phase === :fringed) ? :fringed : :unfringed
end

function _active_observation_graphs(graph, observation, start, finish, duration)
    haskey(observation, :chopping) || return (graph,)
    chopping = observation.chopping
    first = _chopped_image_kind(chopping, start, duration) === :fringed ? graph : chopping.unfringed
    last = _chopped_image_kind(chopping, finish-1, duration) === :fringed ? graph : chopping.unfringed
    return first === last ? (first,) : (first, last)
end

function _validate_observation_response(response, graph, observation, duration)
    response === nothing && return nothing
    response isa NamedTuple || throw(AlgorithmGraphError("exposure response must be a named tuple"))
    _require_named_fields(response, (:graph, :input, :output, :normalized_to_photon_rate,
        :pixel_sampling_m, :exposure_duration_s, :frame_schema),
        (:graph, :input, :output, :normalized_to_photon_rate,
        :pixel_sampling_m, :exposure_duration_s, :frame_schema), "exposure response")
    response.frame_schema isa AbstractString && !isempty(strip(response.frame_schema)) ||
        throw(AlgorithmGraphError("exposure response requires a nonempty frame_schema"))
    compute_device(response.graph) == compute_device(graph) ||
        throw(AlgorithmGraphError("external pupil response must use the optical graph compute device"))
    input = graph_input(response.graph, response.input)
    output = graph_output(response.graph, response.output)
    intensity = graph_output(graph, observation.output)
    input isa AbstractMatrix{<:Union{Float32,Float64}} && size(input) == size(intensity) ||
        throw(AlgorithmGraphError("response photon-rate input must match the optical grid; no resampling is inferred"))
    output isa AbstractMatrix{<:Union{Float32,Float64}} && size(output) == size(intensity) ||
        throw(AlgorithmGraphError("response frame must match the optical grid"))
    Base.mightalias(input, output) && throw(AlgorithmGraphError("response input and output must not alias"))
    scale = response.normalized_to_photon_rate
    scale isa Real && !(scale isa Bool) && isfinite(scale) && scale > 0 ||
        throw(AlgorithmGraphError("normalized_to_photon_rate must be finite and positive"))
    sampling = response.pixel_sampling_m
    sampling isa Tuple && length(sampling) == 2 &&
        all(x -> x isa Real && !(x isa Bool) && isfinite(x) && x > 0, sampling) ||
        throw(AlgorithmGraphError("response pixel_sampling_m requires positive row/column pitches"))
    seconds = response.exposure_duration_s
    seconds isa Real && !(seconds isa Bool) && isfinite(seconds) && seconds > 0 &&
        isapprox(Float64(seconds) * 1e9, model_nanoseconds(duration); rtol=8eps(Float32), atol=0.5) ||
        throw(AlgorithmGraphError("response detector duration must match the integrated exposure"))
    owner = prepared_graph_node(graph, observation.sampling_node)
    probe = optical_sampling_requires_step(owner)
    probe && step_graph!(graph)
    optical_sampling = optical_sampling_m(owner)
    all(pitch -> isapprox(pitch, optical_sampling; rtol=8eps(Float32), atol=0), sampling) ||
        throw(AlgorithmGraphError("response pixel sampling differs from optical sampling; declare a resampling model explicitly"))
    reset_graph!(graph)
    return nothing
end

"""
    prepare_external_pupil(graphs; exposure_durations, observations,
        input_names=(opd=:pupil_opd,amplitude=:pupil_amplitude))

Bind a nonempty named tuple of prepared AOS graphs to independent intensity
exposures. `exposure_durations` contains `ModelDuration` values. Each observation
is `(output=:intensity,sampling_node=:optics)`, with caller-selected identifiers.
All optical and response graphs must use the same compute device. Pupil ports
must be equally shaped Float32 or Float64 matrices, with one common precision
across every optical branch and chopping variant. Validated external host samples are
staged into each graph; propagation, integration and detector response remain
on its compute device. Emitted images are borrowed arrays on that device.
No detector sampling,
photometry, resampling or pupil registration is inferred.

An observation may additionally declare `response=(graph=..., input=:photon_rate,
output=:frame, normalized_to_photon_rate=..., pixel_sampling_m=(dy,dx),
exposure_duration_s=..., frame_schema=...)`. The explicit scale converts each relative intensity
sample to cell-integrated photons/s; it includes the caller's radiometric and
spatial calibration and is never normalized by the current image sum. A response
uses the same optical grid and runs once per complete exposure. Preparation
checks the prepared optical sampling, probing and resetting graphs whose owner
requires a propagation step to report sampling. Detector readout and noise
therefore run at the exposure cadence, after optical integration. Responses reset
after an input discontinuity or a new generation. Required `frame_schema` labels
the output quantity without inferring electrons or ADC units.

An observation may declare `chopping=(unfringed=prepared_graph,
initial_phase=:fringed)`. The ordinary graph supplies the fringed intensity;
the separate static graph blocks the reference field in that observation only.
Both variants must have matching pupil/output arrays, compute device and optical
sampling, with independent mutable graph state and boundary storage. The caller
owns their physical optical meaning and calibration. No mask is inferred or
changed by this API. `initial_phase` is `:fringed` or `:unfringed` for the exposure
starting at model time zero. The kind alternates at every model exposure boundary,
including incomplete or discarded intervals, and is published in completed
metadata as `chopped_image_kind`. It is not electrical trigger polarity or pair
completion. A sample crossing a boundary uses the corresponding graph on each
side before integration; other observations retain their original sampling.
One shared detector response runs once per completed chopped exposure.

Compatible scalar Proper paths, optionally followed by terminal rectangular
pixel integration, can share an exactly equal optical
prefix. Preparation retains independent branch outputs and one coordinated
execution graph; every suffix is computed for each admitted sample. Runtime
inputs used by the prefix, including separately staged physical OPD inputs, are
compared before propagation. Unequal values select the retained independent
graphs for that sample. Inputs used only by suffixes remain branch-specific.
Unsupported topologies retain independent execution. Query
[`optical_execution_graph`](@ref) for the graph that actually propagates a path;
original branch graph sequences describe only their standalone use.

Coordinated CUDA graphs with equal exposure periods, read-only sampling and
optional single-node captured frame detectors automatically compose complete
exposures into one graph per chopping phase when the driver and compiler support
conditional graphs. Independent captured optical paths with device-visible
validation can likewise accumulate a sample on all cameras together until
the next callback boundary. Each sample still reads the current live inputs.
See [`step_external_pupil!`](@ref) for the callback and partial-exposure rules.
"""
function prepare_external_pupil(graphs::NamedTuple;exposure_durations::NamedTuple,
        observations::NamedTuple,input_names=(opd=:pupil_opd,amplitude=:pupil_amplitude))
    isempty(graphs) && throw(AlgorithmGraphError("external pupil requires an optical graph"))
    keys(graphs)==keys(exposure_durations)==keys(observations) || throw(AlgorithmGraphError("optical observation names differ"))
    for (name, graph) in pairs(graphs)
        _validate_chopping(graph, getproperty(observations, name), input_names)
    end
    all_graphs = Tuple(variant for (name, graph) in pairs(graphs)
        for variant in _observation_graphs(graph, getproperty(observations, name)))
    # Chopping variants are independent graph owners, not alternate aliases of
    # one graph's mutable execution state or borrowed boundary buffers.
    if any(observation -> haskey(observation, :chopping), values(observations))
        buffers = Tuple((graph_input(variant, input_names.opd),
            graph_input(variant, input_names.amplitude),
            graph_output(variant, getproperty(observations, name).output))
            for (name, graph) in pairs(graphs)
            for variant in _observation_graphs(graph, getproperty(observations, name)))
        for i in eachindex(all_graphs), j in 1:i-1
            a, b = all_graphs[i], all_graphs[j]
            (a === b || a.state === b.state ||
                any(x -> any(y -> x.owner === y.owner, values(b.nodes)), values(a.nodes))) &&
                throw(AlgorithmGraphError("chopping observations must own independent graph state"))
            any(x -> any(y -> Base.mightalias(x, y), buffers[j]), buffers[i]) &&
                throw(AlgorithmGraphError("chopping observation buffers must not alias"))
        end
    end
    opd=graph_input(first(values(graphs)),input_names.opd)
    amplitude=graph_input(first(values(graphs)),input_names.amplitude)
    target=compute_device(first(values(graphs)))
    T = eltype(opd)
    T in (Float32,Float64) && opd isa AbstractMatrix{T} && amplitude isa AbstractMatrix{T} && size(opd)==size(amplitude) ||
        throw(AlgorithmGraphError("external pupil requires equally shaped Float32 or Float64 OPD and amplitude matrices with matching precision"))
    for opd_graph in all_graphs,amplitude_graph in all_graphs
        Base.mightalias(graph_input(opd_graph,input_names.opd),graph_input(amplitude_graph,input_names.amplitude)) &&
            throw(AlgorithmGraphError("external pupil OPD and amplitude buffers must not alias"))
    end
    for (name,base_graph) in pairs(graphs), graph in _observation_graphs(base_graph,getproperty(observations,name))
        intensity=graph_output(graph,getproperty(observations,name).output)
        for input_graph in all_graphs,input in values(input_names)
            Base.mightalias(intensity,graph_input(input_graph,input)) &&
                throw(AlgorithmGraphError("intensity observations must not alias pupil inputs"))
        end
        for (other_name,other_base) in pairs(graphs), other_graph in _observation_graphs(other_base,getproperty(observations,other_name))
            name==other_name && continue
            Base.mightalias(intensity,graph_output(other_graph,getproperty(observations,other_name).output)) &&
                throw(AlgorithmGraphError("independent intensity observations must not alias"))
        end
    end
    for (name,base_graph) in pairs(graphs), graph in _observation_graphs(base_graph,getproperty(observations,name))
        compute_device(graph)==target || throw(AlgorithmGraphError("external pupil graphs must use the same compute device"))
        for input in values(input_names)
            input_buffer=graph_input(graph,input)
            input_buffer isa AbstractMatrix{T} && size(input_buffer)==size(opd) || throw(AlgorithmGraphError("external pupil graph inputs differ in shape or precision"))
        end
        intensity=graph_output(graph,getproperty(observations,name).output)
        ndims(intensity)==2 || throw(AlgorithmGraphError("intensity observation must be a matrix"))
        prepared_graph_node(graph,getproperty(observations,name).sampling_node)
        _validate_observation_response(_observation_response(getproperty(observations,name)),
            graph, getproperty(observations,name), getproperty(exposure_durations,name))
    end
    for (name, graph) in pairs(graphs)
        _validate_chopping_sampling(graph, getproperty(observations, name))
    end
    for (name, observation) in pairs(observations)
        response = _observation_response(observation)
        response === nothing && continue
        buffers = (graph_input(response.graph, response.input), graph_output(response.graph, response.output))
        for other in all_graphs, buffer in buffers
            any(input -> Base.mightalias(buffer, graph_input(other, input)), values(input_names)) &&
                throw(AlgorithmGraphError("response storage must not alias pupil inputs"))
        end
        for (other_name, other_observation) in pairs(observations),
                other_graph in _observation_graphs(getproperty(graphs, other_name), other_observation)
            other_response = _observation_response(other_observation)
            for buffer in buffers
                Base.mightalias(buffer, graph_output(other_graph, other_observation.output)) &&
                    throw(AlgorithmGraphError("response storage must not alias optical outputs"))
                (other_name == name || other_response === nothing) && continue
                any(other -> Base.mightalias(buffer, other),
                    (graph_input(other_response.graph, other_response.input), graph_output(other_response.graph, other_response.output))) &&
                    throw(AlgorithmGraphError("independent responses must not share storage"))
            end
        end
    end
    exposures=NamedTuple{keys(graphs)}(map(keys(graphs)) do name
        IntensityExposure(size(graph_output(getproperty(graphs,name),getproperty(observations,name).output)),
            getproperty(exposure_durations,name);target)
    end)
    # PipeWire packets are host-owned. Keep validation and sanitation outside
    # accelerator scalar indexing, with one retained staging pair per owner.
    if target!=HostComputeDevice()
        opd=zeros(T,size(opd));amplitude=zeros(T,size(amplitude))
    end
    propagation = _prepare_external_pupil_propagation(graphs, observations, input_names)
    exposure_execution = NamedTuple{keys(graphs)}(map(keys(graphs)) do name
        observation = getproperty(observations,name)
        map(_observation_graphs(getproperty(graphs,name),observation)) do graph
            # Coordinated propagation publishes every branch on one stream.
            # Keep those images and the chopped exposure buffers there; an
            # independent fallback completes its own graph before validation.
            publisher = propagation === nothing ? graph : propagation.graph
            _prepare_external_exposure_execution(target,publisher,getproperty(exposures,name),
                graph_output(graph,observation.output),_observation_response(observation))
        end
    end)
    return PreparedExternalPupil(graphs,exposures,opd,amplitude,observations,input_names,propagation,exposure_execution,
        _ExternalPupilState(-1,0,0,nothing,0,0,0))
end

_reset_external_pupil_propagation!(::Nothing) = nothing
function _reset_external_pupil_propagation!(propagation)
    reset_graph!(propagation.graph)
    propagation.state.shared = true
    return nothing
end

function _reset_observation_graphs!(prepared)
    _reset_external_pupil_propagation!(prepared.propagation)
    for (name, graph) in pairs(prepared.graphs),
            variant in _observation_graphs(graph, getproperty(prepared.observations, name))
        reset_graph!(variant)
    end
    return nothing
end

_propagate_external_pupil!(::Nothing, prepared, start, finish) = false

function _propagate_external_pupil!(propagation, prepared, start, finish)
    # A sample may use either execution mode. Neither mode may bypass a
    # failure or an outstanding standalone step in the other retained owner.
    _stage_external_branches!(prepared)
    owner = prepared_graph_node(propagation.graph, Val(:propagation))
    # Pupil quantities were just staged identically by this sole owner. The
    # exposed joint graph still checks every prefix input on direct submission.
    propagation.state.shared = _shared_prefix_inputs_match(owner, false)
    propagation.state.shared || return false
    graph = propagation.graph
    _submit_graph_step!(graph, Base.tail(graph.nodes), _enqueue_matched_prefix!)
    _finish_pending_graph_step!(graph, () -> _publish_external_pupil_propagation!(propagation))
    return true
end

function _stage_external_branches!(prepared)
    _require_external_pupil_graph_ready(prepared.propagation.graph)
    # Tuple mapping keeps each heterogeneous graph and observation concrete.
    map(values(prepared.graphs), values(prepared.observations)) do graph, observation
        foreach(_require_external_pupil_graph_ready, _observation_graphs(graph, observation))
    end
    map(values(prepared.graphs), values(prepared.observations)) do base, observation
        foreach(_observation_graphs(base, observation)) do graph
            _stage_external_pupil!(graph, prepared)
        end
    end
    return nothing
end

function _prepare_external_pupil_publication(graph, bindings)
    return _prepare_external_pupil_publication(graph.execution, graph.target, graph.context, bindings)
end

_prepare_external_pupil_publication(execution, target, context, bindings) = bindings

function _prepare_external_pupil_publication(::_PreparedCapturedGraphExecution,
        ::AcceleratorComputeDevice{Backends.CUDABackend}, context, bindings)
    enqueue = () -> _copy_external_pupil_products!(bindings)
    capture = _with_prepared_device_execution_context(context) do
        Backends._capture_prepared_device_kernel_graph(enqueue, context)
    end
    arrays = Tuple(array for binding in bindings for array in binding)
    return (; capture, arrays)
end

function _copy_external_pupil_products!(bindings)
    for (source, destination) in bindings
        copyto_backend_async!(destination, source)
    end
    return nothing
end

function _publish_external_pupil_products!(bindings::Tuple, context)
    _copy_external_pupil_products!(bindings)
    _synchronize_context!(context)
    return nothing
end

function _publish_external_pupil_products!(publication::NamedTuple, context)
    _launch_prepared_device_graph!(publication.capture, context, publication.arrays)
    _synchronize_context_blocking!(context)
    return nothing
end

function _publish_external_pupil_propagation!(propagation)
    context = propagation.graph.context
    _with_prepared_device_execution_context(context) do
        _publish_external_pupil_products!(propagation.publication, context)
    end
    return nothing
end

function _require_external_pupil_graph_ready(graph)
    graph_failed(graph) && throw(AlgorithmGraphError(
        "external pupil propagation is stopped after a failed graph step; reset it before reuse"))
    graph_step_pending(graph) && throw(AlgorithmGraphError(
        "external pupil propagation has an outstanding graph step"))
    return nothing
end

function _stage_external_pupil!(graph, prepared)
    opd = graph_input(graph, prepared.input_names.opd)
    amplitude = graph_input(graph, prepared.input_names.amplitude)
    pupil_opd, pupil_amplitude = prepared.pupil_opd, prepared.pupil_amplitude
    _with_prepared_device_execution_context(graph.context) do
        copyto!(opd, pupil_opd)
        copyto!(amplitude, pupil_amplitude)
    end
    return nothing
end

function _validate_observation!(prepared, graph, observation, execution, shared,
        ::Val{Reuse}) where {Reuse}
    # Warmup resets the step sequence before the first sample and enables reuse
    # only for an unchanged pupil. Each variant commits its own first intensity.
    if !(shared || (Reuse && graph_step_sequence(graph) > 0))
        # A coordinated owner has already staged every branch, including
        # branches that fall back to independent execution on this sample.
        prepared.propagation === nothing && _stage_external_pupil!(graph, prepared)
        _step_graph!(graph)
    end
    intensity = graph_output(graph, observation.output)
    response = _observation_response(observation)
    if execution === nothing
        _with_prepared_device_execution_context(graph.context) do
            _validate_external_intensity!(execution, intensity, response)
        end
    else
        _validate_external_intensity!(execution, intensity, response)
    end
    return nothing
end

function _validate_observation_variants!(
        prepared, graph, observation, exposure, executions, start, finish, shared, reuse)
    if !haskey(observation, :chopping)
        return _validate_observation!(prepared, graph, observation, first(executions), shared, reuse)
    end
    chopping = observation.chopping
    first_kind = _chopped_image_kind(chopping, start, exposure.duration_ns)
    crosses_phase = first_kind !== _chopped_image_kind(chopping, finish - 1, exposure.duration_ns)
    # Keep each phase's graph and execution concrete, in model-time order.
    if first_kind === :fringed
        _validate_observation!(prepared, graph, observation, first(executions), shared, reuse)
        if crosses_phase
            _validate_observation!(prepared, chopping.unfringed, observation, last(executions), shared, reuse)
        end
    else
        _validate_observation!(prepared, chopping.unfringed, observation, last(executions), shared, reuse)
        if crosses_phase
            _validate_observation!(prepared, graph, observation, first(executions), shared, reuse)
        end
    end
    return nothing
end

@inline _synchronize_external_response!(execution, context) =
    _synchronize_graph!(execution, context)

_emit_observation!(emit::F, ::Nothing, context, name, image, metadata) where {F} =
    emit(name, image, metadata)
function _emit_observation!(emit::F, execution::_ExternalExposureExecution, context,
        name, image, metadata) where {F}
    execution.context === context && return emit(name, image, metadata)
    # Preserve the branch stream observed by user callbacks when the joint
    # publication stream owns the exposure.
    return _with_prepared_device_execution_context(context) do
        emit(name, image, metadata)
    end
end

function _exposure_metadata(pts, duration, generation, sequence, sampling, kind)
    metadata = (; pts=model_nanoseconds(pts), duration=UInt64(model_nanoseconds(duration)),
        generation, sequence, sampling_m=sampling)
    return kind === nothing ? metadata : merge(metadata, (; chopped_image_kind=kind))
end

function _integrate_observation!(emit::F, name, graph, observation, exposure, execution,
        sampling_node, timestamp, duration, generation, validated, kind=nothing) where {F}
    sampling = optical_sampling_m(prepared_graph_node(graph, sampling_node))
    intensity = graph_output(graph, observation.output)
    response = _observation_response(observation)
    callback_context = graph.context
    receive = function (image,pts,exposure,output_sequence)
        metadata = _exposure_metadata(pts, exposure, generation, output_sequence, sampling, kind)
        if response === nothing
            _emit_observation!(emit,execution,callback_context,name,image,metadata)
        else
            if execution === nothing
                input = graph_input(response.graph, response.input)
                _with_prepared_device_execution_context(response.graph.context) do
                    input .= image .* response.normalized_to_photon_rate
                end
            end
            _step_graph!(response.graph, _synchronize_external_response!)
            _emit_observation!(emit,execution,callback_context,name,graph_output(response.graph, response.output),
                merge(metadata,(;quantity=:detector_frame,frame_schema=response.frame_schema)))
        end
    end
    if execution === nothing
        _check_exposure_binding(exposure, intensity)
        return Backends._with_compute_device(compute_device(exposure.image)) do
            _integrate_intensity!(receive,exposure,intensity,timestamp,duration;
                validated, observation)
        end
    end
    return _with_prepared_device_execution_context(execution.context) do
        emitted = _integrate_intensity!(receive,exposure,intensity,timestamp,duration,execution;
            validated, observation)
        # Complete the final clear before returning the borrowed storage.
        _synchronize_context_blocking!(execution.context)
        emitted
    end
end

function _integrate_observation_variants!(emit::F, name, graph, observation, exposure,
        executions, sampling_node, timestamp, duration, generation, start, finish, can_reuse, shared) where {F}
    if !haskey(observation, :chopping)
        return _integrate_observation!(emit, name, graph, observation, exposure, first(executions),
            sampling_node, timestamp, duration, generation, can_reuse)
    end
    chopping = observation.chopping
    last_kind = _chopped_image_kind(chopping, finish - 1, exposure.duration_ns)
    emitted = false
    cursor = start
    while cursor < finish
        boundary = Base.checked_add(exposure.start_ns, exposure.duration_ns)
        stop = min(finish, boundary)
        kind = _chopped_image_kind(chopping, cursor, exposure.duration_ns)
        stamp = ModelTimestamp(cursor)
        span = ModelDuration(stop - cursor)
        validated = can_reuse && !emitted && (shared || kind === last_kind)
        phase_emitted = if kind === :fringed
            _integrate_observation!(emit, name, graph, observation, exposure, first(executions),
                sampling_node, stamp, span, generation, validated, kind)
        else
            _integrate_observation!(emit, name, chopping.unfringed, observation, exposure,
                last(executions), sampling_node, stamp, span, generation, validated, kind)
        end
        emitted |= phase_emitted
        cursor = stop
    end
    return emitted
end

# Keep each heterogeneous observation concrete while passing the result of the
# preceding callback boundary to the next observation.
function _integrate_observations!(emit::F, prepared, sampling_nodes::Tuple, sample,
        shared, can_reuse) where {F}
    isempty(sampling_nodes) && return nothing
    i = length(prepared.graphs) - length(sampling_nodes) + 1
    name = keys(prepared.graphs)[i]
    exposure = prepared.exposures[i]
    remaining = Base.tail(sampling_nodes)
    # An independent graph can write earlier intensities through custom node
    # state. Only its last product was validated after all such writes.
    validated = can_reuse && (shared || isempty(remaining))
    emitted = _integrate_observation_variants!(emit, name, prepared.graphs[i], prepared.observations[i],
        exposure, prepared.exposure_execution[i], first(sampling_nodes), sample.timestamp,
        sample.duration, sample.generation, sample.start, sample.finish, validated, shared)
    # A completed exposure ran user code that can change any later product.
    _integrate_observations!(emit, prepared, remaining, sample, shared, can_reuse && !emitted)
    return nothing
end

function _reset_external_exposure!(prepared,name,time;image=false)
    exposure = getproperty(prepared.exposures,name)
    execution = first(getproperty(prepared.exposure_execution,name))
    if execution === nothing
        reset_intensity_exposure!(exposure,time)
        if image
            Backends._with_compute_device(compute_device(exposure.image)) do
                fill!(exposure.image,0)
            end
        end
    else
        _with_prepared_device_execution_context(execution.context) do
            _reset_intensity_exposure!(exposure,time,execution)
            image && _finish_exposure!(execution,exposure)
            # An independently prepared chopped variant can use another stream.
            _synchronize_context!(execution.context)
        end
    end
    return nothing
end

"""
    step_external_pupil!(emit, prepared, opd, amplitude, timestamp, duration;
        domain, generation, sequence, lost_samples=0, interleave_callbacks=false)

Validate/copy a coherent external host pupil, propagate every ordinary AOS graph,
then integrate intensity. Validate that host values convert to finite values at
the prepared pupil precision before changing exposure or sequence state; blocked
OPD is sanitized to zero. The sample is piecewise constant over its declared
model interval and cannot exceed the shortest exposure. Sequence/time/loss gaps
or a newer generation invalidate partial exposures. Duplicate/overlapping and
older-generation samples are rejected with `false`. Different domains require
repreparation. `emit(name,image,metadata)` runs synchronously with a completed
borrowed image. Copy the image before retaining it. A callback that queues
asynchronous GPU work on its own buffers manages that work's completion.
For a complete aligned sample on a coordinated CUDA plant with frame replay, all observations
commit before the first callback. Borrow the images read-only. A callback
exception stops delivery and leaves the frame committed. Pass
`interleave_callbacks=true` when a callback must run before the next observation
is integrated. Independent paths and partial or unaligned samples always use
that observation order, including when CUDA combines the work between callbacks.
No transport or controller runs in this API.
Chopped observations classify the actual model-time exposure, not receive or
emission parity. A gap discards partial coverage without moving the phase origin.
"""
function step_external_pupil!(emit::F,prepared::PreparedExternalPupil,opd::AbstractMatrix,
        amplitude::AbstractMatrix,timestamp::ModelTimestamp,duration::ModelDuration;
        domain::NTuple{16,UInt8}, generation::UInt64, sequence::UInt64,
        lost_samples::UInt64=UInt64(0), interleave_callbacks::Bool=false) where {F}
    return _step_external_pupil!(
        emit, prepared, opd, amplitude, timestamp, duration, domain, generation, sequence,
        lost_samples, Val(false), interleave_callbacks)
end

function _step_external_pupil!(emit::F, prepared, opd, amplitude, timestamp, duration,
        domain, generation, sequence, lost_samples, reuse, interleave_callbacks=false) where {F}
    size(opd)==size(amplitude)==size(prepared.pupil_opd) || throw(DimensionMismatch("pupil sample shape"))
    Base.require_one_based_indexing(opd,amplitude)
    compute_device(opd)==compute_device(amplitude)==HostComputeDevice() ||
        throw(AlgorithmGraphError("external pupil samples must be host matrices"))
    (Base.mightalias(opd,prepared.pupil_amplitude) || Base.mightalias(amplitude,prepared.pupil_opd)) &&
        throw(AlgorithmGraphError("external pupil samples must not alias the other bound quantity"))
    span=model_nanoseconds(duration);start=model_nanoseconds(timestamp)
    0<span<=minimum(e.duration_ns for e in values(prepared.exposures)) || throw(AlgorithmGraphError("sample coverage must fit shortest exposure"))
    generation>0 && sequence>0 && any(!iszero,domain) || throw(AlgorithmGraphError("invalid pupil sample identity"))
    start >= 0 || !any(observation -> haskey(observation,:chopping),values(prepared.observations)) ||
        throw(AlgorithmGraphError("chopping requires nonnegative model timestamps"))
    finish=Base.checked_add(start,span);state=prepared.state
    if state.domain!==nothing && (domain!=state.domain || generation<state.generation ||
            (generation==state.generation && (sequence<=state.sequence || start<state.last_end_ns)))
        state.rejected+=1;return false
    end
    T = eltype(prepared.pupil_opd)
    all(eachindex(opd,amplitude)) do index
        a=amplitude[index]
        a isa Real && opd[index] isa Real && isfinite(a) && isfinite(T(a)) && a>=0 &&
            (a==0 || (isfinite(opd[index]) && isfinite(T(opd[index]))))
    end || throw(AlgorithmGraphError("pupil amplitude or transmitting OPD is invalid at the selected optical precision"))
    changed=generation!=state.generation
    if changed || start!=state.last_end_ns || sequence!=state.sequence+1 || lost_samples!=state.lost_samples
        state.discontinuities+=1
        for (name,exposure) in pairs(prepared.exposures)
            _reset_external_exposure!(prepared,name,timestamp)
            changed && (exposure.sequence=0)
        end
        changed && _reset_observation_graphs!(prepared)
        for observation in values(prepared.observations)
            response = _observation_response(observation)
            response === nothing || reset_graph!(response.graph)
        end
    end
    for index in eachindex(prepared.pupil_opd)
        a=amplitude[index]
        prepared.pupil_amplitude[index]=a
        prepared.pupil_opd[index]=a==0 ? 0 : opd[index]
    end
    sample = (; timestamp, duration, generation, start, finish)
    frame = prepared.propagation !== nothing && prepared.frames !== nothing && !interleave_callbacks &&
        span == first(prepared.exposures).duration_ns && iszero(rem(start, span)) &&
        all(e -> e.start_ns == e.next_ns == start && iszero(e.covered_ns),
            values(prepared.exposures))
    if frame
        pitches = _step_external_frame!(prepared, sample)
    elseif interleave_callbacks || !_try_external_sample!(emit, prepared, sample, prepared.frames)
        _step_external_observations!(emit, prepared, sample, reuse)
    end
    state.domain=domain;state.generation=generation;state.sequence=sequence
    state.last_end_ns=finish;state.lost_samples=lost_samples
    frame && _publish_external_frame!(emit, prepared, sample, pitches)
    return true
end

function _step_external_observations!(emit::F, prepared, sample, reuse) where {F}
    (; start, finish) = sample
    shared = _propagate_external_pupil!(prepared.propagation, prepared, start, finish)
    map(values(prepared.graphs), values(prepared.observations), values(prepared.exposures),
            values(prepared.exposure_execution)) do graph, observation, exposure, executions
        _validate_observation_variants!(
            prepared, graph, observation, exposure, executions, start, finish, shared, reuse)
    end
    _integrate_observations!(emit, prepared, prepared.sampling_nodes, sample, shared,
        prepared.readonly_sampling)
    return nothing
end

_is_stateless_optical_node(owner) = false
_is_stateless_optical_node(::_PixelIntegrationOwner) = true

function _supports_fixed_pupil_warmup(prepared, opd, amplitude)
    prepared.propagation === nothing || return false
    size(opd) == size(amplitude) == size(prepared.pupil_opd) || return false
    opd isa StridedMatrix{<:Union{Float32,Float64}} &&
        amplitude isa StridedMatrix{<:Union{Float32,Float64}} || return false
    # A response can own additional external bindings.
    all(observation -> _observation_response(observation) === nothing,
        values(prepared.observations)) || return false
    graphs = Tuple(variant for (name, graph) in pairs(prepared.graphs)
        for variant in _observation_graphs(graph, getproperty(prepared.observations, name)))
    for graph in graphs
        compute_device(graph) == HostComputeDevice() &&
            graph_execution_policy(graph) isa StreamGraphExecution &&
            isempty(graph.delayed_links) &&
            length(graph.inputs) == 2 &&
            all(node -> _is_stateless_optical_node(node.owner), values(graph.nodes)) ||
            return false
    end
    names = (prepared.input_names.opd, prepared.input_names.amplitude)
    inputs = Tuple(graph_input(graph, name) for graph in graphs for name in names)
    any(input -> Base.mightalias(opd, input) || Base.mightalias(amplitude, input), inputs) &&
        return false
    pupil_buffers = (opd, amplitude, inputs...)
    # A boundary pupil input can retain another graph's node output. Stepping
    # that producer would change its consumers' input even with a fixed sample.
    for graph in graphs, node in values(graph.nodes), output in values(node.outputs)
        any(input -> Base.mightalias(output, input), pupil_buffers) && return false
    end
    return true
end

"""
    warmup_external_pupil!(emit, prepared, opd, amplitude; domain, check=Returns(nothing))

Exercise a fresh or reset external-pupil owner with host OPD (metres) and
relative field amplitude. Advance from model time zero in steps of the greatest
common divisor of the exposure durations, for twice the longest exposure.
Require at most 4096 samples. Use the supplied synthetic acquisition domain,
generation one and consecutive sequences. Call `check()` before each sample
and forward complete exposures synchronously to `emit(name, image, metadata)`
through the usual borrowed-image contract.

Independent streamed CPU observations with supported stateless optical nodes
can reuse each phase's first intensity. Reuse requires strided Float32 or
Float64 host samples independent of graph storage, with values matching the
first sample. A graph output that shares storage with any pupil input also
requires ordinary optical stepping, as do detector responses and samples after
a pupil change. Exposure accumulation, detector responses and validation run
at their usual cadence.

Give warmup exclusive access to the prepared owner. Callbacks may copy images
and cancel by throwing. They must leave the prepared graphs, their bindings
and their output storage untouched. The prepared owner resets its optical
graphs, exposures, detector responses and input admission after warmup,
including if `check`, stepping or emission throws. The caller owns its buffers
and any copies made by `emit`.
"""
function warmup_external_pupil!(emit::F, prepared::PreparedExternalPupil,
        opd::AbstractMatrix, amplitude::AbstractMatrix;
        domain::NTuple{16,UInt8}, check=Returns(nothing)) where {F}
    prepared.state.domain === nothing ||
        throw(ArgumentError("external pupil warmup requires a fresh or reset owner"))
    try
        durations = map(exposure -> exposure.duration_ns, values(prepared.exposures))
        step = reduce(gcd, durations)
        horizon = Base.checked_mul(maximum(durations), Int64(2))
        samples = div(horizon, step)
        0 < samples <= 4096 ||
            throw(ArgumentError("external pupil warmup exceeds 4096 samples"))
        duration = ModelDuration(step)
        generation = UInt64(1)
        check()
        reuse = _supports_fixed_pupil_warmup(prepared, opd, amplitude)
        initial_opd, initial_amplitude =
            reuse ? (copy(opd), copy(amplitude)) : (nothing, nothing)
        step_external_pupil!(emit, prepared, opd, amplitude, ModelTimestamp(0), duration;
            domain, generation, sequence=UInt64(1)) ||
            throw(AlgorithmGraphError("external pupil warmup sample rejected"))
        for i in 2:samples
            check()
            timestamp = ModelTimestamp((i - 1) * step)
            sequence = UInt64(i)
            reuse = reuse && isequal(initial_opd, opd) && isequal(initial_amplitude, amplitude)
            accepted = if reuse
                _step_external_pupil!(emit, prepared, opd, amplitude, timestamp, duration,
                    domain, generation, sequence, UInt64(0), Val(true))
            else
                step_external_pupil!(emit, prepared, opd, amplitude, timestamp, duration;
                    domain, generation, sequence)
            end
            accepted || throw(AlgorithmGraphError("external pupil warmup sample rejected"))
        end
    finally
        reset_external_pupil!(prepared)
    end
    return nothing
end

"""
    reset_external_pupil!(prepared)

Reset optical and response histories, partial exposures, emitted sequences and
input-domain admission. The sole owner must stop and serialize input processing
before calling this function. The next sample establishes a fresh domain and
generation; no previous partial exposure or detector history participates.
Both chopped graph variants reset; their phase origin remains model time zero.
Transport buffers and source lifecycle remain the caller's responsibility.
"""
function reset_external_pupil!(prepared::PreparedExternalPupil)
    _reset_observation_graphs!(prepared)
    for observation in values(prepared.observations)
        response = _observation_response(observation)
        response === nothing || reset_graph!(response.graph)
    end
    for (name,exposure) in pairs(prepared.exposures)
        _reset_external_exposure!(prepared,name,ModelTimestamp(0);image=true)
        exposure.sequence = 0
        exposure.incomplete = 0
    end
    fill!(prepared.pupil_opd, 0)
    fill!(prepared.pupil_amplitude, 0)
    state = prepared.state
    state.last_end_ns = -1
    state.generation = state.sequence = 0
    state.domain = nothing
    state.lost_samples = state.discontinuities = state.rejected = 0
    return prepared
end
