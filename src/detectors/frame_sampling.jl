@inline multi_read_sampling_mode(sensor::AbstractFrameSensor) = SingleRead()

_raw_sampling_sigma(det::Detector{<:NoiseReadout}) = det.noise.sigma
_raw_sampling_sigma(det::Detector{<:NoisePhotonReadout}) = det.noise.sigma
_raw_sampling_sigma(det::Detector) = zero(eltype(det.products.frame))

function _sampling_average_cube!(out::AbstractMatrix{T}, cube::AbstractArray{T,3}) where {T}
    n_reads = size(cube, 3)
    fill!(out, zero(T))
    for read_idx in 1:n_reads
        @views out .+= cube[:, :, read_idx]
    end
    out ./= T(n_reads)
    return out
end

function _sampling_average_cube(cube::AbstractArray{T,3}) where {T}
    out = similar(cube, size(cube, 1), size(cube, 2))
    return _sampling_average_cube!(out, cube)
end

function _ensure_windowed_frame_buffer(current, det::Detector, full_frame::AbstractMatrix{T}) where {T}
    target_shape = readout_product_shape(det)
    if current === nothing || size(current) != target_shape
        buffer = similar(full_frame, target_shape...)
        fill!(buffer, zero(eltype(buffer)))
        return buffer
    end
    return current
end

function _ensure_windowed_cube_buffer(current, det::Detector, full_frame::AbstractMatrix{T}, n_reads::Int) where {T}
    target_shape = (readout_product_shape(det)..., n_reads)
    if current === nothing || size(current) != target_shape
        buffer = similar(full_frame, target_shape...)
        fill!(buffer, zero(eltype(buffer)))
        return buffer
    end
    return current
end

function _ensure_read_offsets_s_buffer(current, ::Type{T}, n_reads::Int) where {T<:AbstractFloat}
    if current === nothing || length(current) != n_reads || eltype(current) !== T
        values = FixedSizeVectorDefault{T}(undef, n_reads)
        fill!(values, zero(T))
        return values
    end
    return current
end

@kernel function copy_windowed_frame_kernel!(target, full_frame,
    row_first, col_first, n::Int, m::Int)
    i, j = @index(Global, NTuple)
    if i <= n && j <= m
        @inbounds target[i, j] =
            full_frame[row_first + i - 1, col_first + j - 1]
    end
end

@kernel function copy_windowed_cube_kernel!(target, full_cube,
    row_first, col_first, n::Int, m::Int, n_planes::Int)
    i, j, k = @index(Global, NTuple)
    if i <= n && j <= m && k <= n_planes
        @inbounds target[i, j, k] =
            full_cube[row_first + i - 1, col_first + j - 1, k]
    end
end

function _copy_windowed_frame!(target::AbstractMatrix,
    full_frame::AbstractMatrix, det::Detector)
    return _copy_windowed_frame!(execution_style(target), target,
        full_frame, det.params.readout_window)
end

function _copy_windowed_frame!(::ScalarCPUStyle, target::AbstractMatrix,
    full_frame::AbstractMatrix, window::Union{Nothing,FrameWindow})
    if window === nothing
        copyto!(target, full_frame)
    else
        copyto!(target, @view(full_frame[window.rows, window.cols]))
    end
    return target
end

function _copy_windowed_frame!(style::AcceleratorStyle,
    target::AbstractMatrix, full_frame::AbstractMatrix,
    window::Union{Nothing,FrameWindow})
    row_first = window === nothing ? 1 : first(window.rows)
    col_first = window === nothing ? 1 : first(window.cols)
    n, m = size(target)
    launch_kernel!(style, copy_windowed_frame_kernel!, target, full_frame,
        row_first, col_first, n, m; ndrange=(n, m))
    return target
end

function _copy_windowed_cube!(target::AbstractArray{T,3},
    full_cube::AbstractArray{T,3}, det::Detector) where {T}
    return _copy_windowed_cube!(execution_style(target), target,
        full_cube, det.params.readout_window)
end

function _copy_windowed_cube!(::ScalarCPUStyle,
    target::AbstractArray{T,3}, full_cube::AbstractArray{T,3},
    window::Union{Nothing,FrameWindow}) where {T}
    if window === nothing
        copyto!(target, full_cube)
    else
        copyto!(target, @view(full_cube[window.rows, window.cols, :]))
    end
    return target
end

function _copy_windowed_cube!(style::AcceleratorStyle,
    target::AbstractArray{T,3}, full_cube::AbstractArray{T,3},
    window::Union{Nothing,FrameWindow}) where {T}
    row_first = window === nothing ? 1 : first(window.rows)
    col_first = window === nothing ? 1 : first(window.cols)
    n, m, n_planes = size(target)
    launch_kernel!(style, copy_windowed_cube_kernel!, target, full_cube,
        row_first, col_first, n, m, n_planes;
        ndrange=(n, m, n_planes))
    return target
end

_multi_read_products_ready(::AbstractFrameReadoutProducts, ::Detector,
    ::Int, ::Int, ::Int) = false

function _multi_read_products_ready(products::MultiReadFrameReadoutProducts,
    det::Detector, n_ref::Int, n_sig::Int, n_reads::Int)
    output_shape = readout_product_shape(det)
    reference_frame_ready = n_ref <= 0 ? products.reference_frame === nothing :
        products.reference_frame !== nothing && size(products.reference_frame) == output_shape
    reference_cube_ready = n_ref <= 0 ? products.reference_cube === nothing :
        products.reference_cube !== nothing && size(products.reference_cube) == (output_shape..., n_ref)
    read_cube_ready = n_reads <= 1 ? products.read_cube === nothing :
        products.read_cube !== nothing && size(products.read_cube) == (output_shape..., n_reads)
    read_offsets_ready = n_reads <= 1 ? products.read_offsets_s === nothing :
        products.read_offsets_s !== nothing && length(products.read_offsets_s) == n_reads &&
        eltype(products.read_offsets_s) === eltype(det.products.frame)
    return reference_frame_ready &&
        size(products.signal_frame) == output_shape &&
        size(products.combined_frame) == output_shape &&
        reference_cube_ready &&
        products.signal_cube !== nothing &&
        size(products.signal_cube) == (output_shape..., n_sig) &&
        read_cube_ready && read_offsets_ready
end

@inline function _multi_read_workspace_ready(
    ::NoFrameReadoutWorkspace, det::Detector, ::Int, ::Int)
    return det.params.readout_window === nothing
end

function _multi_read_workspace_ready(
    workspace::MultiReadFrameReadoutWorkspace,
    det::Detector, n_ref::Int, n_sig::Int)
    det.params.readout_window === nothing && return false
    frame_shape = size(det.products.frame)
    reference_ready = n_ref <= 0 ? workspace.reference_cube === nothing :
        workspace.reference_cube !== nothing &&
        size(workspace.reference_cube) == (frame_shape..., n_ref)
    return reference_ready &&
        size(workspace.reference_average) == frame_shape &&
        size(workspace.signal_average) == frame_shape &&
        size(workspace.signal_cube) == (frame_shape..., n_sig)
end

_multi_read_workspace_ready(::AbstractFrameReadoutWorkspace, ::Detector,
    ::Int, ::Int) = false

function _ensure_multi_read_products!(sensor::AbstractFrameSensor, det::Detector)
    current = readout_products(det)
    frame = det.products.frame
    n_ref = frame_sampling_reference_reads(sensor)
    n_sig = frame_sampling_signal_reads(sensor)
    n_reads = frame_sampling_reads(sensor)
    current_workspace = det.workspace.readout
    _multi_read_products_ready(current, det, n_ref, n_sig, n_reads) &&
        _multi_read_workspace_ready(current_workspace, det, n_ref, n_sig) &&
        return det.products.readout

    reference_frame = detector_reference_frame(current)
    signal_frame = detector_signal_frame(current)
    combined_frame = detector_combined_frame(current)
    reference_cube = detector_reference_cube(current)
    signal_cube = detector_signal_cube(current)
    read_cube = detector_read_cube(current)
    read_offsets_s = detector_read_offsets_s(current)

    reference_frame = n_ref <= 0 ? nothing : _ensure_windowed_frame_buffer(reference_frame, det, frame)
    signal_frame = _ensure_windowed_frame_buffer(signal_frame, det, frame)
    combined_frame = _ensure_windowed_frame_buffer(combined_frame, det, frame)
    reference_cube = n_ref <= 0 ? nothing : _ensure_windowed_cube_buffer(reference_cube, det, frame, n_ref)
    signal_cube = _ensure_windowed_cube_buffer(signal_cube, det, frame, n_sig)
    read_cube = n_reads <= 1 ? nothing : _ensure_windowed_cube_buffer(read_cube, det, frame, n_reads)
    T = eltype(frame)
    read_offsets_s = n_reads <= 1 ? nothing : _ensure_read_offsets_s_buffer(read_offsets_s, T, n_reads)

    products = MultiReadFrameReadoutProducts(reference_frame, signal_frame,
        combined_frame, reference_cube, signal_cube, read_cube, read_offsets_s)
    workspace = if det.params.readout_window === nothing
        NoFrameReadoutWorkspace()
    else
        reference_average = similar(frame, size(frame)...)
        signal_average = similar(frame, size(frame)...)
        workspace_reference_cube = n_ref <= 0 ? nothing :
            similar(frame, size(frame)..., n_ref)
        workspace_signal_cube = similar(frame, size(frame)..., n_sig)
        fill!(reference_average, zero(eltype(reference_average)))
        fill!(signal_average, zero(eltype(signal_average)))
        workspace_reference_cube === nothing || fill!(
            workspace_reference_cube, zero(eltype(workspace_reference_cube)))
        fill!(workspace_signal_cube, zero(eltype(workspace_signal_cube)))
        MultiReadFrameReadoutWorkspace(reference_average, signal_average,
            workspace_reference_cube, workspace_signal_cube)
    end
    det.products.readout = products
    det.workspace.readout = workspace
    return det.products.readout
end

@inline function _multi_read_execution_storage(
    products::MultiReadFrameReadoutProducts,
    ::NoFrameReadoutWorkspace)
    return products.reference_frame, products.signal_frame,
        products.reference_cube, products.signal_cube
end


@inline function _multi_read_execution_storage(
    ::MultiReadFrameReadoutProducts,
    workspace::MultiReadFrameReadoutWorkspace)
    return workspace.reference_average, workspace.signal_average,
        workspace.reference_cube, workspace.signal_cube
end

@inline prepare_frame_readout_state!(::AbstractFrameSensor,
    det::Detector) = det

function sample_frame_read!(::AbstractFrameSensor, det::Detector, target::AbstractMatrix, baseline::AbstractMatrix,
    sigma, rng::AbstractRNG)
    copyto!(target, baseline)
    add_gaussian_noise!(target, det, rng, sigma)
    target .*= det.params.gain
    apply_readout_correction!(det.params.correction_model, target, det)
    return target
end

function _sampling_reference_cube!(cube::AbstractArray{T,3}, sensor::AbstractFrameSensor,
    det::Detector, sigma, rng::AbstractRNG, baseline::AbstractMatrix{T}) where {T}
    n_ref = frame_sampling_reference_reads(sensor)
    for read_idx in 1:n_ref
        fill!(baseline, zero(eltype(baseline)))
        sample_frame_read!(sensor, det, baseline, baseline, sigma, rng)
        @views copyto!(cube[:, :, read_idx], baseline)
    end
    return cube
end

function _sampling_reference_cube(sensor::AbstractFrameSensor, det::Detector, sigma, rng::AbstractRNG)
    n_ref = frame_sampling_reference_reads(sensor)
    n_ref <= 0 && return nothing
    cube = similar(det.products.frame, size(det.products.frame)..., n_ref)
    baseline = similar(det.products.frame, size(det.products.frame)...)
    return _sampling_reference_cube!(cube, sensor, det, sigma, rng, baseline)
end

function _sampling_signal_cube!(cube::AbstractArray{T,3}, sensor::AbstractFrameSensor,
    det::Detector, sigma, rng::AbstractRNG, baseline::AbstractMatrix{T}) where {T}
    n_sig = frame_sampling_signal_reads(sensor)
    for read_idx in 1:n_sig
        sample_frame_read!(sensor, det, baseline, det.products.frame, sigma, rng)
        @views copyto!(cube[:, :, read_idx], baseline)
    end
    return cube
end

function _sampling_signal_cube(sensor::AbstractFrameSensor, det::Detector, sigma, rng::AbstractRNG)
    n_sig = frame_sampling_signal_reads(sensor)
    cube = similar(det.products.frame, size(det.products.frame)..., n_sig)
    baseline = similar(det.products.frame, size(det.products.frame)...)
    return _sampling_signal_cube!(cube, sensor, det, sigma, rng, baseline)
end

function _copy_sampling_plane!(target::AbstractArray{T,3}, target_index::Int,
    source::AbstractArray{T,3}, source_index::Int) where {T}
    return _copy_sampling_plane!(execution_style(target), target, target_index,
        source, source_index)
end

function _copy_sampling_plane!(::ScalarCPUStyle, target::AbstractArray{T,3},
    target_index::Int, source::AbstractArray{T,3}, source_index::Int) where {T}
    @inbounds for j in axes(target, 2), i in axes(target, 1)
        target[i, j, target_index] = source[i, j, source_index]
    end
    return target
end

@kernel function copy_sampling_plane_kernel!(target, target_index,
    source, source_index, row_first, col_first, n::Int, m::Int)
    i, j = @index(Global, NTuple)
    if i <= n && j <= m
        @inbounds target[i, j, target_index] =
            source[row_first + i - 1, col_first + j - 1, source_index]
    end
end

function _launch_copy_sampling_plane!(style::AcceleratorStyle,
    target::AbstractArray{T,3}, target_index::Int,
    source::AbstractArray{T,3}, source_index::Int,
    row_first::Int, col_first::Int) where {T}
    n, m = size(target, 1), size(target, 2)
    launch_kernel!(style, copy_sampling_plane_kernel!, target, target_index,
        source, source_index, row_first, col_first, n, m;
        ndrange=(n, m))
    return target
end

function _copy_sampling_plane!(style::AcceleratorStyle,
    target::AbstractArray{T,3},
    target_index::Int, source::AbstractArray{T,3}, source_index::Int) where {T}
    return _launch_copy_sampling_plane!(style, target,
        target_index, source, source_index, 1, 1)
end

function _copy_windowed_sampling_plane!(target::AbstractArray{T,3},
    target_index::Int, source::AbstractArray{T,3}, source_index::Int,
    det::Detector) where {T}
    return _copy_windowed_sampling_plane!(execution_style(target), target,
        target_index, source, source_index, det.params.readout_window)
end

function _copy_windowed_sampling_plane!(::ScalarCPUStyle,
    target::AbstractArray{T,3}, target_index::Int,
    source::AbstractArray{T,3}, source_index::Int,
    ::Nothing) where {T}
    return _copy_sampling_plane!(ScalarCPUStyle(), target, target_index,
        source, source_index)
end

function _copy_windowed_sampling_plane!(::ScalarCPUStyle,
    target::AbstractArray{T,3}, target_index::Int,
    source::AbstractArray{T,3}, source_index::Int,
    window::FrameWindow) where {T}
    row_first = first(window.rows)
    col_first = first(window.cols)
    @inbounds for j in axes(target, 2), i in axes(target, 1)
        target[i, j, target_index] = source[
            row_first + i - firstindex(target, 1),
            col_first + j - firstindex(target, 2),
            source_index,
        ]
    end
    return target
end

function _copy_windowed_sampling_plane!(::AcceleratorStyle,
    target::AbstractArray{T,3}, target_index::Int,
    source::AbstractArray{T,3}, source_index::Int,
    ::Nothing) where {T}
    return _copy_sampling_plane!(execution_style(target), target, target_index,
        source, source_index)
end

function _copy_windowed_sampling_plane!(style::AcceleratorStyle,
    target::AbstractArray{T,3}, target_index::Int,
    source::AbstractArray{T,3}, source_index::Int,
    window::FrameWindow) where {T}
    return _launch_copy_sampling_plane!(style, target,
        target_index, source, source_index,
        first(window.rows), first(window.cols))
end

function _sampling_read_cube!(cube::AbstractArray{T,3}, ::AbstractFrameSensor,
    ::Nothing, signal_cube::AbstractArray{T,3}) where {T}
    for read_idx in axes(signal_cube, 3)
        _copy_sampling_plane!(cube, read_idx, signal_cube, read_idx)
    end
    return cube
end

function _sampling_read_cube!(cube::AbstractArray{T,3}, ::AbstractFrameSensor,
    reference_cube::AbstractArray{T,3}, signal_cube::AbstractArray{T,3}) where {T}
    for read_idx in axes(reference_cube, 3)
        _copy_sampling_plane!(cube, read_idx, reference_cube, read_idx)
    end
    offset = size(reference_cube, 3)
    for read_idx in axes(signal_cube, 3)
        _copy_sampling_plane!(cube, offset + read_idx, signal_cube, read_idx)
    end
    return cube
end

function _sampling_read_cube(sensor::AbstractFrameSensor, reference_cube::Union{Nothing,AbstractArray{T,3}},
    signal_cube::AbstractArray{T,3}) where {T}
    n_reads = frame_sampling_reads(sensor)
    n_reads <= 1 && return nothing
    cube = similar(signal_cube, size(signal_cube, 1), size(signal_cube, 2), n_reads)
    return _sampling_read_cube!(cube, sensor, reference_cube, signal_cube)
end

function _sampling_read_offsets_s!(offsets_s::AbstractVector{T},
    sensor::AbstractFrameSensor,
    det::Detector, n_reads::Int) where {T}
    read_duration = sampling_read_duration(sensor, size(det.products.frame), det.params.readout_window, T)
    for read_idx in 1:n_reads
        offsets_s[read_idx] = T(read_idx) * read_duration
    end
    return offsets_s
end

function _sampling_read_offsets_s(sensor::AbstractFrameSensor, det::Detector, n_reads::Int)
    n_reads <= 0 && return nothing
    T = eltype(det.products.frame)
    offsets_s = Vector{T}(undef, n_reads)
    return _sampling_read_offsets_s!(offsets_s, sensor, det, n_reads)
end

@inline _require_multi_read_buffer(buffer, ::Symbol) = buffer

function _require_multi_read_buffer(::Nothing, label::Symbol)
    throw(InvalidConfiguration(
        "prepared multi-read products require $(label) storage"))
end

function finalize_multi_read_readout_products!(sensor::AbstractFrameSensor,
    det::Detector, rng::AbstractRNG)
    products = _ensure_multi_read_products!(sensor, det)
    return _finalize_multi_read_readout_products!(products, sensor, det, rng)
end

function _finalize_multi_read_readout_products!(::AbstractFrameReadoutProducts,
    ::AbstractFrameSensor, ::Detector, ::AbstractRNG)
    throw(InvalidConfiguration(
        "prepared detector is missing multi-read readout products"))
end

function _finalize_multi_read_readout_products!(
    products::MultiReadFrameReadoutProducts, sensor::AbstractFrameSensor,
    det::Detector, rng::AbstractRNG)
    sigma = _raw_sampling_sigma(det)
    baseline = det.workspace.response_buffer
    reference_average, signal_average, workspace_reference_cube,
        workspace_signal_cube = _multi_read_execution_storage(
            products, det.workspace.readout)
    workspace_signal_cube = _require_multi_read_buffer(
        workspace_signal_cube, :signal_cube)
    reference_frame = products.reference_frame
    reference_cube = products.reference_cube
    signal_cube = _require_multi_read_buffer(products.signal_cube,
        :signal_cube)

    if !isnothing(workspace_reference_cube)
        prepared_reference_frame = _require_multi_read_buffer(reference_frame,
            :reference_frame)
        prepared_reference_cube = _require_multi_read_buffer(reference_cube,
            :reference_cube)
        _sampling_reference_cube!(workspace_reference_cube, sensor,
            det, sigma, rng, baseline)
        _sampling_average_cube!(reference_average,
            workspace_reference_cube)
        prepared_reference_frame === reference_average ||
            _copy_windowed_frame!(prepared_reference_frame,
                reference_average, det)
        prepared_reference_cube === workspace_reference_cube ||
            _copy_windowed_cube!(prepared_reference_cube,
                workspace_reference_cube, det)
    end

    _sampling_signal_cube!(workspace_signal_cube, sensor, det,
        sigma, rng, baseline)
    _sampling_average_cube!(signal_average, workspace_signal_cube)
    products.signal_frame === signal_average ||
        _copy_windowed_frame!(products.signal_frame, signal_average, det)
    signal_cube === workspace_signal_cube ||
        _copy_windowed_cube!(signal_cube, workspace_signal_cube, det)

    if !isnothing(reference_frame)
        products.combined_frame .= products.signal_frame .- reference_frame
        det.products.frame .= signal_average .- reference_average
    else
        copyto!(products.combined_frame, products.signal_frame)
        det.products.frame .= signal_average
    end

    read_cube = products.read_cube
    if !isnothing(read_cube)
        read_offsets_s = _require_multi_read_buffer(products.read_offsets_s,
            :read_offsets_s)
        _sampling_read_cube!(read_cube, sensor, reference_cube, signal_cube)
        _sampling_read_offsets_s!(read_offsets_s, sensor, det, size(read_cube, 3))
    end
    return products
end

function _up_the_ramp_products_ready(products::UpTheRampReadoutProducts,
    det::Detector, n_reads::Int)
    output_shape = readout_product_shape(det)
    return size(products.slope_frame) == output_shape &&
        size(products.intercept_frame) == output_shape &&
        size(products.integrated_frame) == output_shape &&
        size(products.read_cube) == (output_shape..., n_reads) &&
        length(products.read_offsets_s) == n_reads
end

_up_the_ramp_products_ready(::AbstractFrameReadoutProducts, det::Detector,
    n_reads::Int) = false

@inline function _up_the_ramp_workspace_ready(
    ::NoFrameReadoutWorkspace, det::Detector, ::Int)
    return det.params.readout_window === nothing
end

function _up_the_ramp_workspace_ready(
    workspace::UpTheRampReadoutWorkspace, det::Detector, n_reads::Int)
    det.params.readout_window === nothing && return false
    frame_shape = size(det.products.frame)
    return size(workspace.slope) == frame_shape &&
        size(workspace.intercept) == frame_shape &&
        size(workspace.integrated) == frame_shape &&
        size(workspace.cube) == (frame_shape..., n_reads)
end

_up_the_ramp_workspace_ready(::AbstractFrameReadoutWorkspace, ::Detector,
    ::Int) = false

function _ramp_acquisition_kind(acquisition::Symbol)
    acquisition === :synthesized_final_charge &&
        return SynthesizedFinalChargeRamp
    acquisition === :scheduled_evolving_charge &&
        return ScheduledEvolvingChargeRamp
    throw(InvalidConfiguration(
        "ramp acquisition must be :synthesized_final_charge or " *
        ":scheduled_evolving_charge"))
end

function ensure_up_the_ramp_products!(det::Detector, n_reads::Int;
    acquisition::Symbol=:synthesized_final_charge)
    current = readout_products(det)
    acquisition_kind = _ramp_acquisition_kind(acquisition)
    if _up_the_ramp_products_ready(current, det, n_reads) &&
        _up_the_ramp_workspace_ready(det.workspace.readout, det, n_reads)
        current.acquisition_kind = acquisition_kind
        return current
    end

    frame = det.products.frame
    output_shape = readout_product_shape(det)
    frame_shape = size(frame)
    slope_frame = similar(frame, output_shape...)
    intercept_frame = similar(frame, output_shape...)
    integrated_frame = similar(frame, output_shape...)
    read_cube = similar(frame, output_shape..., n_reads)
    read_offsets_s = FixedSizeVectorDefault{eltype(frame)}(undef, n_reads)

    products = UpTheRampReadoutProducts(slope_frame, intercept_frame,
        integrated_frame, read_cube, read_offsets_s, acquisition_kind)
    fill!(slope_frame, zero(eltype(slope_frame)))
    fill!(intercept_frame, zero(eltype(intercept_frame)))
    fill!(integrated_frame, zero(eltype(integrated_frame)))
    fill!(read_cube, zero(eltype(read_cube)))
    fill!(read_offsets_s, zero(eltype(read_offsets_s)))
    workspace = if det.params.readout_window === nothing
        NoFrameReadoutWorkspace()
    else
        workspace_slope = similar(frame, frame_shape...)
        workspace_intercept = similar(frame, frame_shape...)
        workspace_integrated = similar(frame, frame_shape...)
        workspace_cube = similar(frame, frame_shape..., n_reads)
        fill!(workspace_slope, zero(eltype(workspace_slope)))
        fill!(workspace_intercept, zero(eltype(workspace_intercept)))
        fill!(workspace_integrated, zero(eltype(workspace_integrated)))
        fill!(workspace_cube, zero(eltype(workspace_cube)))
        UpTheRampReadoutWorkspace(workspace_slope, workspace_intercept,
            workspace_integrated, workspace_cube)
    end
    det.products.readout = products
    det.workspace.readout = workspace
    return products
end


@inline function _up_the_ramp_execution_storage(
    products::UpTheRampReadoutProducts, ::NoFrameReadoutWorkspace)
    return products.slope_frame, products.intercept_frame,
        products.integrated_frame, products.read_cube
end


@inline function _up_the_ramp_execution_storage(
    ::UpTheRampReadoutProducts, workspace::UpTheRampReadoutWorkspace)
    return workspace.slope, workspace.intercept, workspace.integrated,
        workspace.cube
end

function validate_up_the_ramp_schedule(sensor::AbstractFrameSensor,
    frame_shape::Tuple{Int,Int}, window::Union{Nothing,FrameWindow},
    mode::UpTheRampSampling, exposure_duration::Real,
    ::Type{T}) where {T<:AbstractFloat}
    read_duration = sampling_read_duration(sensor, frame_shape, window, T)
    read_spacing = T(exposure_duration) / T(mode.n_reads - 1)
    read_duration <= read_spacing + eps(read_spacing) || throw(InvalidConfiguration(
        "up-the-ramp read_duration must not exceed the spacing between reads"))
    return read_spacing
end

function validate_up_the_ramp_schedule(sensor::AbstractFrameSensor, det::Detector,
    mode::UpTheRampSampling, exposure_duration::Real)
    T = eltype(det.products.frame)
    return validate_up_the_ramp_schedule(sensor, size(det.products.frame),
        det.params.readout_window, mode, exposure_duration, T)
end

function _fill_up_the_ramp_read_offsets_s!(offsets_s::AbstractVector{T},
    exposure_duration::Real) where {T<:AbstractFloat}
    n_reads = length(offsets_s)
    dt = T(exposure_duration) / T(n_reads - 1)
    for read_idx in eachindex(offsets_s)
        offsets_s[read_idx] = T(read_idx - firstindex(offsets_s)) * dt
    end
    offsets_s[end] = T(exposure_duration)
    return offsets_s
end

function _sample_up_the_ramp_cube!(cube::AbstractArray{T,3},
    sensor::AbstractFrameSensor, det::Detector, sigma, rng::AbstractRNG) where {T}
    n_reads = size(cube, 3)
    denominator = T(n_reads - 1)
    for read_idx in 1:n_reads
        fraction = T(read_idx - 1) / denominator
        target = @view cube[:, :, read_idx]
        @. target = fraction * det.products.frame
        add_gaussian_noise!(target, det, rng, sigma)
        target .*= det.params.gain
        apply_readout_correction!(det.params.correction_model, target, det)
    end
    return cube
end

@kernel function fit_up_the_ramp_kernel!(integrated, slope, intercept, cube,
    dt, mean_time, inv_denominator, inv_n_reads, exposure_duration,
    n_reads::Int, n::Int, m::Int)
    i, j = @index(Global, NTuple)
    if i <= n && j <= m
        sum_y = zero(eltype(slope))
        centered_dot = zero(eltype(slope))
        @inbounds for read_idx in 1:n_reads
            centered_time = (read_idx - 1) * dt - mean_time
            value = cube[i, j, read_idx]
            sum_y += value
            centered_dot = muladd(centered_time, value, centered_dot)
        end
        fitted_slope = centered_dot * inv_denominator
        fitted_intercept = sum_y * inv_n_reads - fitted_slope * mean_time
        @inbounds begin
            slope[i, j] = fitted_slope
            intercept[i, j] = fitted_intercept
            integrated[i, j] = fitted_slope * exposure_duration
        end
    end
end

function _up_the_ramp_fit_coefficients(::Type{T}, n_reads::Int,
    exposure_duration::Real) where {T<:AbstractFloat}
    exposure = T(exposure_duration)
    n = T(n_reads)
    dt = exposure / T(n_reads - 1)
    mean_time = exposure / T(2)
    denominator = exposure * exposure * n * (n + one(T)) /
        (T(12) * (n - one(T)))
    return dt, mean_time, inv(denominator), inv(n), exposure
end

function _fit_up_the_ramp!(::ScalarCPUStyle, integrated::AbstractMatrix{T},
    slope::AbstractMatrix{T}, intercept::AbstractMatrix{T},
    cube::AbstractArray{T,3}, exposure_duration::Real) where {T<:AbstractFloat}
    n_reads = size(cube, 3)
    dt, mean_time, inv_denominator, inv_n_reads, exposure =
        _up_the_ramp_fit_coefficients(T, n_reads, exposure_duration)
    @inbounds for j in axes(slope, 2), i in axes(slope, 1)
        sum_y = zero(T)
        centered_dot = zero(T)
        for read_idx in 1:n_reads
            centered_time = T(read_idx - 1) * dt - mean_time
            value = cube[i, j, read_idx]
            sum_y += value
            centered_dot = muladd(centered_time, value, centered_dot)
        end
        fitted_slope = centered_dot * inv_denominator
        slope[i, j] = fitted_slope
        intercept[i, j] = sum_y * inv_n_reads - fitted_slope * mean_time
        integrated[i, j] = fitted_slope * exposure
    end
    return integrated
end

function _fit_up_the_ramp!(style::AcceleratorStyle,
    integrated::AbstractMatrix{T}, slope::AbstractMatrix{T},
    intercept::AbstractMatrix{T}, cube::AbstractArray{T,3},
    exposure_duration::Real) where {T<:AbstractFloat}
    n_reads = size(cube, 3)
    dt, mean_time, inv_denominator, inv_n_reads, exposure =
        _up_the_ramp_fit_coefficients(T, n_reads, exposure_duration)
    n, m = size(slope)
    launch_kernel!(style, fit_up_the_ramp_kernel!, integrated, slope, intercept,
        cube, dt, mean_time, inv_denominator, inv_n_reads, exposure, n_reads,
        n, m; ndrange=(n, m))
    return integrated
end

function _scheduled_up_the_ramp_fit_coefficients(
    read_offsets_s::AbstractVector{T}, exposure_duration::Real) where {T<:AbstractFloat}
    n_reads = length(read_offsets_s)
    sum_time = zero(T)
    @inbounds for read_index in eachindex(read_offsets_s)
        sum_time += read_offsets_s[read_index]
    end
    inv_n_reads = inv(T(n_reads))
    mean_time = sum_time * inv_n_reads
    denominator = zero(T)
    @inbounds for read_index in eachindex(read_offsets_s)
        centered_time = read_offsets_s[read_index] - mean_time
        denominator = muladd(centered_time, centered_time, denominator)
    end
    return mean_time, inv(denominator), inv_n_reads, T(exposure_duration)
end

function _fit_scheduled_up_the_ramp!(::ScalarCPUStyle,
    integrated::AbstractMatrix{T}, slope::AbstractMatrix{T},
    intercept::AbstractMatrix{T}, cube::AbstractArray{T,3},
    read_offsets_s::AbstractVector{T}, exposure_duration::Real) where {T<:AbstractFloat}
    mean_time, inv_denominator, inv_n_reads, exposure =
        _scheduled_up_the_ramp_fit_coefficients(read_offsets_s, exposure_duration)
    @inbounds for j in axes(slope, 2), i in axes(slope, 1)
        sum_y = zero(T)
        centered_dot = zero(T)
        for read_index in eachindex(read_offsets_s)
            value = cube[i, j, read_index]
            sum_y += value
            centered_dot = muladd(read_offsets_s[read_index] - mean_time, value,
                centered_dot)
        end
        fitted_slope = centered_dot * inv_denominator
        slope[i, j] = fitted_slope
        intercept[i, j] = sum_y * inv_n_reads - fitted_slope * mean_time
        integrated[i, j] = fitted_slope * exposure
    end
    return integrated
end

function _fit_scheduled_up_the_ramp!(::AcceleratorStyle,
    integrated::AbstractMatrix{T}, slope::AbstractMatrix{T},
    intercept::AbstractMatrix{T}, cube::AbstractArray{T,3},
    read_offsets_s::AbstractVector{T}, exposure_duration::Real) where {T<:AbstractFloat}
    mean_time, inv_denominator, inv_n_reads, exposure =
        _scheduled_up_the_ramp_fit_coefficients(read_offsets_s, exposure_duration)
    fill!(slope, zero(T))
    fill!(intercept, zero(T))
    @inbounds for read_index in eachindex(read_offsets_s)
        centered_time = read_offsets_s[read_index] - mean_time
        @views @. slope = muladd(centered_time,
            cube[:, :, read_index], slope)
        @views @. intercept = intercept + cube[:, :, read_index]
    end
    @. slope *= inv_denominator
    @. intercept = intercept * inv_n_reads - slope * mean_time
    @. integrated = slope * exposure
    return integrated
end

function finalize_scheduled_up_the_ramp_readout_products!(
    products::UpTheRampReadoutProducts, det::Detector,
    exposure_duration::Real)
    slope, intercept, integrated, cube = _up_the_ramp_execution_storage(
        products, det.workspace.readout)
    _fit_scheduled_up_the_ramp!(execution_style(integrated),
        integrated, slope, intercept, cube,
        products.read_offsets_s, exposure_duration)

    if det.params.readout_window !== nothing
        _copy_windowed_frame!(products.slope_frame, slope, det)
        _copy_windowed_frame!(products.intercept_frame, intercept, det)
        _copy_windowed_frame!(products.integrated_frame, integrated, det)
    end

    copyto!(det.products.frame, integrated)
    return products
end

function finalize_up_the_ramp_readout_products!(mode::UpTheRampSampling,
    sensor::AbstractFrameSensor, det::Detector, rng::AbstractRNG,
    exposure_duration::Real)
    validate_up_the_ramp_schedule(sensor, det, mode, exposure_duration)
    products = ensure_up_the_ramp_products!(det, mode.n_reads)
    slope, intercept, integrated, cube = _up_the_ramp_execution_storage(
        products, det.workspace.readout)
    _fill_up_the_ramp_read_offsets_s!(products.read_offsets_s, exposure_duration)
    _sample_up_the_ramp_cube!(cube, sensor, det,
        _raw_sampling_sigma(det), rng)
    _fit_up_the_ramp!(execution_style(integrated),
        integrated, slope, intercept, cube, exposure_duration)

    if det.params.readout_window !== nothing
        _copy_windowed_frame!(products.slope_frame, slope, det)
        _copy_windowed_frame!(products.intercept_frame, intercept, det)
        _copy_windowed_frame!(products.integrated_frame, integrated, det)
        _copy_windowed_cube!(products.read_cube, cube, det)
    end

    copyto!(det.products.frame, integrated)
    return products
end
