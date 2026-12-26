apply_response!(::NullFrameResponse, det::Detector) = det.products.frame

function apply_response!(model::AbstractFrameResponse, det::Detector)
    return apply_response!(execution_style(det.products.frame), model, det.products.frame, det.workspace.response_buffer)
end

@inline presampling_response_input!(::NullFrameResponse, det::Detector,
    input::AbstractMatrix) = input

function presampling_response_input!(model::AbstractFrameResponse, det::Detector,
    input::AbstractMatrix)
    det.params.psf_sampling == 1 || throw(InvalidConfiguration(
        "a non-null detector response currently requires psf_sampling == 1; " *
        "prepare an explicit optical-grid mapping before detector acquisition"))
    copyto!(det.workspace.presampling_buffer, input)
    apply_response!(execution_style(det.workspace.presampling_buffer), model,
        det.workspace.presampling_buffer, det.workspace.presampling_scratch)
    return det.workspace.presampling_buffer
end

function _apply_separable_response!(::ScalarCPUStyle, frame::AbstractMatrix, scratch::AbstractMatrix,
    kernel_y::AbstractVector, kernel_x::AbstractVector)
    n, m = size(frame)
    radius_x = fld(length(kernel_x), 2)
    radius_y = fld(length(kernel_y), 2)
    zero_t = zero(eltype(frame))
    @inbounds for j in 1:m
        for i in 1:n
            scratch[i, j] = zero_t
        end
        for kk in eachindex(kernel_x)
            jj = j - (kk - radius_x - 1)
            1 <= jj <= m || continue
            weight = kernel_x[kk]
            for i in 1:n
                scratch[i, j] += weight * frame[i, jj]
            end
        end
    end
    @inbounds for j in 1:m
        for i in 1:n
            frame[i, j] = zero_t
        end
        for kk in eachindex(kernel_y)
            offset = kk - radius_y - 1
            weight = kernel_y[kk]
            for i in 1:n
                ii = i - offset
                1 <= ii <= n || continue
                frame[i, j] += weight * scratch[ii, j]
            end
        end
    end
    return frame
end

function _apply_separable_response!(style::AcceleratorStyle, frame::AbstractMatrix, scratch::AbstractMatrix,
    kernel_y::AbstractVector, kernel_x::AbstractVector)
    n, m = size(frame)
    radius_x = fld(length(kernel_x), 2)
    radius_y = fld(length(kernel_y), 2)
    launch_kernel_async!(style, separable_response_rows_kernel!, scratch, frame, kernel_x, radius_x, n, m, length(kernel_x); ndrange=(n, m))
    launch_kernel_async!(style, separable_response_cols_kernel!, frame, scratch, kernel_y, radius_y, n, m, length(kernel_y); ndrange=(n, m))
    return frame
end

function apply_response!(style::AbstractExecutionStyle, model::GaussianPixelResponse, frame::AbstractMatrix, scratch::AbstractMatrix)
    return _apply_separable_response!(style, frame, scratch, model.kernel, model.kernel)
end

function apply_response!(::ScalarCPUStyle, model::SampledFrameResponse, frame::AbstractMatrix, scratch::AbstractMatrix)
    n, m = size(frame)
    kn, km = size(model.kernel)
    radius_i = fld(kn, 2)
    radius_j = fld(km, 2)
    fill!(scratch, zero(eltype(scratch)))
    @inbounds for ki in 1:kn
        offset_i = ki - radius_i - 1
        for kj in 1:km
            offset_j = kj - radius_j - 1
            weight = model.kernel[ki, kj]
            for j in 1:m
                jj = j - offset_j
                1 <= jj <= m || continue
                for i in 1:n
                    ii = i - offset_i
                    1 <= ii <= n || continue
                    scratch[i, j] += weight * frame[ii, jj]
                end
            end
        end
    end
    copyto!(frame, scratch)
    return frame
end

function apply_response!(style::AcceleratorStyle, model::SampledFrameResponse, frame::AbstractMatrix, scratch::AbstractMatrix)
    n, m = size(frame)
    kn, km = size(model.kernel)
    radius_i = fld(kn, 2)
    radius_j = fld(km, 2)
    launch_kernel_async!(style, sampled_response_kernel!, scratch, frame, model.kernel, radius_i, radius_j, n, m, kn, km; ndrange=(n, m))
    copyto!(frame, scratch)
    return frame
end

function apply_response!(style::AbstractExecutionStyle, model::RectangularPixelAperture, frame::AbstractMatrix, scratch::AbstractMatrix)
    return _apply_separable_response!(style, frame, scratch, model.kernel_y, model.kernel_x)
end

apply_charge_coupling!(::NullChargeCoupling, det::Detector) = det.products.frame

function apply_charge_coupling!(model::InterpixelCapacitance, det::Detector)
    return apply_response!(model.response, det)
end

function ensure_buffers!(det::Detector, n_in::Int, m_in::Int, n_mid::Int,
    m_mid::Int, n_out::Int, m_out::Int)
    window = det.params.readout_window === nothing ? nothing :
        validate_readout_window(det.params.readout_window, n_out, m_out)
    out_rows = window === nothing ? n_out : length(window.rows)
    out_cols = window === nothing ? m_out : length(window.cols)
    if size(det.products.frame) != (n_out, m_out)
        det.products.frame = similar(det.products.frame, n_out, m_out)
        fill!(det.products.frame, zero(eltype(det.products.frame)))
    end
    if size(det.workspace.presampling_buffer) != (n_in, m_in)
        det.workspace.presampling_buffer = similar(det.workspace.presampling_buffer,
            n_in, m_in)
    end
    if size(det.workspace.presampling_scratch) != (n_in, m_in)
        det.workspace.presampling_scratch = similar(det.workspace.presampling_scratch,
            n_in, m_in)
    end
    if size(det.workspace.response_buffer) != (n_out, m_out)
        det.workspace.response_buffer = similar(det.workspace.response_buffer, n_out, m_out)
    end
    if size(det.workspace.bin_buffer) != (n_mid, m_mid)
        det.workspace.bin_buffer = similar(det.workspace.bin_buffer, n_mid, m_mid)
    end
    if size(det.workspace.noise_buffer) != (n_out, m_out)
        det.workspace.noise_buffer = similar(det.workspace.noise_buffer, n_out, m_out)
    end
    if size(det.workspace.noise_buffer_host) != (n_out, m_out)
        det.workspace.noise_buffer_host = Matrix{eltype(det.workspace.noise_buffer_host)}(undef, n_out, m_out)
    end
    if size(det.state.accum_buffer) != (n_out, m_out)
        det.state.accum_buffer = similar(det.state.accum_buffer, n_out, m_out)
        fill!(det.state.accum_buffer, zero(eltype(det.state.accum_buffer)))
        det.state.integrated_time = zero(det.state.integrated_time)
        det.state.readout_ready = true
    end
    if size(det.state.latent_buffer) != (n_out, m_out)
        det.state.latent_buffer = similar(det.state.latent_buffer, n_out, m_out)
        fill!(det.state.latent_buffer, zero(eltype(det.state.latent_buffer)))
    end
    if det.products.output_buffer !== nothing && size(det.products.output_buffer) != (out_rows, out_cols)
        det.products.output_buffer = similar(det.products.output_buffer, out_rows, out_cols)
        fill!(det.products.output_buffer, zero(eltype(det.products.output_buffer)))
    end
    if det.workspace.output_buffer_host !== nothing &&
        size(det.workspace.output_buffer_host) != (out_rows, out_cols)
        det.workspace.output_buffer_host = similar(det.workspace.output_buffer_host,
            out_rows, out_cols)
        fill!(det.workspace.output_buffer_host, zero(eltype(det.workspace.output_buffer_host)))
    end
    return det
end

function detector_frame_shape(det::Detector, input_shape::Tuple{Int,Int})
    n_in, m_in = input_shape
    sampling = det.params.psf_sampling
    binning = det.params.binning
    if sampling < 1 || binning < 1
        throw(InvalidConfiguration("psf_sampling and binning must be >= 1"))
    end
    if n_in % sampling != 0 || m_in % sampling != 0
        throw(DimensionMismatchError("psf_sampling must evenly divide input dimensions"))
    end
    n_mid = div(n_in, sampling)
    m_mid = div(m_in, sampling)
    if n_mid % binning != 0 || m_mid % binning != 0
        throw(DimensionMismatchError("binning must evenly divide sampled dimensions"))
    end
    return div(n_mid, binning), div(m_mid, binning)
end

function prepare_detector_buffers!(det::Detector,
    input_shape::Tuple{Int,Int})
    n_in, m_in = input_shape
    n_out, m_out = detector_frame_shape(det, input_shape)
    n_mid = div(n_in, det.params.psf_sampling)
    m_mid = div(m_in, det.params.psf_sampling)
    ensure_buffers!(det, n_in, m_in, n_mid, m_mid, n_out, m_out)
    return det
end

function detector_output_shape(det::Detector, input_shape::Tuple{Int,Int})
    n_out, m_out = detector_frame_shape(det, input_shape)
    window = det.params.readout_window === nothing ? nothing : validate_readout_window(det.params.readout_window, n_out, m_out)
    return window === nothing ? (n_out, m_out) : (length(window.rows), length(window.cols))
end

@inline _can_fill_frame_directly(frame, bin_buffer, sampled_rate, input,
    qe, rate_scale) = false

# Compare the entire dense parent conservatively. Independently wrapped,
# partially overlapping arrays can have distinct Julia allocation identities.
@inline _frame_storage_disjoint(buffer::Matrix, storage) = false
@inline function _frame_storage_disjoint(buffer::Matrix, storage::Matrix)
    a, b = UInt(pointer(buffer)), UInt(pointer(storage))
    return a <= b ? b - a >= sizeof(buffer) : a - b >= sizeof(storage)
end

@inline function _can_fill_frame_directly(frame::Matrix{T},
    bin_buffer::Matrix{T}, sampled_rate::StridedMatrix{T}, input::StridedMatrix,
    qe::Real, rate_scale::Real) where {T}
    storage = parent(sampled_rate)
    axes(sampled_rate) == axes(frame) || return false
    _frame_storage_disjoint(frame, storage) || return false
    _frame_storage_disjoint(bin_buffer, storage) || return false
    # A presampling response can redirect the source away from caller-visible
    # bin storage that the ordinary path would still write.
    return sampled_rate === input || _frame_storage_disjoint(bin_buffer, parent(input))
end

@kernel function _copy_scaled_frame_kernel!(frame, source, scale, count::Int)
    index = @index(Global, Linear)
    if index <= count
        @inbounds frame[index] = source[index] * scale
    end
end

@inline _copy_frame!(frame, source) = copyto!(frame, source)
@inline _scale_frame!(frame, scale) = (frame .*= scale; frame)

@inline function _copy_scaled_frame!(frame, source, scale)
    _copy_frame!(frame, source)
    return _scale_frame!(frame, scale)
end

function fill_frame!(det::Detector,
    photon_arrival_rate::AbstractMatrix{T}, exposure_duration::Real, qe,
    rate_scale) where {T}
    n_in, m_in = size(photon_arrival_rate)
    sampling = det.params.psf_sampling
    binning = det.params.binning
    prepare_detector_buffers!(det, (n_in, m_in))

    sampled_rate = presampling_response_input!(det.params.response_model,
        det, photon_arrival_rate)
    frame = det.products.frame
    bin_buffer = det.workspace.bin_buffer
    scale = qe * exposure_duration * rate_scale
    if sampling == 1 && binning == 1 &&
        _can_fill_frame_directly(frame, bin_buffer, sampled_rate,
            photon_arrival_rate, qe, rate_scale)
        @. frame = sampled_rate * scale
        return frame
    end
    return _bin_frame!(frame, bin_buffer, sampled_rate, sampling, binning, scale)
end

@inline function _bin_frame!(frame, bin_buffer, sampled_rate, sampling, binning, scale)
    if sampling > 1
        bin2d!(bin_buffer, sampled_rate, sampling)
        _scale_frame!(bin_buffer, scale)
    else
        _copy_scaled_frame!(bin_buffer, sampled_rate, scale)
    end
    if binning > 1
        bin2d!(frame, bin_buffer, binning)
    else
        _copy_frame!(frame, bin_buffer)
    end
    return frame
end

fill_frame!(det::Detector, photon_arrival_rate::AbstractMatrix{T},
    exposure_duration::Real, qe) where {T} =
    fill_frame!(det, photon_arrival_rate, exposure_duration, qe,
        one(eltype(det.products.frame)))
fill_frame!(det::Detector, photon_arrival_rate::AbstractMatrix{T},
    exposure_duration::Real) where {T} =
    fill_frame!(det, photon_arrival_rate, exposure_duration, det.params.qe)
fill_frame!(det::Detector, photon_arrival_rate::AbstractMatrix{T}) where {T} =
    fill_frame!(det, photon_arrival_rate, det.params.exposure_duration)
