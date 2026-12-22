function ensure_lgs_kernels!(model::ShackHartmannOptics,
    src::LGSSource,
    pupil_dimensions::NTuple{2,Int}, pupil_diameter::Real,
    pupil_sampling::NTuple{2,<:Real}, pupil_origin::NTuple{2,<:Real},
    wavelength_m::Real)
    profile = src.params.sodium_layer_profile
    if profile === nothing
        return model
    end
    propagation = microlens_propagation_workspace(model.propagation)
    pad = size(propagation.intensity, 1)
    n_sub = n_lenslets(model)
    pixel_scale = lgs_pixel_scale(
        pupil_diameter / n_sub,
        propagation.effective_padding,
        wavelength_m,
    )
    tag = lgs_kernel_signature(
        src,
        pad,
        n_sub,
        pixel_scale,
        eltype(propagation.intensity),
        pupil_dimensions,
        pupil_diameter,
        pupil_sampling,
        pupil_origin;
        wavelength_m,
        model=:per_subaperture,
        threshold=sh_threshold_convolution(model),
    )
    convolution_side = 2 * pad
    if size(propagation.lgs_kernel_fft, 1) == convolution_side &&
        size(propagation.lgs_kernel_fft, 3) == n_sub * n_sub &&
        propagation.lgs_kernel_tag == tag
        return model
    end
    kernels = lgs_spot_kernels_fft(
        pupil_diameter, model, src, convolution_side, wavelength_m)
    if size(propagation.lgs_fft_stack) != size(kernels)
        stack = similar(kernels)
        fft_plan = _plan_resizable_fft!(plan_repeated_fft_backend!, stack, (1, 2))
        ifft_plan = _plan_resizable_fft!(plan_repeated_ifft_backend!, stack, (1, 2))
        propagation.lgs_fft_stack = stack
        propagation.lgs_fft_plan = fft_plan
        propagation.lgs_ifft_plan = ifft_plan
    end
    propagation.lgs_kernel_fft = kernels
    propagation.lgs_kernel_tag = tag
    return model
end

function apply_lgs_convolution!(intensity::AbstractMatrix{T}, kernels_fft::AbstractArray{Complex{T},3},
    fft_buffer::AbstractMatrix{Complex{T}}, fft_plan, ifft_plan, idx::Int) where {T<:AbstractFloat}
    if size(kernels_fft, 3) < idx
        return intensity
    end
    kernel = @view kernels_fft[:, :, idx]
    apply_lgs_convolution!(intensity, kernel, fft_buffer, fft_plan, ifft_plan)
    return intensity
end

function lgs_spot_kernels_fft(pupil_diameter::Real,
    model::ShackHartmannOptics, src::LGSSource, pad::Int,
    wavelength_m::Real)
    propagation = microlens_propagation_workspace(model.propagation)
    T = eltype(propagation.intensity)
    n_sub = n_lenslets(model)
    profile = src.params.sodium_layer_profile
    altitudes = profile.altitudes_m
    weights = profile.relative_weights
    if length(altitudes) == 0
        return similar(propagation.fft_buffer, Complex{T}, 0, 0, 0)
    end

    pitch = pupil_diameter / n_sub
    pixel_scale = lgs_pixel_scale(pitch, propagation.effective_padding, wavelength_m)
    fwhm_px = src.params.fwhm_spot_up / pixel_scale
    sigma_px = fwhm_px / (2 * sqrt(2 * log(T(2))))
    center = _lgs_kernel_center(pad)

    outer_center = pitch * (n_sub - 1) / 2
    lenslet_centers = range(-outer_center, outer_center; length=n_sub)
    kernels_fft = similar(propagation.fft_buffer, Complex{T}, pad, pad,
        n_sub * n_sub)

    focus_inverse_altitude = _lgs_focus_inverse_altitude(altitudes, weights)

    total_weight = sum(weights)
    threshold = sh_threshold_convolution(model)
    idx = 1
    kernel = Matrix{T}(undef, pad, pad)
    fft_buffer = similar(propagation.fft_buffer, pad, pad)
    fft_plan = plan_repeated_fft_backend!(fft_buffer)
    for iy in 1:n_sub, ix in 1:n_sub
        _sh_lgs_spot_kernel!(kernel, src, altitudes, weights, total_weight,
            pixel_scale, sigma_px, center, lenslet_centers[ix], lenslet_centers[iy],
            focus_inverse_altitude, threshold)
        _copy_lgs_kernel_to_fft!(execution_style(fft_buffer), fft_buffer, kernel)
        execute_fft_plan!(fft_buffer, fft_plan)
        @views kernels_fft[:, :, idx] .= fft_buffer
        idx += 1
    end

    return kernels_fft
end


# Normalize each layer on the whole sampled angular lattice. For σ ≥ 2,
# the integral and the discrete Gaussian sum differ by less than Float64
# precision (the leading Poisson summation correction is exp(-2π²σ²)).
function _sh_gaussian_sum(sigma, center)
    sigma >= 2 && return sqrt(2π) * sigma
    offset = center - round(center)
    radius = max(1, ceil(Int, 8 * sigma))
    # Factor out the nearest sample to avoid underflow for narrow Gaussians.
    return sum(j -> exp(-((j - offset)^2 - offset^2) / (2 * sigma^2)),
        -radius:radius)
end

function _sh_lgs_spot_kernel!(kernel, src, altitudes, weights, total_weight,
    pixel_scale, sigma, center, x_subap, y_subap, focus_inverse_altitude, threshold)
    fill!(kernel, 0)
    side = size(kernel, 1)
    pixels_per_radian = ARCSEC_PER_RAD / pixel_scale
    @inbounds for k in eachindex(altitudes, weights)
        iszero(weights[k]) && continue
        dx, dy = _lgs_layer_shift(src, x_subap, y_subap, altitudes[k],
            focus_inverse_altitude, pixels_per_radian)
        cx, cy = center + dx, center + dy
        weight = weights[k] / total_weight
        if iszero(sigma) || iszero(sigma^2)
            if 1.5 <= cx <= side + 0.5 && 1.5 <= cy <= side + 0.5
                kernel[round(Int, cx), round(Int, cy)] += weight
            end
        else
            norm = weight / (_sh_gaussian_sum(sigma, cx) * _sh_gaussian_sum(sigma, cy))
            min_x = sigma >= 2 ? zero(cx) : (round(cx) - cx)^2
            min_y = sigma >= 2 ? zero(cy) : (round(cy) - cy)^2
            for j in 2:side, i in 2:side
                distance_x = max(0, (i - cx)^2 - min_x)
                distance_y = max(0, (j - cy)^2 - min_y)
                kernel[i, j] += norm * exp(-(distance_x + distance_y) / (2 * sigma^2))
            end
        end
    end
    # A 2N FFT represents the signed lags -(N-1):(N-1) with one
    # unused row and column. Preserve their reachable mass after cutoff.
    if !iszero(threshold)
        mass = sum(kernel)
        cutoff = threshold * maximum(kernel)
        @inbounds for i in eachindex(kernel)
            kernel[i] < cutoff && (kernel[i] = 0)
        end
        remaining = sum(kernel)
        remaining > 0 && (kernel .*= mass / remaining)
    end
    return kernel
end

@kernel function _sh_pad_lgs_intensity!(stack, intensity, n)
    i, j, k = @index(Global, NTuple)
    @inbounds stack[i, j, k] = i <= n && j <= n ? intensity[i, j, k] : zero(eltype(stack))
end

@kernel function _sh_crop_lgs_intensity!(intensity, stack)
    i, j, k = @index(Global, NTuple)
    @inbounds intensity[i, j, k] = real(stack[i, j, k])
end

function _apply_sh_lgs_convolution!(::ScalarCPUStyle, intensity, kernels,
    stack, fft_plan, ifft_plan)
    n = size(intensity, 1)
    fill!(stack, 0)
    @views stack[1:n, 1:n, :] .= intensity
    execute_fft_plan!(stack, fft_plan)
    stack .*= kernels
    execute_fft_plan!(stack, ifft_plan)
    @views intensity .= real.(stack[1:n, 1:n, :])
    return nothing
end

function _apply_sh_lgs_convolution!(style::AcceleratorStyle, intensity, kernels,
    stack, fft_plan, ifft_plan)
    # Zero extension makes all contributing index differences unambiguous.
    side = size(stack, 1)
    launch_kernel!(style, _sh_pad_lgs_intensity!, stack, intensity,
        size(intensity, 1); ndrange=size(stack))
    execute_fft_plan!(stack, fft_plan)
    launch_kernel!(style, multiply_kernel_fft_stack_kernel!, stack, kernels,
        side, side, size(stack, 3); ndrange=size(stack))
    execute_fft_plan!(stack, ifft_plan)
    launch_kernel!(style, _sh_crop_lgs_intensity!, intensity, stack;
        ndrange=size(intensity))
    return nothing
end
