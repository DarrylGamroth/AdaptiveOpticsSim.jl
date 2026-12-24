function build_pyramid_phasor!(phasor::AbstractMatrix{Complex{T}}) where {T<:AbstractFloat}
    _build_pyramid_phasor!(execution_style(phasor), phasor)
    return phasor
end

function _build_pyramid_phasor!(::ScalarCPUStyle, phasor::AbstractMatrix{Complex{T}}) where {T<:AbstractFloat}
    n = size(phasor, 1)
    phases = Optics._fraunhofer_centering_phases(phasor, n)
    copyto!(phasor, Optics._CenteringPhasor(phases))
    return phasor
end

function _build_pyramid_phasor!(::AcceleratorStyle, phasor::AbstractMatrix{Complex{T}}) where {T<:AbstractFloat}
    host = Matrix{Complex{T}}(undef, size(phasor))
    _build_pyramid_phasor!(ScalarCPUStyle(), host)
    copyto!(phasor, host)
    return phasor
end

function _build_pyramid_mask!(::AcceleratorStyle, mask, plan, resolution)
    host = Matrix{eltype(mask)}(undef, size(mask))
    _build_pyramid_mask!(ScalarCPUStyle(), host, plan, resolution)
    _copy_pyramid_mask!(mask, host)
    return mask
end

_copy_pyramid_mask!(mask, host) = copyto!(mask, host)
_copy_pyramid_mask!(mask::Transpose, host) = copyto!(parent(mask), permutedims(host))

function _build_pyramid_mask!(::ScalarCPUStyle, mask::AbstractMatrix{Complex{T}},
        plan, resolution) where {T<:AbstractFloat}
    n = size(mask, 1)
    n_sub = plan.pupil_samples
    sep = plan.phase_mask.n_pix_separation === nothing ? 0 : plan.phase_mask.n_pix_separation
    rooftop_pixels = plan.phase_mask.rooftop * plan.phase_mask.diffraction_padding / sqrt(T(2))
    norma = T(resolution) / T(n_sub)
    lim = T(π)
    if plan.phase_mask.psf_centering
        xvals = range(-lim * (one(T) - one(T) / T(n)), lim * (one(T) - one(T) / T(n)); length=n)
    else
        xvals = range(-lim, lim; length=n + 1)[1:n]
    end
    r = (T(n_sub) + T(sep)) * plan.phase_mask.mask_scale / 2
    sx = plan.phase_mask.pupil_shift_x_pixels
    sy = plan.phase_mask.pupil_shift_y_pixels
    θ = plan.phase_mask.rotation_rad
    # Each face contributes a plane in phase coordinates. Rotate the face
    # slopes (x, y) but keep the specified shifts on detector axes (x_, y_).
    # The upper envelope selects the face at each focal-plane sample.
    cθ = cos(θ)
    sθ = sin(θ)
    @inbounds for j in 1:n, i in 1:n
        x_ = xvals[i]
        y_ = xvals[j]
        x = x_ * cθ - y_ * sθ
        y = y_ * cθ + x_ * sθ
        p1 = x * r + x_ * sx[1] + y * r - y_ * sy[1] + rooftop_pixels
        p2 = -x * r + x_ * sx[2] + y * r - y_ * sy[2]
        p3 = -x * r + x_ * sx[3] - y * r - y_ * sy[3] + rooftop_pixels
        p4 = x * r + x_ * sx[4] - y * r - y_ * sy[4]
        phase = -max(max(p1, p2), max(p3, p4)) * norma
        mask[i, j] = cis(phase)
    end
    return mask
end

# On the CPU, separating modulation and centering gives faster loops.
# The inverse FFT destination is idle until the forward transform finishes.
function _pyramid_fft_pupil(::ScalarCPUStyle, scratch, active, incident)
    pupil = view(scratch, active, active)
    pupil .= incident
    return pupil
end

_pyramid_fft_pupil(::AcceleratorStyle, scratch, active, incident) = incident

function _pyramid_forward!(ws, incident, active, centered, cleared=false)
    points = _pyramid_point_storage(ws)
    style = execution_style(points.focal_field)
    if points.focal_field === points.pupil_field
        # Clear the previous inverse before materializing the weighted pupil.
        # Clearing after modulation would also erase the active samples.
        cleared || fill!(points.focal_field, zero(eltype(points.focal_field)))
        pupil = _pyramid_fft_pupil(style, points.pupil_field, active, incident)
        center = view(Optics._CenteringPhasor(ws.phasor), active, active)
        @. pupil *= center
    else
        pupil = _pyramid_fft_pupil(style, points.pupil_field, active, incident)
        _prepare_focal_fft_input!(points.focal_field, pupil, active, ws.phasor, centered)
    end
    columns = points.column_fft
    if !isnothing(columns) && columns.active == active
        execute_fft_plan!(view(points.focal_field, :, active), columns.first_axis)
        execute_fft_plan!(points.focal_field, columns.second_axis)
    else
        execute_fft_plan!(points.focal_field, points.fft_plan)
    end
    return points.focal_field
end

function _accumulate_pyramid_inverse!(out, field, plan, clear=false)
    execute_fft_plan!(field, plan)
    @. out += abs2(field)
    clear && fill!(field, zero(eltype(field)))
    return out
end

# A scaled CPU inverse normally traverses the field again before detection.
# Round before detection. Only diagnostic paths retain the normalized field.
function _accumulate_pyramid_inverse!(out::Matrix{T}, field::Matrix{Complex{T}},
        plan::AbstractFFTs.ScaledPlan{Complex{T},P,T}, clear=false) where {T,P}
    execute_fft_plan!(field, plan.p)
    @inbounds @simd for i in eachindex(out, field)
        value = plan.scale * field[i]
        field[i] = clear ? zero(value) : value
        out[i] += abs2(value)
    end
    return out
end

# Only the active columns reach the first FFT. Overwrite the pupil and
# clear its two row margins, even on the first tilt after a failed exposure.
function _pyramid_active_input!(field, incident, phasor, active)
    columns = view(field, :, active)
    fill!(view(columns, 1:(first(active) - 1), :), zero(eltype(field)))
    fill!(view(columns, (last(active) + 1):size(field, 1), :), zero(eltype(field)))
    pupil = view(field, active, active)
    pupil .= incident
    center = view(Optics._CenteringPhasor(phasor), active, active)
    @. pupil *= center
    return columns
end

# Keep each ComplexF32 sample intact as one 64-bit lane. Each stage swaps
# one bit of the column index with the corresponding bit of the lane index.
# LLVM requires constant shuffle indices. The same six masks work on any ISA.
const _PyramidLanes = NTuple{8,VecElement{UInt64}}

@generated function _pyramid_shuffle(a::_PyramidLanes, b::_PyramidLanes,
        ::Val{Bit}, ::Val{Half}) where {Bit,Half}
    indices = [(i & ~Bit) + Half + (iszero(i & Bit) ? 0 : 8) for i in 0:7]
    mask = join(("i32 $i" for i in indices), ", ")
    ir = """
        %r = shufflevector <8 x i64> %0, <8 x i64> %1, <8 x i32> <$mask>
        ret <8 x i64> %r
        """
    return :(Base.llvmcall($ir, _PyramidLanes, Tuple{_PyramidLanes,_PyramidLanes}, a, b))
end

@inline function _pyramid_exchange(lines, ::Val{Bit}) where {Bit}
    return ntuple(Val(8)) do i
        @inline
        lo = ((i - 1) & ~Bit) + 1
        @inbounds _pyramid_shuffle(lines[lo], lines[lo + Bit], Val(Bit), Val((i - 1) & Bit))
    end
end

# Both dimensions and offset are multiples of eight on the tiled CPU path.
# Read eight adjacent samples from each tile column before writing complete
# destination vectors. No alignment assumption or temporary array is needed.
function _pyramid_scatter!(dest::Matrix{ComplexF32}, tile::Matrix{ComplexF32}, offset)
    source = reinterpret(_PyramidLanes, tile)
    target = reinterpret(_PyramidLanes, dest)
    @inbounds for row in axes(source, 1), k in 1:8:size(tile, 2)
        lines = ntuple(i -> source[row, k + i - 1], Val(8))
        pairs = _pyramid_exchange(lines, Val(1))
        groups = _pyramid_exchange(pairs, Val(2))
        columns = _pyramid_exchange(groups, Val(4))
        x = (offset + k - 1) ÷ 8 + 1
        y = (row - 1) * 8
        Base.Cartesian.@nexprs 8 i -> target[x, y + i] = columns[i]
    end
    return dest
end

# Pair adjacent x frequencies while gathering the active columns. Keep y
# contiguous for both transforms and apply every sampled mask value once.
function _pyramid_masked_axis!(dest, src, mask, columns)
    (; active, tiles) = columns
    (; tile, forward, backward) = tiles
    n, width = size(tile)
    @inbounds for offset in 0:width:(n - 1)
        fill!(tile, zero(eltype(tile)))
        for y in first(active):8:last(active), k in 1:2:width
            @simd for j in y:min(y + 7, last(active))
                tile[j, k] = src[offset + k, j]
                tile[j, k + 1] = src[offset + k + 1, j]
            end
        end
        execute_fft_plan!(tile, forward)
        @simd for i in eachindex(tile)
            tile[i] *= mask[offset * n + i]
        end
        execute_fft_plan!(tile, backward)
        # This batch has consumed every input it overwrites when dest === src.
        _pyramid_scatter!(dest, tile, offset)
    end
    return dest
end

function _pyramid_to_final_axis!(points, incident, ws)
    columns = points.column_fft
    field = points.focal_field
    input = _pyramid_active_input!(field, incident, ws.phasor, columns.active)
    execute_fft_plan!(input, columns.first_axis)
    return _pyramid_masked_axis!(points.pupil_field, field, parent(ws.pyramid_mask), columns)
end

# The y pass has finished with the tile. Transform x into it so detection
# reads a small, reused destination. Only diagnostics retain the scaled field.
function _pyramid_detect_block!(out, field, tiles, first_column, reuse, initialize)
    (; tile, final, scale) = tiles
    n, width = size(tile)
    block = view(field, :, first_column:(first_column + width - 1))
    mul!(tile, final, block)
    offset = (first_column - 1) * n
    @inbounds @simd for i in eachindex(tile)
        value = scale * tile[i]
        reuse || (block[i] = value)
        intensity = abs2(value)
        out[offset + i] = initialize ? intensity : out[offset + i] + intensity
    end
    return out
end

function _pyramid_detect_tiles!(out, field, tiles, reuse, initialize)
    n, width = size(tiles.tile)
    for first_column in 1:width:n
        _pyramid_detect_block!(out, field, tiles, first_column, reuse, initialize)
    end
    return out
end

# For each weighted pupil Eₖ, propagate through the focal mask M.
# I = Σₖ |ifft(M .* fft(Eₖ))|². Centering uses a pupil phasor
# or with an explicit shift of the spectrum. Only intensities add here.
function _pyramid_points!(incident::F, out, front_end, resolution, modulation) where {F}
    ws = pyramid_propagation_workspace(front_end)
    return _pyramid_range!(incident, out, ws, resolution, front_end.phase_mask.psf_centering,
        1:modulation_point_count(modulation))
end

# A resized full sensor can retain its tiled layout even when the new
# grid has an incomplete block. Use the same guard when preparing teams.
function _pyramid_tiles_fit(points, out, active)
    columns = points.column_fft
    return !isnothing(columns) && !isnothing(columns.tiles) && columns.active == active &&
        iszero(size(points.focal_field, 1) % _PYRAMID_MIN_TILE_WIDTH) &&
        axes(out) == axes(points.pupil_field)
end

function _pyramid_range!(incident::F, out, ws, resolution, centered, indices,
        initialize=true) where {F}
    points = _pyramid_point_storage(ws)
    active = div(size(points.focal_field, 1) - resolution, 2) .+ (1:resolution)
    reuse = points.pupil_field === points.focal_field
    columns = points.column_fft
    if _pyramid_tiles_fit(points, out, active)
        for point in indices
            _pyramid_to_final_axis!(points, incident(point), ws)
            # The first point fully overwrites the destination, including
            # a helper plane left dirty by an interrupted exposure.
            _pyramid_detect_tiles!(out, points.pupil_field, columns.tiles, reuse, initialize)
            initialize = false
        end
        return out
    end
    initialize && fill!(out, zero(eltype(out)))
    # A full second-axis FFT reads every column, including padding.
    # Clear the shared plane after each inverse and before the first tilt.
    for point in indices
        spectrum = _pyramid_forward!(ws, incident(point), active, centered,
            reuse && point != first(indices))
        if centered
            @. points.pupil_field = spectrum * ws.pyramid_mask
        else
            fftshift2d!(points.pupil_field, spectrum)
            @. points.pupil_field *= ws.pyramid_mask
        end
        _accumulate_pyramid_inverse!(out, points.pupil_field, points.ifft_plan, reuse)
    end
    return out
end

@inline function pyramid_bfft_amplitude_scale(
    ::Type{T}, pad::Integer,
) where {T<:AbstractFloat}
    return inv(T(pad) * T(pad))
end

@inline function _pyramid_fft_mask_bfft!(::NoPyramidModulationFFTWorkspace,
    batch, mask, style, launch::L, execute_fft!::F) where {L,F}
    execute_fft!(batch.field_stack, batch.fft_plan)
    launch(style, pyramid_modulation_batch_mask_kernel!, batch.field_stack, mask,
        size(mask, 1), batch.batch_size; ndrange=size(mask))
    execute_fft!(batch.field_stack, batch.bfft_plan)
    return nothing
end

@inline function _pyramid_fft_mask_bfft!(workspace::PyramidTransposeFFTWorkspace,
    batch, mask, style, launch::L, execute_fft!::F) where {L,F}
    stack = batch.field_stack
    transposed = workspace.field_stack
    _transform_transposed!(transposed, workspace.forward_input,
        (batch.fft_plan, workspace.fft_plan), style, launch, execute_fft!, workspace.padding)
    launch(style, pyramid_modulation_batch_mask_kernel!, transposed, transpose(mask),
        size(mask, 1), batch.batch_size; ndrange=size(mask))
    _transform_transposed!(stack, transposed, (workspace.bfft_plan, batch.bfft_plan),
        style, launch, execute_fft!)
    return nothing
end

_pyramid_fft_input(::NoPyramidModulationFFTWorkspace, stack) = stack
_pyramid_fft_input(workspace::PyramidTransposeFFTWorkspace, stack) = workspace.forward_input

# Only this consumer can discard the final complex field. An FFT backend
# can instead return normalized intensity planes in the consumed scratch.
@inline function _pyramid_intensity_input!(workspace, batch, mask, style,
        launch::L, execute_fft!::F) where {L,F}
    _pyramid_fft_mask_bfft!(workspace, batch, mask, style, launch, execute_fft!)
    return batch.field_stack
end

# The final reduction can restore the physical axes after a transposed inverse.
_pyramid_intensity_destination(workspace, out) = out

@inline function _pyramid_separate_modulation!(workspace, batch, args, mask, style,
        launch::L, execute_fft!::F) where {L,F}
    target = _pyramid_fft_input(workspace, batch.field_stack)
    launch(style, pyramid_modulation_batch_kernel!, target, args.input, args.phases,
        batch.operating_weights, args.phasor, args.offset, args.resolution,
        args.first_point; ndrange=size(target))
    return _pyramid_intensity_input!(workspace, batch, mask, style, launch, execute_fft!)
end

@inline _pyramid_modulated_planes!(workspace, args...) =
    _pyramid_separate_modulation!(workspace, args...)

# Both optical inputs use the same modulation weights, FFT, focal mask,
# backward FFT and intensity integration. Only the incident field differs.
function _pyramid_modulation_batches!(out, front_end, input, resolution,
    launch::L, execute_fft!::F) where {L,F}
    propagation = pyramid_propagation_workspace(front_end)
    batch = propagation.modulation_batch
    stack = batch.field_stack
    destination = _pyramid_intensity_destination(batch.fft_workspace, out)
    offset = div(size(stack, 1) - resolution, 2)
    phases = Optics._modulation_phase_storage(front_end.modulation)
    style = execution_style(out)
    scale = pyramid_bfft_amplitude_scale(eltype(out), size(stack, 1))
    phasor = Optics._CenteringPhasor(propagation.phasor)
    for first_point in 1:batch.batch_size:modulation_point_count(front_end.modulation)
        args = (; input, phases, phasor, offset, resolution, first_point)
        planes = _pyramid_modulated_planes!(batch.fft_workspace, batch, args,
            propagation.pyramid_mask, style, launch, execute_fft!)
        launch(style, pyramid_modulation_batch_intensity_kernel!, destination, planes,
            scale, first_point; ndrange=size(out))
    end
    return out
end

@inline _pyramid_has_batches(::NoPyramidModulationBatchWorkspace) = false
@inline _pyramid_has_batches(::PyramidModulationBatchWorkspace) = true

function _pyramid_pupil_intensity!(out, front_end, pupil, modulation,
    amplitude_scale, opd_to_cycles, launch::L, execute_fft!::F) where {L,F}
    propagation = pyramid_propagation_workspace(front_end)
    batch = propagation.modulation_batch
    resolution = size(pupil.opd, 1)
    if _pyramid_has_batches(batch) && modulation === front_end.modulation
        launch(execution_style(out), pyramid_pupil_phase_kernel!, batch.pupil_phase,
            pupil.opd, opd_to_cycles, resolution; ndrange=size(batch.pupil_phase))
        input = (; amplitude=pupil.amplitude, phase=batch.pupil_phase, scale=amplitude_scale)
        return _pyramid_modulation_batches!(out, front_end, input, resolution, launch, execute_fft!)
    end

    phase = _pupil_phase!(_pyramid_point_storage(propagation), pupil.opd, opd_to_cycles)
    return _pyramid_points!(out, front_end, resolution, modulation) do point
        _modulated_pupil_field(pupil.amplitude, phase, modulation,
            point, amplitude_scale)
    end
end

function pyramid_intensity_core!(out::AbstractMatrix{T}, wfs::PyramidWFS,
    pupil::PupilFunction, src::AbstractSource) where {T<:AbstractFloat}
    return pyramid_intensity_core!(out, wfs, pupil, src,
        pyramid_operating_modulation(wfs))
end

function pyramid_intensity_core!(out::AbstractMatrix{T}, wfs::PyramidWFS,
    pupil::PupilFunction, src::AbstractSource,
    modulation::Union{PreparedFocalPlaneModulation,
        Optics.PreparedSeparableFocalPlaneModulation}) where {T<:AbstractFloat}
    prepare_pyramid_sampling!(wfs, pupil)
    amplitude_scale, cycles = _square_pupil_scales(pupil, src, T)
    return _pyramid_pupil_intensity!(out, wfs.front_end, pupil, modulation,
        amplitude_scale, cycles, launch_kernel!, execute_fft_plan!)
end

function pyramid_intensity!(out::AbstractMatrix{T}, wfs::PyramidWFS, pupil::PupilFunction, src::AbstractSource) where {T<:AbstractFloat}
    return pyramid_intensity_core!(out, wfs, pupil, src)
end

function pyramid_intensity!(out::AbstractMatrix{T}, wfs::PyramidWFS, pupil::PupilFunction, src::ExtendedSource) where {T<:AbstractFloat}
    return accumulate_pyramid_extended_intensity!(execution_style(out), out, wfs, pupil, src)
end

function pyramid_intensity!(out::AbstractMatrix{T}, wfs::PyramidWFS, pupil::PupilFunction, src::LGSSource) where {T<:AbstractFloat}
    pyramid_intensity_core!(out, wfs, pupil, src)
    apply_lgs_elongation!(sodium_layer_profile_style(src), out, wfs,
        pupil, src)
    return out
end

"""
    pyramid_modulation_frame!(out, wfs, pupil, source)

Sum the focal intensities over the operating Pyramid modulation points into a full
padded frame before the phase mask.
"""
function pyramid_modulation_frame!(out::AbstractMatrix{T}, wfs::PyramidWFS, pupil::PupilFunction,
    src::AbstractSource) where {T<:AbstractFloat}
    prepare_pyramid_sampling!(wfs, pupil)
    propagation = pyramid_propagation_workspace(wfs)
    n = _pupil_resolution(pupil)
    pad = size(propagation.field, 1)
    fft_scale = inv(T(pad))
    if size(out) != (pad, pad)
        throw(DimensionMismatchError("modulation frame size must match pyramid sampling"))
    end
    active = div(pad - n, 2) .+ (1:n)
    modulation = pyramid_operating_modulation(wfs)
    amp_scale, cycles = _square_pupil_scales(pupil, src, T)
    phase = _pupil_phase!(propagation, pupil.opd, cycles)
    amplitude = pupil.amplitude

    fill!(out, zero(T))
    for p in 1:modulation_point_count(modulation)
        modulated = _modulated_pupil_field(amplitude, phase,
            modulation, p, amp_scale)
        centered = wfs.front_end.phase_mask.psf_centering
        _pyramid_forward!(propagation, modulated, active, centered)
        intensity = centered ? propagation.temp : propagation.intensity
        @. intensity = Optics._scaled_abs2(propagation.focal_field, fft_scale)
        centered || fftshift2d!(propagation.temp, intensity)
        out .+= propagation.temp
    end
    return out
end

"""
    pyramid_modulation_frame(wfs, pupil, source)

Allocate and form the focal-plane modulation-cycle intensity used by a
gain-sensing camera. The returned array has the prepared Pyramid front end's
native focal-plane sampling.
"""
function pyramid_modulation_frame(wfs::PyramidWFS,
    pupil::PupilFunction, src::AbstractSource)
    out = similar(pyramid_propagation_workspace(wfs).intensity)
    return pyramid_modulation_frame!(out, wfs, pupil, src)
end

function apply_lgs_elongation!(::NoSodiumLayerProfileStyle,
    out::AbstractMatrix{T}, wfs::PyramidWFS, ::PupilFunction,
    src::LGSSource) where {T<:AbstractFloat}
    propagation = pyramid_propagation_workspace(wfs)
    propagation.elongation_kernel = apply_elongation!(
        out,
        lgs_elongation_factor(src),
        propagation.scratch,
        propagation.elongation_kernel,
    )
    return wfs
end

function apply_lgs_elongation!(::SampledSodiumLayerProfileStyle,
    out::AbstractMatrix{T}, wfs::PyramidWFS, pupil::PupilFunction,
    src::LGSSource) where {T<:AbstractFloat}
    ensure_lgs_kernel!(wfs, pupil, src)
    propagation = pyramid_propagation_workspace(wfs)
    apply_lgs_convolution!(
        out,
        propagation.lgs_kernel_fft,
        propagation.focal_field,
        propagation.fft_plan,
        propagation.pupil_field,
        propagation.ifft_plan,
    )
    return wfs
end

function ensure_lgs_kernel!(wfs::PyramidWFS, pupil::PupilFunction, src::LGSSource)
    propagation = pyramid_propagation_workspace(wfs)
    return _ensure_four_pupil_lgs_kernel!(wfs, pupil, src, propagation,
        propagation.focal_field)
end

"""
    Optics.update_cycle_averaged_circular_modulation!(wfs::PyramidWFS, radius; enabled=true)

Update prepared circular pupil-tilt phases in place between frames, preserving
captured buffer bindings.
The sample count, weights, precision and phase origin remain fixed. This is a
synchronous control operation, not a captured waveform node.
"""
function Optics.update_cycle_averaged_circular_modulation!(
    wfs::PyramidWFS, radius::T; enabled::Bool=true) where {T<:AbstractFloat}
    modulation = pyramid_operating_modulation(wfs)
    Optics.update_cycle_averaged_circular_modulation!(modulation, radius; enabled)
    return wfs
end
