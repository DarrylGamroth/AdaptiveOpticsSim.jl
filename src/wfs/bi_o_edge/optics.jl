# Without LGS blur the intensity can go directly into the detector tile.
@inline function _accumulate_bi_o_edge!(tile, ws, ::NoPreparedFourPupilLGS, buffer)
    @. tile += abs2(ws.pupil_field)
    return nothing
end

function _accumulate_bi_o_edge!(tile, ws, lgs, buffer)
    @. ws.temp = abs2(ws.pupil_field)
    _apply_bi_o_edge_profile!(ws, lgs, buffer)
    tile .+= ws.temp
    return nothing
end

function _apply_bi_o_edge_profile!(ws, lgs::AbstractPreparedFourPupilLGS, buffer)
    return apply_prepared_four_pupil_lgs!(lgs, ws.temp, ws.scratch,
        buffer, ws.fft_plan, ws.pupil_field, ws.ifft_plan)
end

function _apply_bi_o_edge_profile!(ws, lgs::NamedTuple, buffer)
    return apply_bi_o_edge_sodium_layer_profile!(lgs.style, lgs.wfs, lgs.src,
        buffer, ws.pupil_field)
end

# Share Fₖ = fft(Eₖ) across the four masks. Each detector quadrant receives
# Σₖ |ifft(Mᵦ Fₖ)|², with any LGS blur applied before accumulation.
function _bi_o_edge_points!(modulate!::F, out, front_end, resolution,
        lgs, execute!::E) where {F,E}
    ws = bi_o_edge_propagation_workspace(front_end)
    centered = front_end.amplitude_mask.psf_centering
    pad = size(ws.focal_field, 1)
    active = div(pad - resolution, 2) .+ (1:resolution)
    pupil = view(ws.focal_field, active, active)
    spectrum = centered ? ws.focal_field : ws.fft_buffer
    # The other FFT buffer is free for convolution until the next tilt.
    buffer = centered ? ws.fft_buffer : ws.focal_field
    fill!(out, zero(eltype(out)))
    for point in 1:modulation_point_count(front_end.modulation)
        fill!(ws.focal_field, zero(eltype(ws.focal_field)))
        modulate!(pupil, point)
        if centered
            pupil .*= view(Optics._CenteringPhasor(ws.phasor), active, active)
        end
        execute!(ws.focal_field, ws.fft_plan)
        centered || fftshift2d!(spectrum, ws.focal_field)
        for branch in 1:4
            @views @. ws.pupil_field = spectrum * ws.bi_o_edge_masks[:, :, branch]
            execute!(ws.pupil_field, ws.ifft_plan)
            rows = (branch > 2 ? pad : 0) .+ (1:pad)
            cols = (iseven(branch) ? pad : 0) .+ (1:pad)
            _accumulate_bi_o_edge!(view(out, rows, cols), ws, lgs, buffer)
        end
    end
    return out
end

function _bi_o_edge_pupil_intensity!(out, front_end, pupil, scale, cycles, lgs,
        execute!::E) where {E}
    ws = bi_o_edge_propagation_workspace(front_end)
    phase = _pupil_phase!(ws, pupil.opd, cycles)
    modulation = front_end.modulation
    return _bi_o_edge_points!(out, front_end, size(pupil.opd, 1),
            lgs, execute!) do dest, point
        _modulated_pupil_field!(dest, pupil.amplitude, phase, modulation, point, scale)
    end
end

function bi_o_edge_intensity!(out::AbstractMatrix{T}, wfs::BiOEdgeWFS,
        pupil::PupilFunction, src::AbstractSource) where {T<:AbstractFloat}
    require_leaf_source(src, "Bi-O-edge WFS")
    prepare_bi_o_edge_sampling!(wfs, pupil)
    scale, cycles = _square_pupil_scales(pupil, src, T)
    lgs = _bi_o_edge_profile(wfs, pupil, src)
    return _bi_o_edge_pupil_intensity!(out, wfs.front_end, pupil, scale,
        cycles, lgs, execute_fft_plan!)
end

_bi_o_edge_profile(wfs, pupil, src) = NoPreparedFourPupilLGS()

function _bi_o_edge_profile(wfs, pupil, src::LGSSource)
    style = sodium_layer_profile_style(src)
    ensure_bi_o_edge_lgs_kernel!(style, wfs, pupil, src)
    return (; style, wfs, src)
end

function apply_lgs_elongation!(::NoSodiumLayerProfileStyle,
    intensity::AbstractMatrix{T}, wfs::BiOEdgeWFS, ::PupilFunction,
    src::LGSSource) where {T<:AbstractFloat}
    propagation = bi_o_edge_propagation_workspace(wfs)
    propagation.elongation_kernel = apply_elongation!(
        intensity,
        lgs_elongation_factor(src),
        propagation.scratch,
        propagation.elongation_kernel,
    )
    return wfs
end

function apply_lgs_elongation!(::SampledSodiumLayerProfileStyle,
    intensity::AbstractMatrix{T}, wfs::BiOEdgeWFS, pupil::PupilFunction,
    src::LGSSource) where {T<:AbstractFloat}
    ensure_lgs_kernel!(wfs, pupil, src)
    propagation = bi_o_edge_propagation_workspace(wfs)
    apply_lgs_convolution!(
        intensity,
        propagation.lgs_kernel_fft,
        propagation.fft_buffer,
        propagation.fft_plan,
        propagation.pupil_field,
        propagation.ifft_plan,
    )
    return wfs
end

function ensure_lgs_kernel!(wfs::BiOEdgeWFS, pupil::PupilFunction, src::LGSSource)
    propagation = bi_o_edge_propagation_workspace(wfs)
    return _ensure_four_pupil_lgs_kernel!(wfs, pupil, src, propagation,
        propagation.fft_buffer)
end
