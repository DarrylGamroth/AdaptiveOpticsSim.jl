module AdaptiveOpticsSimProperExt

using AdaptiveOpticsSim
import Adapt
import LinearAlgebra
using Proper
using SHA: sha256
using PrecompileTools: @compile_workload
using FFTW: fft, fftshift, ifftshift
using FixedSizeArrays: FixedSizeMatrixDefault, FixedSizeVectorDefault, FixedSizeVector
using KernelAbstractions: @kernel, @index, @localmem, @synchronize
import AdaptiveOpticsSim.AlgorithmGraphs as AOG
import AdaptiveOpticsSim.Backends

const DEFAULT_OPD_SCHEMA = "org.adaptiveopticssim.pupil-opd/1"
const DEFAULT_AMPLITUDE_SCHEMA = "org.adaptiveopticssim.pupil-amplitude/1"
const DEFAULT_INTENSITY_SCHEMA = "org.adaptiveopticssim.optical-intensity/1"
const DEFAULT_FIELD_SCHEMA = "org.adaptiveopticssim.electric-field/1"

function _proper_output_quantity(quantity::Symbol)
    quantity in (:intensity, :electric_field) ||
        throw(AOG.AlgorithmGraphError("Proper output_quantity must be intensity or electric_field"))
    return Val(quantity)
end
_proper_output_quantity(quantity::AbstractString) = _proper_output_quantity(Symbol(quantity))
_proper_output_quantity(quantity) =
    throw(AOG.AlgorithmGraphError("Proper output_quantity must be intensity or electric_field"))

_output_schema(::Val{:intensity}) = DEFAULT_INTENSITY_SCHEMA
_output_schema(::Val{:electric_field}) = DEFAULT_FIELD_SCHEMA
_output_type(::Type{T}, ::Val{:intensity}) where {T} = T
_output_type(::Type{T}, ::Val{:electric_field}) where {T} = Complex{T}

_require_output_reference(::Val{:intensity}, wavefront) = nothing
function _require_output_reference(::Val{:electric_field}, wavefront)
    wavefront.reference_surface === Proper.PLANAR || throw(AOG.AlgorithmGraphError(
        "Proper electric_field output requires a planar reference surface; spherical-reference fields need an explicit physical phase conversion"))
    return nothing
end

_finish_optical_train!(wavefront, output, ::Val{:intensity}) =
    Proper.prop_end!(output, wavefront)
_finish_optical_train!(wavefront, output, ::Val{:electric_field}) =
    Proper.prop_end!(output, wavefront; noabs=true)

Base.@nospecializeinfer function _train_step(step::NamedTuple, ::Type{T},
        @nospecialize(config), @nospecialize(bindings)) where {T}
    hasproperty(step, :op) || throw(AOG.AlgorithmGraphError("optical step is missing op"))
    op = AOG._file_string(step.op, "optical step op")
    op == "add_opd" && return _runtime_opd_step(step, T)
    fields = if op == "propagate"
        (:distance_m,)
    elseif op == "propagate_to_focus"
        (:offset_m,)
    elseif op == "lens"
        (:focal_length_m,)
    elseif op in ("circular_aperture", "circular_obscuration")
        (:radius_m,)
    elseif op == "multiply"
        (:amplitude,)
    elseif op == "circular_mask"
        (:circles, :mode)
    elseif op == "sampled_mask"
        (:amplitude, :sampling_m, :center_pixel, :outside_amplitude, :outside_phase_rad)
    else
        throw(AOG.AlgorithmGraphError("unsupported optical operation '$op'"))
    end
    allowed = op == "sampled_mask" ? (:op, :name, fields..., :phase, :opd, :resampling) : (:op, :name, fields...)
    required = op == "sampled_mask" ? (:name, fields...) : fields
    AOG._require_named_fields(step, allowed, required, "optical step")
    name = hasproperty(step, :name) ? AOG._file_string(step.name, "optical step name") : op
    if op == "sampled_mask"
        amplitude_role = AOG._file_identifier(step.amplitude, "sampled mask amplitude role")
        amplitude = _mask_snapshot(AOG._require_binding(bindings,
            getproperty(config, amplitude_role), "sampled mask amplitude"), T, :amplitude)
        hasproperty(step, :phase) && hasproperty(step, :opd) &&
            throw(AOG.AlgorithmGraphError("sampled mask phase and opd are mutually exclusive"))
        phase = if hasproperty(step, :opd)
            opd_role = AOG._file_identifier(step.opd, "sampled mask OPD role")
            opd = _mask_snapshot(AOG._require_binding(bindings,
                getproperty(config, opd_role), "sampled mask OPD"), T, :opd)
            wavelength_m = Float64(AOG._file_real(config.wavelength_um, "wavelength_um")) * 1e-6
            isfinite(wavelength_m) && wavelength_m > 0 ||
                throw(AOG.AlgorithmGraphError("sampled mask wavelength must be finite and positive"))
            # Reduce the angle in Float64. Rounding a many-wave phase to T
            # before cis can rotate the mask even at an exact integer wave.
            # The snapshot is private. Reuse it for the phase in radians.
            opd .*= 2pi / wavelength_m
            all(x -> isfinite(T(x)), opd) || throw(AOG.AlgorithmGraphError("sampled mask OPD phase is not representable"))
            opd
        elseif hasproperty(step, :phase)
            phase_role = AOG._file_identifier(step.phase, "sampled mask phase role")
            _mask_snapshot(AOG._require_binding(bindings,
                getproperty(config, phase_role), "sampled mask phase"), T, :phase)
        else
            nothing
        end
        phase === nothing || size(phase) == size(amplitude) ||
            throw(AOG.AlgorithmGraphError("sampled mask amplitude and phase shapes must match"))
        sampling_m = _mask_pair(step.sampling_m, Float64, "sampling_m")
        all(>(zero(T)), sampling_m) || throw(AOG.AlgorithmGraphError("sampled mask sampling_m must be positive"))
        center_pixel = _mask_pair(step.center_pixel, Float64, "center_pixel")
        outside_amplitude = T(AOG._file_real(step.outside_amplitude, "outside_amplitude"))
        0 <= step.outside_amplitude <= 1 && isfinite(outside_amplitude) ||
            throw(AOG.AlgorithmGraphError("outside_amplitude must be in [0,1]"))
        outside_phase_rad = Float64(AOG._file_real(step.outside_phase_rad, "outside_phase_rad"))
        isfinite(outside_phase_rad) || throw(AOG.AlgorithmGraphError("outside_phase_rad is not representable"))
        resampling = hasproperty(step, :resampling) ?
            Symbol(AOG._file_string(step.resampling, "sampled mask resampling")) : :bilinear
        resampling in (:bilinear, :band_limited) ||
            throw(AOG.AlgorithmGraphError("sampled mask resampling must be bilinear or band_limited"))
        return (; op=:sampled_mask, name, amplitude, phase, sampling_m, center_pixel, resampling,
            outside=outside_amplitude*cis(outside_phase_rad))
    end
    if op == "circular_mask"
        mode = AOG._file_string(step.mode, "circular mask mode")
        mode in ("transmit", "reflect") || throw(AOG.AlgorithmGraphError("invalid circular mask mode"))
        step.circles isa Tuple || throw(AOG.AlgorithmGraphError("circles must be a normalized tuple"))
        isempty(step.circles) && throw(AOG.AlgorithmGraphError("circles must not be empty"))
        circles = map(step.circles) do circle
            circle isa NamedTuple || throw(AOG.AlgorithmGraphError("circle must be a mapping"))
            AOG._require_named_fields(circle, (:radius_m, :x_m, :y_m), (:radius_m, :x_m, :y_m), "circle")
            values = map(k -> Float64(AOG._file_real(getproperty(circle, k), "circle $k")), (:radius_m, :x_m, :y_m))
            all(isfinite, values) && values[1] > 0 || throw(AOG.AlgorithmGraphError("invalid circle dimensions"))
            NamedTuple{(:radius_m, :x_m, :y_m)}(values)
        end
        return (; op=Symbol(op), name, circles, mode=Symbol(mode))
    end
    key = only(fields)
    raw = AOG._file_real(getproperty(step, key), "optical step $key")
    value = key === :amplitude ? T(raw) : Float64(raw)
    isfinite(value) || throw(AOG.AlgorithmGraphError("optical step $key is not representable"))
    if key == :radius_m
        value > 0 || throw(AOG.AlgorithmGraphError("radius_m must be positive"))
    elseif key == :focal_length_m
        !iszero(value) || throw(AOG.AlgorithmGraphError("focal_length_m must be nonzero"))
    elseif key == :amplitude
        0 <= value <= 1 || throw(AOG.AlgorithmGraphError("amplitude must be in [0,1]"))
    end
    return merge((; op=Symbol(op), name), NamedTuple{(key,)}((value,)))
end

function _mask_pair(value, ::Type{T}, name) where {T}
    pair = AOG._file_tuple(value, "sampled mask $name")
    length(pair) == 2 || throw(AOG.AlgorithmGraphError("sampled mask $name must contain two values"))
    converted = map(x -> T(AOG._file_real(x, "sampled mask $name")), pair)
    all(isfinite, converted) || throw(AOG.AlgorithmGraphError("sampled mask $name is not representable"))
    return converted
end

function _mask_snapshot(array, ::Type{T}, quantity) where {T}
    array isa AbstractMatrix && eltype(array) <: Real ||
        throw(AOG.AlgorithmGraphError("sampled mask $quantity must be a real matrix"))
    !Base.has_offset_axes(array) ||
        throw(AOG.AlgorithmGraphError("sampled mask $quantity requires one-based axes"))
    all(>(0), size(array)) || throw(AOG.AlgorithmGraphError("sampled mask $quantity must not be empty"))
    host = Backends.host_array(array)
    all(isfinite, host) || throw(AOG.AlgorithmGraphError("sampled mask $quantity must be finite"))
    quantity === :amplitude && !all(x -> 0 <= x <= 1, host) &&
        throw(AOG.AlgorithmGraphError("sampled mask amplitude must be in [0,1]"))
    all(x -> isfinite(T(x)), host) || throw(AOG.AlgorithmGraphError("sampled mask $quantity is not representable"))
    S = quantity === :amplitude ? T : Float64
    snapshot = FixedSizeMatrixDefault{S}(undef, size(host))
    snapshot .= S.(host)
    return snapshot
end

_train_distance(wf, step) = step.op === :propagate ? step.distance_m :
    Proper.prop_get_distancetofocus(wf) + step.offset_m

function _train_surface!(wf, step, args...)
    if step.op in (:propagate, :propagate_to_focus)
        Proper.prop_propagate(wf, _train_distance(wf, step), args...)
    elseif step.op === :lens
        Proper.prop_lens(wf, step.focal_length_m, args...)
    elseif step.op === :circular_aperture
        Proper.prop_circular_aperture(wf, step.radius_m)
    elseif step.op === :circular_obscuration
        Proper.prop_circular_obscuration(wf, step.radius_m)
    end
    return nothing
end

# Geometry preparation has already sampled these masks in FFT order. The
# authored amplitude map is in the source grid and must never be applied here.
function _train_optic!(wf, step, mask::AbstractMatrix, context)
    wf.field .*= mask
    return nothing
end

# Proper's antialias setting can change after graph preparation. Keep
# the ordinary surface operation available if the sampled edge is stale.
struct CircularTransmission{T}
    values::Matrix{T}
    subsamples::Int
end

function _train_optic!(wf, step, mask::CircularTransmission, context)
    if mask.subsamples == Proper.antialias_subsampling()
        _train_optic!(wf, step, mask.values, context)
    else
        _train_surface!(wf, step, context, step.name)
    end
    return nothing
end

function _train_optic!(wf, step, ::Nothing, context)
    if step.op === :multiply
        Proper.prop_multiply(wf, step.amplitude)
    else
        _train_surface!(wf, step, context, step.name)
    end
    return nothing
end

struct OpticalTrainNode{T} end

# Keep the prescription and reference surfaces in Float64. T controls field,
# FFT, mask and output storage, independently of the distance to a waist.
struct OpticalTrainPlan{T,S,G,Q,I<:NamedTuple}
    field_type::Type{T}
    steps::S
    resolution::Int
    pupil_resolution::Int
    diameter_m::Float64
    wavelength_um::Float64
    schemas::NTuple{3,String}
    pupil_grid::G
    output_quantity::Q
    opd_indices::I
end

# A shared train can be split at a relay. Index OPD inputs relative to the
# resulting prescription so each input still samples its incident surface.
function OpticalTrainPlan(T, steps, n, p, diameter, wavelength, schemas, grid, quantity)
    return OpticalTrainPlan(T, steps, n, p, diameter, wavelength, schemas, grid, quantity,
        _runtime_opd_indices(steps))
end

# Authoring data can have a new tuple type after every structural change.
# Normalize each step before sealing the concrete plan used by execution.
Base.@nospecializeinfer function AOG._proper_optical_train_node(::Type{T}, name::Symbol,
        @nospecialize(config::NamedTuple), @nospecialize(props::NamedTuple),
        @nospecialize(bindings::NamedTuple)) where {T<:Union{Float32,Float64}}
    AOG.graph_node_bindings(AOG.ProperOpticalTrainNodeFactory{T}(), config)
    AOG._require_named_fields(props, (), (), "Proper optical train props")
    declarations = AOG._file_tuple(config.steps, "steps")
    normalized = Vector{NamedTuple}(undef, length(declarations))
    for index in eachindex(normalized)
        step = getfield(declarations, index)
        step isa NamedTuple || throw(AOG.AlgorithmGraphError("step must be a mapping"))
        normalized[index] = _train_step(step, T, config, bindings)
    end
    steps = Tuple(normalized)
    n = AOG._file_integer(config.resolution, "resolution")
    iseven(n) || throw(AOG.AlgorithmGraphError("Proper optical train resolution must be even for centered propagation"))
    p = hasproperty(config, :pupil_resolution) ?
        AOG._file_integer(config.pupil_resolution, "pupil_resolution") : n
    0 < p <= n || throw(AOG.AlgorithmGraphError("pupil_resolution must be in 1:resolution"))
    diameter = Float64(AOG._file_real(config.diameter_m, "diameter_m"))
    wavelength = Float64(AOG._file_real(config.wavelength_um, "wavelength_um"))
    all(x -> isfinite(x) && x > 0, (diameter, wavelength)) ||
        throw(AOG.AlgorithmGraphError("diameter and wavelength must be finite and positive"))
    output_quantity = hasproperty(config, :output_quantity) ?
        _proper_output_quantity(config.output_quantity) : Val(:intensity)
    if output_quantity === Val(:electric_field) &&
            (hasproperty(config, :channels) || hasproperty(config, :output_sampling_m))
        throw(AOG.AlgorithmGraphError(
            "Proper electric_field output requires a scalar train without channels or output_sampling_m"))
    end
    schemas = map((:pupil_opd_schema, :pupil_amplitude_schema, :output_schema),
        (DEFAULT_OPD_SCHEMA, DEFAULT_AMPLITUDE_SCHEMA, _output_schema(output_quantity))) do key, default
        value = hasproperty(config, key) ? AOG._file_string(getproperty(config, key), string(key)) : default
        isempty(value) && throw(AOG.AlgorithmGraphError("$key must not be empty"))
        value
    end
    pupil_grid = hasproperty(config, :pupil_grid) ? _entrance_pupil_grid(config.pupil_grid, Float64, p) : nothing
    plan = OpticalTrainPlan(T, steps, n, p, diameter, wavelength, schemas, pupil_grid, output_quantity)
    if hasproperty(config, :channels) || hasproperty(config, :output_sampling_m)
        return _polychromatic_optical_train_node(T, name, plan, config, bindings)
    end
    return AOG.algorithm_node(name, OpticalTrainNode{T}, plan; props=NamedTuple())
end

function AOG.graph_node_ports(::Type{OpticalTrainNode{T}}, plan::OpticalTrainPlan) where {T}
    pupil = (plan.pupil_resolution, plan.pupil_resolution)
    output = (plan.resolution, plan.resolution)
    ports = (AOG.graph_port_contract(:pupil_opd, :input, :data, T, pupil, plan.schemas[1], :column_major),
        AOG.graph_port_contract(:pupil_amplitude, :input, :data, T, pupil, plan.schemas[2], :column_major),
        AOG.graph_port_contract(:output, :output, :data, _output_type(T, plan.output_quantity), output, plan.schemas[3], :column_major))
    return (ports..., _runtime_opd_ports(T, plan)...)
end

struct PupilExecution{M}
    optics::M
end

struct OpticalTrainWorkspace{W,C,A,M,E}
    wavefront::W
    context::C
    padded_opd::A
    padded_amplitude::A
    pupil_only::Bool
    masks::M
    execution::E
end

struct OpticalTrainOwner{P,W,D,A,O,S,F}
    plan::P
    workspace::W
    pupil_opd::D
    pupil_amplitude::A
    output::O
    surfaces::S
    finish::F
end

_scalar_train(owner::OpticalTrainOwner) = owner
_train_checkpoint(owner) = _cpu_propagation_checkpoint(Backends.compute_device(_scalar_train(owner).output))

function _mask_sample(step, row, col)
    if 1 <= row <= size(step.amplitude, 1) && 1 <= col <= size(step.amplitude, 2)
        amplitude = step.amplitude[row, col]
        return step.phase === nothing ? complex(amplitude) : amplitude*cis(step.phase[row, col])
    end
    return step.outside
end

function _resample_mask(step, n, sampling)
    T = eltype(step.amplitude)
    isfinite(sampling) && sampling > 0 ||
        throw(AOG.AlgorithmGraphError("sampled mask has invalid plane sampling"))
    step.resampling === :band_limited && return _band_limited_mask(step, n, sampling)
    mask = Matrix{Complex{T}}(undef, n, n)
    center = fld(n, 2)+1
    for col in 1:n, row in 1:n
        source_row = (row-center)*sampling/step.sampling_m[1]+step.center_pixel[1]
        source_col = (col-center)*sampling/step.sampling_m[2]+step.center_pixel[2]
        if !(0 <= source_row <= size(step.amplitude, 1)+1 &&
                0 <= source_col <= size(step.amplitude, 2)+1)
            mask[row, col] = step.outside
            continue
        end
        i, j = floor(Int, source_row), floor(Int, source_col)
        dy, dx = source_row-i, source_col-j
        # Interpolate the phasors, including each outside neighbor, to preserve
        # continuity across phase wraps rather than interpolating phase angles.
        mask[row, col] = (1-dy)*((1-dx)*_mask_sample(step, i, j)+dx*_mask_sample(step, i, j+1))+
            dy*((1-dx)*_mask_sample(step, i+1, j)+dx*_mask_sample(step, i+1, j+1))
    end
    return mask
end

# Cold phasor resampling adopted from spectre masks.py (336ba8db), as used
# by SPIDERSSim physical15_masks.jl. Filter the complex multiplier relative to
# its outside field, never a wrapped phase angle or an interpolated sag.
function _band_limited_mask(step, n, sampling)
    T = eltype(step.amplitude)
    rows, columns = size(step.amplitude)
    # Shift the index vectors instead of copying two full complex planes.
    # Form the input in FFT order and gather the retained bins in centered order.
    source = [_mask_sample(step, i, j)-step.outside
        for i in ifftshift(1:rows), j in ifftshift(1:columns)]
    spectrum = fft(source)
    fy = ((0:rows-1) .- fld(rows,2)) ./ (rows*step.sampling_m[1])
    fx = ((0:columns-1) .- fld(columns,2)) ./ (columns*step.sampling_m[2])
    cutoff = 0.9/(2sampling)
    iy = findall(f -> abs(f) < 1.5*cutoff, fy)
    ix = findall(f -> abs(f) < 1.5*cutoff, fx)
    filtered = spectrum[fftshift(1:rows)[iy], fftshift(1:columns)[ix]]
    for j in eachindex(ix), i in eachindex(iy)
        radial = (fy[iy[i]]^2+fx[ix[j]]^2)/cutoff^2
        filtered[i,j] *= exp(-(radial^20))
    end
    y = ((1:n) .- (fld(n,2)+1)) .* sampling .+
        (step.center_pixel[1]-(fld(rows,2)+1))*step.sampling_m[1]
    x = ((1:n) .- (fld(n,2)+1)) .* sampling .+
        (step.center_pixel[2]-(fld(columns,2)+1))*step.sampling_m[2]
    inside_y = findall(v -> abs(v) <= rows*step.sampling_m[1]/2, y)
    inside_x = findall(v -> abs(v) <= columns*step.sampling_m[2]/2, x)
    ky = cis.(2pi .* (y[inside_y] * transpose(fy[iy])))
    kx = cis.(2pi .* (x[inside_x] * transpose(fx[ix])))
    output = fill(Complex{T}(step.outside),n,n)
    output[inside_y,inside_x] .+= ((ky * filtered) * transpose(kx)) ./ (rows*columns)
    return output
end

_entrance_geometry(plan) = Proper.WaveFrontGeometry(plan.diameter_m,
    plan.wavelength_um * 1e-6, plan.resolution;
    beam_diam_fraction=plan.pupil_resolution / plan.resolution)

# Only a bound dense CPU train has a live wavefront to sample. Geometry
# queries and accelerator preparation keep their existing execution policy.
_prepare_circle(wf, surface, step, remaining) = nothing

function _prepare_circle(wf::Proper.WaveFront{T,Matrix{Complex{T}}}, surface,
        step, remaining) where {T}
    length(wf.field) <= div(remaining, sizeof(T)) || return nothing
    initial = _wavefront_geometry(wf)
    subsamples = Proper.antialias_subsampling()
    mask = similar(wf.field, T)
    # Use the same fractional coverage and precision as Proper's CPU
    # circle. Obscuration complements the rounded coverage in field precision.
    try
        _restore_wavefront_geometry!(wf, surface)
        Proper.prop_ellipse!(mask, wf, step.radius_m, step.radius_m)
    finally
        _restore_wavefront_geometry!(wf, initial)
    end
    step.op === :circular_obscuration && (mask .= one(T) .- mask)
    return CircularTransmission(ifftshift(mask), subsamples)
end

Base.@nospecializeinfer function _prepare_train_geometry(
        @nospecialize(plan::OpticalTrainPlan{T}), target, @nospecialize(wavefront=nothing)) where {T}
    n = plan.resolution
    wf = _entrance_geometry(plan)
    # Index 1 is the entrance. Each following surface is the geometry just after
    # its optical step, including PROPER's reference-surface transition.
    entrance = _wavefront_geometry(wf)
    surfaces = Vector{typeof(entrance)}(undef, length(plan.steps) + 1)
    surfaces[1] = entrance
    masks = Vector{Union{Nothing,AbstractMatrix,CircularTransmission{T}}}(undef, length(plan.steps))
    # Limit extra retained transmissions per independent train. Shared
    # prefixes and suffixes borrow the same masks as the original paths.
    remaining = 32 * 1024^2
    for index in eachindex(masks)
        step = getfield(plan.steps, index)
        sampling = Proper.prop_get_sampling(wf)
        mask = if step.op === :circular_mask
            isfinite(sampling) && sampling > 0 ||
                throw(AOG.AlgorithmGraphError("circular mask has invalid plane sampling"))
            center = fld(n,2)+1
            for (index, circle) in pairs(step.circles)
                j = round(Int, clamp(circle.x_m/sampling+center, 1, n))
                i = round(Int, clamp(circle.y_m/sampling+center, 1, n))
                hypot((j-center)*sampling-circle.x_m, (i-center)*sampling-circle.y_m) <= circle.radius_m ||
                    throw(AOG.AlgorithmGraphError(
                        "circular mask '$(step.name)' circle $index has no represented sample on the $(n)x$(n) grid at sampling $(sampling) m; increase sampling support or revise the declared ideal mask"))
            end
            centered = Matrix{T}(undef, n, n)
            for j in 1:n, i in 1:n
                x = (j-fld(n,2)-1)*sampling
                y = (i-fld(n,2)-1)*sampling
                inside = any(c -> hypot(x-c.x_m,y-c.y_m) <= c.radius_m, step.circles)
                centered[i,j] = T(step.mode === :transmit ? inside : !inside)
            end
            centered
        elseif step.op === :sampled_mask
            _resample_mask(step, n, sampling)
        else
            nothing
        end
        _train_surface!(wf, step)
        surfaces[index + 1] = _wavefront_geometry(wf)
        masks[index] = if mask !== nothing
            # The prescription is centered. Store fixed masks in the FFT order of wf.field.
            copyto!(Backends.allocate_device_array(target, eltype(mask), n, n), ifftshift(mask))
        elseif step.op in (:circular_aperture, :circular_obscuration)
            circle = _prepare_circle(wavefront, surfaces[index], step, remaining)
            isnothing(circle) || (remaining -= sizeof(circle.values))
            circle
        end
    end
    _require_output_reference(plan.output_quantity, wf)
    return (; masks=Tuple(masks), surfaces=FixedSizeVectorDefault{typeof(entrance)}(surfaces))
end

function AOG.prepare_graph_node(::Type{OpticalTrainNode{T}}, plan::OpticalTrainPlan{T},
        ::NamedTuple{()}, inputs::NamedTuple,
        outputs::NamedTuple{(:output,)}, ::NamedTuple{()}, target) where {T}
    return _prepare_train_owner(plan, inputs, outputs, target, nothing)
end

Base.@nospecializeinfer function _prepare_train_owner(@nospecialize(plan::OpticalTrainPlan),
        @nospecialize(inputs), @nospecialize(outputs), target, @nospecialize(geometry);
        whole_train=true)
    owner = if plan.pupil_grid !== nothing || !isempty(plan.opd_indices)
        _prepare_runtime_opd_train(plan, inputs, outputs, target, geometry; whole_train)
    else
        _prepare_optical_train(plan, inputs, outputs, target, geometry; whole_train)
    end
    isnothing(_scalar_train(owner).workspace.execution) && _prepare_train_capture!(owner, target)
    return owner
end

_train_context(prototype, plan) = Proper.RunContext(typeof(prototype))

function _train_context(prototype::Matrix{<:Union{ComplexF32,ComplexF64}}, plan)
    if Backends._measured_ffts_enabled() &&
            any(step -> step.op in (:propagate, :propagate_to_focus), plan.steps)
        context = Proper.RunContext(typeof(prototype); fft_planning=Proper.FFTMeasureStyle())
        # Proper normally plans on first propagation. Finish its search on
        # disposable storage before the entrance is bound and wisdom exported.
        n = plan.resolution
        Proper.ensure_fft_plans!(Proper.fft_workspace(context), n, n,
            Proper.fft_planning_style(context))
        return context
    end
    return Proper.RunContext(typeof(prototype))
end

Base.@nospecializeinfer function _prepare_optical_train(
        @nospecialize(plan::OpticalTrainPlan{T}), @nospecialize(inputs), @nospecialize(outputs),
        target, @nospecialize(geometry=nothing); whole_train=true) where {T}
    n = plan.resolution
    for (array, shape, numeric_type) in
            ((inputs.pupil_opd, (plan.pupil_resolution, plan.pupil_resolution), T),
             (inputs.pupil_amplitude, (plan.pupil_resolution, plan.pupil_resolution), T),
             (outputs.output, (n,n), _output_type(T, plan.output_quantity)))
        eltype(array) === numeric_type && size(array) == shape && Backends.compute_device(array) == target ||
            throw(AOG.AlgorithmGraphError("Proper optical train buffer contract mismatch"))
    end
    # Own the FFT buffer from the entrance onwards. No disposable propagation
    # is needed to move the wavefront onto its final storage before capture.
    prototype = Backends.allocate_device_array(target, Complex{T}, 0, 0)
    context = _train_context(prototype, plan)
    field = Proper.ensure_fft_scratch!(Proper.fft_workspace(context), n, n)
    wavefront = Proper.prop_begin!(field, plan.diameter_m, plan.wavelength_um * 1e-6;
        beam_diam_fraction=plan.pupil_resolution/n, geometry_type=Float64, context)
    padded_opd = Backends.allocate_device_array(target, T, n, n)
    padded_amplitude = similar(padded_opd)
    fill!(padded_opd, 0)
    fill!(padded_amplitude, 0)
    if geometry === nothing
        geometry = _prepare_train_geometry(plan, target, wavefront)
    end
    pupil_only = plan.pupil_grid === nothing && _use_pupil_support(
        Backends.execution_style(field), plan.pupil_resolution, n)
    pupil_only && Base.require_one_based_indexing(inputs.pupil_opd, inputs.pupil_amplitude)
    workspace = OpticalTrainWorkspace(wavefront, context, padded_opd, padded_amplitude,
        pupil_only, geometry.masks, nothing)
    owner = OpticalTrainOwner(plan, workspace, inputs.pupil_opd, inputs.pupil_amplitude,
        outputs.output, geometry.surfaces, plan.output_quantity)
    execution = whole_train ? _prepare_train_execution(owner, target) : nothing
    if execution !== nothing
        workspace = OpticalTrainWorkspace(wavefront, context, padded_opd, padded_amplitude,
            pupil_only, geometry.masks, execution)
        owner = OpticalTrainOwner(plan, workspace, inputs.pupil_opd, inputs.pupil_amplitude,
            outputs.output, geometry.surfaces, plan.output_quantity)
    end
    return owner
end

_prepare_train_capture!(owner, target) = nothing

function _prepare_train_capture!(owner,
        ::Backends.AcceleratorComputeDevice{<:Union{Backends.CUDABackend,Backends.AMDGPUBackend}})
    # Ordinary trains still need to populate their workspaces. Prepared trains
    # get their one complete warmup at the enclosing graph capture boundary.
    AOG.step_graph_node!(owner)
    AOG.reset_graph_node!(owner)
    return nothing
end

# Keep the host interpolation separate as a reference for fused device sampling.
_fuse_grid_interpolation(::Backends.ScalarCPUStyle) = false
_fuse_grid_interpolation(::Backends.AcceleratorStyle) = true

function _begin_device_entrance!(owner, phase, sampling...)
    plan, workspace = owner.plan, owner.workspace
    Proper._begin_entrance!(workspace.wavefront, plan.diameter_m,
        plan.wavelength_um * 1e-6,
        plan.pupil_resolution / plan.resolution, owner.pupil_amplitude, owner.pupil_opd,
        phase, (workspace.padded_amplitude, workspace.padded_opd), sampling...)
    return nothing
end

# Limit the extra clear to sparse, centered pupils. On small GPU grids
# a single full-field launch can cost less than launching twice.
_use_pupil_support(::Backends.ScalarCPUStyle, p, n) = p <= fld(n, 2)
_use_pupil_support(::Backends.AcceleratorStyle, p, n) = n >= 1024 && p <= fld(n, 2)

@kernel function _padded_pupil_kernel!(field, padded_amplitude, padded_opd,
        amplitude, opd, phase)
    i, j = @index(Global, NTuple)
    n, p = size(field, 1), size(amplitude, 1)
    # The input origin fld(p,2)+1 lands at fld(n,2)+1 in the retained
    # maps and at 1 in FFT order, including for odd pupils on even grids.
    y, x = i - fld(p, 2), j - fld(p, 2)
    row, column = y + fld(n, 2), x + fld(n, 2)
    y <= 0 && (y += n)
    x <= 0 && (x += n)
    @inbounds begin
        a, d = amplitude[i, j], opd[i, j]
        padded_amplitude[row, column] = a
        padded_opd[row, column] = d
        # E = A exp(i 2π OPD / λ), with Proper's prepared phase arithmetic.
        field[y, x] = Proper._entrance_phase(one(eltype(field)) * a, d, phase)
    end
end

function _begin_padded_pupil!(owner, phase)
    workspace = owner.workspace
    wf = workspace.wavefront
    _restore_wavefront_geometry!(wf, first(owner.surfaces))
    isnothing(phase) || phase.wavelength_m == wf.wavelength_m ||
        throw(ArgumentError("prepared phase wavelength changed"))
    factor = isnothing(phase) ? 2π / wf.wavelength_m : phase
    fill!(wf.field, zero(eltype(wf.field)))
    # Preparation and reset zero both borders. Only the live OPD screens
    # can subsequently write outside the centered input square.
    isempty(owner.plan.opd_indices) || fill!(workspace.padded_opd, 0)
    backend = Backends.KernelAbstractions.get_backend(wf.field)
    _padded_pupil_kernel!(backend, (16, 16))(wf.field, workspace.padded_amplitude,
        workspace.padded_opd, owner.pupil_amplitude, owner.pupil_opd, factor;
        ndrange=size(owner.pupil_amplitude))
    return nothing
end

function _begin_optical_train!(owner::OpticalTrainOwner, phase=nothing)
    owner.workspace.pupil_only && return _begin_padded_pupil!(owner, phase)
    return _begin_full_entrance!(owner, phase)
end

function _begin_full_entrance!(owner, phase)
    plan, workspace = owner.plan, owner.workspace
    if _fuse_grid_interpolation(Backends.execution_style(workspace.wavefront.field))
        return _begin_device_entrance!(owner, phase)
    end
    opd, amplitude = workspace.padded_opd, workspace.padded_amplitude
    # The amplitude border stays zero after preparation or reset. A live DM
    # can write the OPD border, so clear it before the next padded entrance.
    plan.pupil_resolution < plan.resolution && fill!(opd, 0)
    offset = fld(plan.resolution,2)-fld(plan.pupil_resolution,2)
    indices = (1:plan.pupil_resolution) .+ offset
    copyto!(view(opd, indices, indices), owner.pupil_opd)
    copyto!(view(amplitude, indices, indices), owner.pupil_amplitude)
    return _form_entrance_field!(owner, phase)
end

function _form_entrance_field!(owner, phase)
    plan, workspace = owner.plan, owner.workspace
    wf = workspace.wavefront
    Proper.prop_begin!(wf, plan.diameter_m,
        plan.wavelength_um * 1e-6;
        beam_diam_fraction=plan.pupil_resolution/plan.resolution)
    Proper.prop_multiply(wf, workspace.padded_amplitude)
    Proper._apply_phase!(wf, workspace.padded_opd, phase)
    return nothing
end

function _propagate_train_field!(owner::OpticalTrainOwner, execution::Union{Nothing,PupilExecution},
        check::C=_train_checkpoint(owner)) where {C}
    _begin_optical_train!(owner)
    optics = _train_optics(owner.workspace, execution)
    _step_train_optics!(owner.workspace, owner.plan.steps, optics, check)
    return nothing
end

# Dynamic indexing of a heterogeneous tuple can box the entire prescription
# at each surface. Bound code size for ordinary trains, which have no
# prescription length limit. Homogeneous trains use an ordinary loop.
function _step_train_optics!(workspace, steps::Tuple, masks::Tuple, check::C) where {C}
    if length(steps) > AOG._PROPER_MAX_SAMPLED_STEPS ||
            (isconcretetype(eltype(steps)) && isconcretetype(eltype(masks)))
        for i in eachindex(steps)
            _check_propagation(check)
            _train_optic!(workspace.wavefront, steps[i], masks[i], workspace.context)
        end
    else
        _step_mixed_train!(workspace, steps, masks, check, nothing, nothing)
    end
    return nothing
end

function _step_train_execution!(owner, execution)
    train = _scalar_train(owner)
    _propagate_train_field!(owner, execution)
    _finish_optical_train!(train.workspace.wavefront, train.output, train.finish)
    return nothing
end

AOG.step_graph_node!(owner::OpticalTrainOwner) =
    _step_train_execution!(owner,owner.workspace.execution)

AOG.optical_sampling_m(plan::OpticalTrainPlan) =
    last(_prepare_train_geometry(plan, Backends.HostComputeDevice()).surfaces).sampling_m

AOG.optical_sampling_m(owner::OpticalTrainOwner) = last(owner.surfaces).sampling_m
AOG.optical_sampling_requires_step(::OpticalTrainOwner) = false
# Every scalar train step restarts the wavefront from the two bound pupil inputs.
AOG._is_stateless_optical_node(::OpticalTrainOwner) = true
_optical_train_capture_capability(::Backends.AbstractComputeDevice) = AOG.GraphNodeCaptureUnsupported()
_optical_train_capture_capability(::Backends.AcceleratorComputeDevice{<:Union{Backends.CUDABackend,Backends.AMDGPUBackend}}) = AOG.GraphNodeCaptureSafe()
AOG.graph_node_capture_capability(owner::OpticalTrainOwner) =
    _optical_train_capture_capability(Backends.compute_device(owner.output))

function AOG.reset_graph_node!(owner::OpticalTrainOwner)
    fill!(owner.workspace.padded_opd, 0)
    fill!(owner.workspace.padded_amplitude, 0)
    fill!(owner.output, 0)
    return nothing
end

import AdaptiveOpticsSim.Optics
include("proper_field_response.jl")
include("proper_opd.jl")
include("proper_spectrum.jl")
include("proper_shared_prefix.jl")
include("proper_pixels.jl")
include("proper_prepared_train.jl")
include("proper_pupil_fft.jl")
include("proper_differential.jl")
include("compiled_paths.jl")
include("compiled_paths_node.jl")

# Exercise the configuration and host preparation paths without planning a
# device FFT, opening an instrument file or retaining a live graph.
@compile_workload begin
    let mask = Dict("op" => "sampled_mask", "name" => "stop", "amplitude" => "stop",
            "sampling_m" => [0.001, 0.001], "center_pixel" => [5.0, 5.0],
            "outside_amplitude" => 0.0, "outside_phase_rad" => 0.0)
        config = Dict("resolution" => 8, "diameter_m" => 0.008, "wavelength_um" => 1.55,
            "steps" => [mask, Dict("op" => "lens", "focal_length_m" => 0.1),
                Dict("op" => "propagate", "distance_m" => 0.1)])
        source = Dict("schema_version" => 1, "name" => "relay",
            "nodes" => [Dict("name" => "optics", "type" => "proper_optical_train_f32",
                "config" => config, "bindings" => Dict("stop" => "mask"))],
            "inputs" => [Dict("name" => key, "binding" => key,
                "destination" => "optics.pupil_" * key) for key in ("opd", "amplitude")],
            "outputs" => [Dict("name" => "intensity", "source" => "optics.output")])
        bindings = (; mask=ones(Float32, 8, 8), opd=zeros(Float32, 8, 8),
            amplitude=ones(Float32, 8, 8))
        AOG.prepare_algorithm_graph(AOG.load_algorithm_graph(source; bindings))
    end
end

AOG._readonly_optical_sampling(::Union{OpticalTrainOwner,RuntimeOPDTrainOwner,
    PolychromaticOpticalTrainOwner,CompiledPathsOwner}) = true

AOG._sample_validation_flags(::Union{OpticalTrainOwner,RuntimeOPDTrainOwner,
    PolychromaticOpticalTrainOwner}) = ()
AOG._sample_validation_flags(owner::CompiledPathsOwner) = (owner.workspace.validation.device,)

end
