# Separate the drive clock from optical evaluation. The mirror owns the
# requested command, realized coefficients and OPD, including any grid view.
struct _StrokeCurve{T}
    knots::FixedSizeVectorDefault{T}
    values::FixedSizeMatrixDefault{T}
end

_prepare_stroke(::Nothing, T, n) = nothing
function _prepare_stroke(stroke::NamedTuple, T, n)
    length(stroke) == 2 && haskey(stroke, :commands) && haskey(stroke, :coefficients) ||
        throw(InvalidConfiguration("stroke requires commands and coefficients"))
    x, y = stroke.commands, stroke.coefficients
    x isa AbstractVector{<:Real} && y isa AbstractMatrix{<:Real} &&
        length(x) >= 2 && size(y, 1) == length(x) && size(y, 2) in (1, n) ||
        throw(DimensionMismatchError("expected knots and a knots × (1 or actuators) table"))
    Base.require_one_based_indexing(x, y)
    all(a -> execution_style(a) isa ScalarCPUStyle, (x, y)) ||
        throw(UnsupportedAlgorithm("stroke curves require CPU arrays"))
    knots, values = Vector{T}(x), Matrix{T}(y)
    all(isfinite, knots) && all(isfinite, values) &&
        all(d -> isfinite(d) && d > 0, diff(knots)) ||
        throw(InvalidConfiguration("expected finite coefficients and increasing command knots"))
    return _StrokeCurve(FixedSizeVectorDefault(knots), FixedSizeMatrixDefault(values))
end

@inline _stroke(::Nothing, u, i) = u
@inline function _stroke(curve::_StrokeCurve, u, i)
    knots, values = curve.knots, curve.values
    col = size(values, 2) == 1 ? 1 : i
    u <= first(knots) && return values[1, col]
    u >= last(knots) && return values[end, col]
    k = searchsortedlast(knots, u)
    w = (u - knots[k]) / (knots[k+1] - knots[k])
    return (1-w)*values[k, col] + w*values[k+1, col]
end

mutable struct _DriveHistory{T}
    const samples::FixedSizeMatrixDefault{T}
    cursor::Int
end

struct _DMResponse{D,T,C,M,H} <: AbstractControllableOptic
    mirror::D
    sample_period_s::Float64
    weights::FixedSizeVectorDefault{Float64}
    stroke::C
    history::_DriveHistory{T}
    drive::FixedSizeVectorDefault{T}
    target::FixedSizeVectorDefault{T}
    mechanics::M
    memory::H
end

command_storage(r::_DMResponse) = command_storage(r.mirror)
surface_opd(r::_DMResponse) = surface_opd(r.mirror)

function _prepare_mechanics(target, dt, frequency, damping)
    isnothing(frequency) && isnothing(damping) && return nothing
    frequency isa Real && damping isa Real ||
        throw(InvalidConfiguration("supply both natural_frequency_hz and damping_ratio"))
    plan = SecondOrderResponsePlan(; natural_frequency_hz=frequency, damping_ratio=damping,
        sample_period_s=dt, T=eltype(target))
    return prepare_second_order_response(target, plan;
        output=FixedSizeVectorDefault(zeros(eltype(target), length(target))))
end

"""
    prepare_dm_response(dm; sample_period_s, shaping=(1.0,), stroke=nothing,
                        natural_frequency_hz=nothing, damping_ratio=nothing,
                        settling_modes=(), gas=nothing, gas_geometry=nothing,
                        creep=(), thermal=())

Bind a single-writer temporal response to a Float32 or Float64 CPU mirror.
Preparation clears the surface and starts at rest, preserving the requested
command. Use the returned optic for commands, advances and optical evaluation.
The mirror's existing health and clipping stages precede shaping.

Supply nonnegative impulse weights in current-to-oldest order. They are
normalized to unit sum. The optional `stroke=(commands=x, coefficients=Y)`
uses increasing drive knots and one column of static influence coefficients
per actuator or one shared column. Interpolation is linear with endpoint
saturation. Inputs are snapshotted. Use the mirror's command units after
static stages for x and the units expected by the influence columns for Y.

Set both resonance parameters to use the exact held-input second-order
response in each actuator. Omitting both gives instantaneous mechanics.
The clock period is in seconds, independent of optical sampling.

Use `settling_modes` for independent spatial resonances. Supply a named tuple
`(; shape, natural_frequency_hz, damping_ratio)` or a tuple of them. Each
shape is a nonzero direction in static influence coefficient order. Shapes
are normalized and must be mutually orthogonal within 1e-6. The shared
mechanics above act only on the remaining component. Creep and heating
retain their original forcing and time constants.

For molecular flow, specify a common `gas` and a `gas_geometry` for each
resonance, including the shared resonance if present. In this case the
supplied damping ratios describe vacuum losses. See [`gas_damping`](@ref).

Each slow effect accepts one named tuple or a tuple of modes. A creep mode
`(; time_constant_s, fraction)` adds a lagged fraction (scalar or per actuator)
of the signed static stroke before spatial influence multiplication. A thermal
mode `(; time_constant_s, power_weights, opd_per_power)` filters the sum of
weighted squared shaped drives, then adds the scaled full-grid OPD pattern
in metres. Specify weights per actuator and the map in metres per power unit.
Both use independent exact first-order holds and start at zero.
"""
function prepare_dm_response(dm::DeformableMirror; sample_period_s::Real, shaping=(1.0,),
        stroke=nothing, natural_frequency_hz=nothing, damping_ratio=nothing,
        settling_modes=(), gas=nothing, gas_geometry=nothing, creep=(), thermal=())
    input = command_storage(dm)
    T = eltype(input)
    execution_style(input) isa ScalarCPUStyle && T in (Float32, Float64) ||
        throw(UnsupportedAlgorithm("temporal DM response requires a Float32 or Float64 CPU mirror"))
    dt = Float64(sample_period_s)
    _positive_response_parameter(sample_period_s) && _positive_response_parameter(dt) ||
        throw(InvalidConfiguration("sample_period_s must be positive and finite"))
    shaping isa Tuple || (shaping isa AbstractVector &&
        execution_style(shaping) isa ScalarCPUStyle) ||
        throw(InvalidConfiguration("shaping must be a CPU vector or tuple"))
    weights = collect(Float64, shaping)
    total = sum(weights)
    isfinite(total) && total > 0 && all(>=(0), weights) ||
        throw(InvalidConfiguration("expected nonnegative shaping weights with finite positive sum"))
    weights ./= total
    n = length(input)
    curve = _prepare_stroke(stroke, T, n)
    history = _DriveHistory(FixedSizeMatrixDefault(zeros(T, n, length(weights))), 1)
    drive = FixedSizeVectorDefault(zeros(T, n))
    target = FixedSizeVectorDefault(zeros(T, n))
    mechanics = _prepare_settling(target, dt, natural_frequency_hz, damping_ratio,
        settling_modes, gas, gas_geometry)
    memory = _prepare_dm_memory(creep, thermal, dt, n, size(surface_opd(dm)))
    response = _DMResponse(dm, dt, FixedSizeVectorDefault(weights), curve,
        history, drive, target, mechanics, memory)
    return reset_response!(response)
end

function _sample_drive!(r)
    all(isfinite, command_storage(r)) ||
        throw(InvalidConfiguration("nonfinite requested DM command"))
    input = prepare_actuator_commands!(r.mirror)
    all(isfinite, input) || throw(InvalidConfiguration("nonfinite actuator drive"))
    return input
end

function _shape_drive!(r, input)
    history = r.history
    samples, cursor = history.samples, history.cursor
    ntaps = length(r.weights)
    for i in eachindex(input, r.drive)
        samples[i, cursor] = input[i]
        u = 0.0
        k = cursor
        for w in r.weights
            u += w * samples[i, k]
            k = k == 1 ? ntaps : k - 1
        end
        r.drive[i] = u
    end
    history.cursor = cursor == ntaps ? 1 : cursor + 1
    return nothing
end

function _stroke_targets!(r)
    for i in eachindex(r.target)
        r.target[i] = _stroke(r.stroke, r.drive[i], i)
    end
end

"""
    advance_response!(response, steps=1)

Advance a prepared DM by `steps` positive integer clock ticks with the current
command held. Apply shaping and dynamics on every tick. Render once and return
the borrowed end-of-interval OPD in metres. Use `update_surface!(response)`
to render again without advancing time or adopting a new command.
"""
function advance_response!(r::_DMResponse, steps::Integer=1)
    !(steps isa Bool) && 0 < steps <= typemax(Int) ||
        throw(InvalidConfiguration("expected a positive tick count"))
    input = _sample_drive!(r)
    for _ in 1:Int(steps)
        _shape_drive!(r, input)
        _stroke_targets!(r)
        isnothing(r.mechanics) || advance_response!(r.mechanics)
        _advance_memory!(r.memory, r.drive, r.target, false)
    end
    update_surface!(r)
    return surface_opd(r)
end

function update_surface!(r::_DMResponse)
    position = isnothing(r.mechanics) ? r.target : r.mechanics.output
    _realize_stroke!(r.mirror.state.actuator_coefs, r.memory, position)
    opd = _render_dm_surface!(r.mirror)
    _add_thermal!(opd, r.memory)
    return r
end

"""
    reset_response!(response; equilibrate=false)

Reset a prepared DM to rest with zero history, stroke and velocity. With
`equilibrate=true`, initialize at the current command held indefinitely,
including drive history, static stroke, creep and power. Both forms preserve
the command, render the surface, and return the response.
"""
function reset_response!(r::_DMResponse; equilibrate::Bool=false)
    samples = r.history.samples
    if equilibrate
        input = _sample_drive!(r)
        samples .= input
        copyto!(r.drive, input)
        _stroke_targets!(r)
    else
        fill!(samples, 0)
        fill!(r.drive, 0)
        fill!(r.target, 0)
    end
    _advance_memory!(r.memory, r.drive, r.target, true)
    r.history.cursor = 1
    _reset_mechanics!(r.mechanics, r.target)
    return update_surface!(r)
end
