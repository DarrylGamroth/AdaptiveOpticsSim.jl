# Only visits with local parameter dependence need a primal value. Count
# native planes before allocating any payload, even on a large path tree.
function _ghost_checkpoints(model, modes, limit)
    limit >= 0 || throw(ArgumentError("negative checkpoint budget"))
    iszero(limit) && return nothing
    surfaces = [any(m -> m.face == i, modes) for i in eachindex(model.screens)]
    gaps = [any(m -> m.gap == i && !iszero(m.thickness_m), modes)
        for i in eachindex(model.plan.transfers)]
    return _ghost_checkpoints(model, surfaces, gaps, limit)
end

function _ghost_checkpoints(model::PreparedGhostPaths{T}, surfaces, gaps, limit) where {T}
    plan = model.plan
    function required(step)
        source = surfaces[plan.actions[step.action].face]
        spectrum = step.gap != 0 && gaps[step.gap]
        piston = step.output != 0 && any(i -> gaps[i] &&
            plan.ledger[step.output].passes[i] > 1, eachindex(gaps))
        return source, spectrum, piston
    end
    count = sum(step -> sum(required(step)), plan.steps)
    count <= limit ÷ sizeof(model.input) || return nothing
    plane(active) = active ? similar(model.input) : nothing
    snapshots = _GhostCheckpoint{T}[]
    for step in plan.steps
        source, spectrum, piston = required(step)
        push!(snapshots, _GhostCheckpoint{T}(plane(source), plane(spectrum), plane(piston)))
    end
    return FixedSizeVectorDefault{_GhostCheckpoint{T}}(snapshots)
end

# With fixed entrance illumination the tangent stays zero until a local
# derivative is needed. Stop at the first fork so no skipped visit can
# leave a live branch slot uninitialized. The adjoint stops at the same cut.
function _ghost_first_step(steps, checkpoints, directions)
    isnothing(checkpoints) && return 1
    any(mode -> !isnothing(mode.incident), directions) && return 1
    for (i, step) in enumerate(steps)
        step.source == step.target || return i
        (; source, spectrum, exit) = checkpoints[i]
        isnothing(source) && isnothing(spectrum) && isnothing(exit) || return i
    end
    return length(steps) + 1
end

# Terminal phasors use only the extra thickness relative to the direct beam.
@inline function _ghost_piston(paths, step, mode)
    return mode.gap == 0 ? zero(mode.carrier_rate) :
        mode.carrier_rate * (paths.ledger[step.output].passes[mode.gap] - 1)
end

# Apply the local product rule as source * sum(x[j] * multiplier[j]).
# Only the sum can be shared between visits. A different incident field
# reaches each surface, even when the derivative maps coincide.
function _ghost_same_surface(plan, action, cached)
    action == cached && return true
    iszero(cached) && return false
    face = plan.paths.actions[action].face
    plan.paths.actions[cached].face == face || return false
    a, b = mod1(action, 4), mod1(cached, 4)
    for mode in plan.directions
        mode.face == face || continue
        mode.multipliers[a] === mode.multipliers[b] || return false
    end
    return true
end

function _ghost_add_surface!(t, combined, source, plan, x, action, cached)
    if !_ghost_same_surface(plan, action, cached)
        face = plan.paths.actions[action].face
        port = mod1(action, 4)
        # Stream two maps per pass over scratch, preserving mode order.
        pending = 0
        initialized = false
        for (j, mode) in enumerate(plan.directions)
            mode.face == face && !iszero(x[j]) || continue
            if iszero(pending)
                pending = j
                continue
            end
            a = plan.directions[pending].multipliers[port]
            b = mode.multipliers[port]
            if initialized
                @. combined = (combined + x[pending] * a) + x[j] * b
            else
                @. combined = x[pending] * a + x[j] * b
                initialized = true
            end
            pending = 0
        end
        if !iszero(pending)
            factor = plan.directions[pending].multipliers[port]
            if initialized
                @. combined += x[pending] * factor
            else
                @. t += x[pending] * (source * factor)
            end
        end
        initialized || return cached
    end
    @. t += source * combined
    return action
end

function _ghost_pushforward!(y, A, x, checkpoints)
    plan, work = A.plan, A.workspace
    paths = plan.paths
    (; tangents, fft) = work
    fill!(work.sum, 0)
    fill!(first(tangents), 0)
    for (j, mode) in enumerate(plan.directions)
        input = mode.incident
        isnothing(input) || (@. tangents[1] += x[j] * input)
    end
    combined = first(work.fields)
    cached = 0
    for i in plan.first_step:length(paths.steps)
        step = paths.steps[i]
        action = paths.actions[step.action]
        t = _ghost_visit!(tangents[step.target], tangents[step.source], action,
            plan.phasors[action.face])
        (; source, spectrum, exit) = checkpoints[i]
        if !isnothing(source)
            cached = _ghost_add_surface!(t, combined, source, plan, x, step.action, cached)
        end
        if step.gap != 0
            transfer = paths.transfers[step.gap]
            if isnothing(spectrum)
                isempty(transfer) || _enqueue_fresnel!(t, transfer, fft)
            else
                enqueue_fft_plan!(t, fft.forward)
                # Apply the nominal transfer exactly once. At zero distance
                # only its derivative remains. The saved spectrum includes H.
                pending = !isempty(transfer)
                for (j, mode) in enumerate(plan.directions)
                    mode.gap == step.gap && !iszero(x[j]) || continue
                    if pending
                        @. t = t * transfer + x[j] * (mode.transfer * spectrum)
                        pending = false
                    else
                        @. t += x[j] * (mode.transfer * spectrum)
                    end
                end
                pending && (t .*= transfer)
                enqueue_fft_plan!(t, fft.inverse)
            end
        else
            carrier = paths.carriers[step.output]
            if isnothing(exit)
                @. work.sum += carrier * t
            else
                rate = zero(eltype(x))
                for (j, mode) in enumerate(plan.directions)
                    rate += x[j] * _ghost_piston(paths, step, mode)
                end
                @. work.sum += carrier * (t + (im * rate) * exit)
            end
        end
    end

    kernel = paths.interpolation
    output = if isnothing(kernel)
        work.sum
    else
        mul!(work.intermediate, kernel, work.sum)
        mul!(work.output, work.intermediate, transpose(kernel))
    end
    if plan.intensity
        @inbounds for i in eachindex(output)
            y[i] = 2 * real(conj(plan.reference[i]) * output[i])
        end
        for (j, mode) in enumerate(plan.directions)
            gain = mode.detector_gain
            _ghost_inactive_gain(gain) && continue
            @inbounds for i in eachindex(output)
                y[i] += x[j] * _ghost_gain(gain, i) * abs2(plan.reference[i])
            end
        end
    else
        @inbounds for i in eachindex(output)
            y[i] = real(output[i])
            y[i + length(output)] = imag(output[i])
        end
    end
    return y
end

struct _GhostProjection{T,M,V}
    coefficients::V
    directions::FixedSizeVectorDefault{_GhostDirection{T,M}}
    scratch::Matrix{M}
end

# Real pairing of complex perturbations. In the Fourier plane Parseval
# contributes 1 / length(field) because the forward FFT is unnormalised.
function _ghost_contract(seed, source, factor)
    value = zero(real(eltype(seed)))
    # Independent pixels permit a vector reduction of the real pairing.
    @inbounds @simd for i in eachindex(seed)
        value += real(conj(seed[i]) * (factor[i] * source[i]))
    end
    return value
end

# The phase checkpoint contains im * E. Form the real phase cotangent
# once per visit before projecting it onto the real direction maps.
function _ghost_surface_pullback!(projection::_GhostProjection{T,T}, step, action,
        seed, source) where {T}
    phase = projection.scratch
    @. phase = real(conj(seed) * source)
    for (j, mode) in enumerate(projection.directions)
        mode.face == action.face || continue
        projection.coefficients[j] += dot(phase, first(mode.multipliers))
    end
end

function _ghost_surface_pullback!(projection::_GhostProjection, step, action, seed, source)
    for (j, mode) in enumerate(projection.directions)
        mode.face == action.face || continue
        factor = mode.multipliers[mod1(step.action, 4)]
        projection.coefficients[j] += _ghost_contract(seed, source, factor)
    end
end

function _ghost_gap_pullback!(projection::_GhostProjection, step, seed, spectrum)
    for (j, mode) in enumerate(projection.directions)
        mode.gap == step.gap || continue
        projection.coefficients[j] += _ghost_contract(seed, spectrum, mode.transfer) / length(seed)
    end
end

function _ghost_exit_pullback!(projection::_GhostProjection, paths, step, seed, exit)
    value = -imag(dot(seed, exit))
    for (j, mode) in enumerate(projection.directions)
        projection.coefficients[j] += _ghost_piston(paths, step, mode) * value
    end
end

function _ghost_reverse_visit!(parent, seed, action)
    weights = action.map
    if action.reflection
        # The reflected child used a new slot. Its sibling may already have
        # contributed to the parent. Retire the child before reusing its slot.
        if isnothing(weights)
            @. parent += conj(action.weight) * seed
        else
            @. parent += conj(weights) * seed
        end
        fill!(seed, 0)
    elseif isnothing(weights)
        # Unit transmission already has the phased seed in the parent slot.
        if parent !== seed || !isone(action.weight)
            @. parent = conj(action.weight) * seed
        end
    else
        @. parent = conj(weights) * seed
    end
end

# Reverse the depth-first schedule. Transmission overwrites a slot, reflection
# forks it. A slot with no surviving transmitted child starts with zero seed.
function _ghost_reverse!(projection, paths, phasors, checkpoints, work, first_step=1)
    (; tangents, fft) = work
    kernel = paths.interpolation
    if !isnothing(kernel)
        # Adjoint of K * field * transpose(K) without allocating conj(K).
        conj!(work.output)
        mul!(work.intermediate, work.output, kernel)
        conj!(work.intermediate)
        mul!(work.sum, adjoint(kernel), work.intermediate)
    end
    for slot in tangents
        fill!(slot, 0)
    end
    for i in length(paths.steps):-1:first_step
        step = paths.steps[i]
        action = paths.actions[step.action]
        seed = tangents[step.target]
        (; source, spectrum, exit) = checkpoints[i]
        if step.output != 0
            carrier = conj(paths.carriers[step.output])
            @. seed = carrier * work.sum
            isnothing(exit) || _ghost_exit_pullback!(projection, paths, step, seed, exit)
        else
            transfer = paths.transfers[step.gap]
            if !isempty(transfer) || !isnothing(spectrum)
                enqueue_fft_plan!(seed, fft.forward)
                isnothing(spectrum) || _ghost_gap_pullback!(projection, step, seed, spectrum)
                isempty(transfer) || (@. seed *= conj(transfer))
                enqueue_fft_plan!(seed, fft.inverse)
            end
        end
        isnothing(source) || _ghost_surface_pullback!(projection, step, action, seed, source)
        phasor = phasors[action.face]
        isnothing(phasor) || (@. seed *= conj(phasor))
        _ghost_reverse_visit!(tangents[step.source], seed, action)
    end
    return first(tangents)
end

function _ghost_pullback!(x, A, y, checkpoints)
    plan, work = A.plan, A.workspace
    seed = isnothing(plan.paths.interpolation) ? work.sum : work.output
    fill!(x, 0)
    if plan.intensity
        @inbounds for i in eachindex(seed)
            seed[i] = 2 * y[i] * plan.reference[i]
        end
        for (j, mode) in enumerate(plan.directions)
            gain = mode.detector_gain
            _ghost_inactive_gain(gain) && continue
            value = zero(eltype(x))
            @inbounds for i in eachindex(seed)
                value += y[i] * _ghost_gain(gain, i) * abs2(plan.reference[i])
            end
            x[j] = value
        end
    else
        @inbounds for i in eachindex(seed)
            seed[i] = complex(y[i], y[i + length(seed)])
        end
    end
    projection = _GhostProjection(x, plan.directions, first(work.fields))
    input = _ghost_reverse!(projection, plan.paths, plan.phasors, checkpoints, work, plan.first_step)
    for (j, mode) in enumerate(plan.directions)
        isnothing(mode.incident) || (x[j] += real(dot(input, mode.incident)))
    end
    return x
end
