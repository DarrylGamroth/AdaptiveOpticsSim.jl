# Refresh both real maps on every invocation, including captured replay.
# The interpolation is real(K * X * transpose(K)), without conjugation.
function _compiled_paths_map_entrance!(owner, check=nothing)
    w, inputs = owner.workspace, owner.inputs
    for (kernel, phase, attenuation) in w.entrance_maps.maps
        _check_propagation(check)
        _compiled_paths_interpolate!(w.operations[phase], kernel, inputs.entrance_opd,
            w.prepared_mul_coefficients)
        _compiled_paths_interpolate!(w.operations[attenuation], kernel,
            inputs.entrance_attenuation, w.prepared_mul_coefficients)
    end
    return nothing
end

function _compiled_paths_apply_entrance!(owner, op, index)
    w, inputs = owner.workspace, owner.inputs
    work = w.operations[index]
    slot = w.entrance_maps.slots[index]
    if iszero(slot)
        _compiled_paths_interpolate!(work, op.array, inputs.entrance_opd,
            w.prepared_mul_coefficients)
        AdaptiveOpticsSim.Optics.apply_phase_async!(work.electric_field, work.opd)
        attenuation = _compiled_paths_interpolate!(work, op.array,
            inputs.entrance_attenuation, w.prepared_mul_coefficients)
    else
        _, phase, amplitude = w.entrance_maps.maps[slot]
        AdaptiveOpticsSim.Optics.apply_phase_async!(work.electric_field, w.operations[phase].opd)
        attenuation = w.operations[amplitude].opd
    end
    @. w.field *= exp(-attenuation)
    return nothing
end

# The first field has already been packed. Join the outgoing scale,
# quadratic phase and gain to the next mask, edge and incoming phase in
# PROPER's order. A cropped resampler can consume the final PTP spectrum.
function _compiled_paths_continue!(w, sequence, offset, first, last; keep_spectrum=false)
    backend = KernelAbstractions.get_backend(w.field)
    shift = fld(size(w.field, 1), 2)
    previous = w.propagation[offset + first]
    Proper._propagation_fft!(previous)
    prior = sequence[first]
    for index in (first + 1):last
        op = sequence[index]
        op.kind == PathMultiply && continue
        next = w.propagation[offset + index]
        preceding = sequence[index - 1]
        mask = preceding.kind == PathMultiply ? preceding.array : nothing
        edge = _compiled_paths_edge(w.edge_multiplier, op)
        Proper._propagation_join_kernel!(backend, (16, 16))(
            previous.field, previous.after, previous.scale, _compiled_paths_branch_gain(prior),
            (mask, edge), next.before, shift; ndrange=size(w.field))
        if keep_spectrum && index == last
            Backends.enqueue_fft_plan!(next.field, next.forward)
        else
            Proper._propagation_fft!(next)
        end
        previous, prior = next, op
    end
    return previous
end

function _compiled_paths_execute_group!(w, sequence, offset, step)
    input = iszero(step.cache) ? w.field : w.shared_prefixes[step.cache]
    start = step.index
    if sequence[start].kind == PathNormalize
        # Finish the same reduction before packing. Compute E / √P on
        # each read, before the sampled mask, edge and incoming phase.
        power = _compiled_paths_power!(input, w.normalization)
        input = Base.Broadcast.instantiate(Base.broadcasted(_normalized_sample, input, power))
        start += 1
    end
    masked = sequence[start].kind == PathMultiply
    mask = masked ? sequence[start].array : nothing
    first = start + masked
    initial = w.propagation[offset + first]
    edge = _compiled_paths_edge(w.edge_multiplier, sequence[first])
    backend = KernelAbstractions.get_backend(w.field)
    n = size(w.field, 1)
    Proper._propagation_pack_kernel!(backend, (16, 16))(
        initial.field, input, (mask, edge), initial.before, fld(n, 2); ndrange=size(w.field))
    last = _compiled_paths_continue!(w, sequence, offset, first, step.stop)
    gain = _compiled_paths_branch_gain(sequence[step.stop])
    Proper._propagation_unpack_kernel!(backend, (16, 16))(
        w.field, last.field, last.after, last.scale, gain, cld(n, 2); ndrange=size(w.field))
    return nothing
end

function _compiled_paths_execute_schedule!(owner, sequence, offset, schedule, steps=owner.execution.steps, check=nothing)
    w = owner.workspace
    for position in schedule.first:schedule.last
        _check_propagation(check)
        step = steps[position]
        kind = step.kind
        if kind == LoadCheckpoint
            Backends.copyto_backend_async!(w.field,w.shared_prefixes[step.cache])
            continue
        elseif kind == StoreCheckpoint
            Backends.copyto_backend_async!(w.shared_prefixes[step.cache],w.field)
            continue
        end
        index = step.index
        op = sequence[index]
        work = w.operations[offset+index]
        if kind == ExecuteMultiply
            w.field .*= op.array
        elseif kind == ExecuteNormalize
            _compiled_paths_normalize!(w.field,w.normalization)
        elseif kind == ExecutePropagation
            _compiled_paths_proper!(w,op,w.propagation[offset+index])
        elseif kind == ExecutePropagationGroup
            _compiled_paths_execute_group!(w, sequence, offset, step)
        elseif kind == ExecutePropagationResample
            _compiled_paths_proper_resample!(w,op,sequence[index+1],sequence[index+2],
                w.operations[offset+index+2],w.propagation[offset+index],
                w.propagation[offset+index+1],Val(false))
        elseif kind == ExecuteCancelledResample
            _compiled_paths_proper_resample!(w,op,sequence[index+1],sequence[index+2],
                w.operations[offset+index+2],w.propagation[offset+index],
                w.propagation[offset+index+1],Val(true))
        elseif kind == ExecuteSpectralMultiplier
            _compiled_paths_filter!(w.field,w.field,op.array,w.physical_fft)
        elseif kind == ExecuteResample
            _compiled_paths_resample!(w,op,work)
        elseif kind == ExecuteLiveDM
            _compiled_paths_interpolate!(work,op.array,owner.inputs.dm_opd,w.prepared_mul_coefficients)
            AdaptiveOpticsSim.Optics.apply_phase_async!(work.electric_field,work.opd)
        elseif kind == ExecuteLiveEntrance
            _compiled_paths_apply_entrance!(owner, op, offset + index)
        else
            throw(ArgumentError("unknown compiled execution step"))
        end
    end
    return nothing
end
