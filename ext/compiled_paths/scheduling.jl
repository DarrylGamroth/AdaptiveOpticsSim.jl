# Group adjacent prepared propagations sharing raw FFT storage. A single
# sampled mask may precede each transform. The caller bounds the range at
# every checkpoint. Keep the terminal PTP/resampling reduction intact.
function _compiled_paths_resample_tail(sequence, index, last)
    return index + 2 <= last && sequence[index + 1].kind == PathTransferFunction &&
        sequence[index + 2].kind == PathResample
end

function _compiled_paths_group_end(sequence, propagation, offset, first, last)
    stop = first - 1
    while stop < last
        index = stop + 1
        sequence[index].kind == PathMultiply && (index += 1)
        index <= last || break
        transform = propagation[offset + index]
        transform === nothing && break
        _compiled_paths_resample_tail(sequence, index, last) && break
        if stop >= first && transform.field !== propagation[offset + stop].field
            break
        end
        stop = index
    end
    return stop
end

# Plan from one workspace. A cropped entrance map is valid only for the
# masked update that restores the full grid before the next operation.
function _compiled_paths_prepare_range!(steps, sequence, workspace, offset, first, last)
    propagation = workspace.propagation
    index = first
    while index <= last
        op = sequence[index]
        if op.kind == PathMultiply && index + 2 <= last &&
                !isnothing(workspace.operations[offset + index + 1].screen)
            push!(steps, PathExecutionStep(ExecuteMaskedScreen, index, index + 2, 0))
            index += 3
            continue
        elseif op.kind in (PathNormalize, PathMultiply, PathTransferFunction, PathFourierTransform)
            # The first pack can consume a normalization inside this range.
            # A checkpoint or a terminal resampler still ends the group.
            start = index + (op.kind == PathNormalize)
            stop = _compiled_paths_group_end(sequence, propagation, offset, start, last)
            if stop > index
                push!(steps, PathExecutionStep(ExecutePropagationGroup, index, stop, 0))
                index = stop + 1
                continue
            end
            if op.kind == PathNormalize
                kind = ExecuteNormalize
            elseif op.kind == PathMultiply
                kind = ExecuteMultiply
            elseif _compiled_paths_resample_tail(sequence, index, last)
                tail = propagation[offset + index + 1]
                kind = tail !== nothing && tail.direction == 2 ?
                    ExecuteCancelledResample : ExecutePropagationResample
                push!(steps, PathExecutionStep(kind, index, 0, 0))
                index += 3
                continue
            else
                kind = ExecutePropagation
            end
        elseif op.kind == PathSpectralMultiplier
            kind = ExecuteSpectralMultiplier
        elseif op.kind == PathResample
            kind = ExecuteResample
        elseif op.kind == PathLiveScreen
            kind = op.source == 1 ? ExecuteLiveDM : ExecuteLiveEntrance
        else
            throw(ArgumentError("unknown compiled optical operation"))
        end
        push!(steps,PathExecutionStep(kind,index,0,0))
        index += 1
    end
    return nothing
end

function _compiled_paths_prepare_sequence!(steps, sequence, workspace, offset, sharing)
    start = length(steps)+1
    first = sharing.count+1
    if sharing.count > 0
        last = isempty(sharing.checkpoints) ? length(sequence) : sharing.checkpoints[1].index
        stop = _compiled_paths_group_end(sequence, workspace.propagation, offset, first, last)
        if stop > first
            push!(steps, PathExecutionStep(ExecutePropagationGroup, first, stop, sharing.cache_index))
            first = stop + 1
        else
            push!(steps, PathExecutionStep(LoadCheckpoint, 0, 0, sharing.cache_index))
        end
    end
    for checkpoint in sharing.checkpoints
        _compiled_paths_prepare_range!(steps, sequence, workspace, offset, first, checkpoint.index)
        push!(steps,PathExecutionStep(StoreCheckpoint,0,0,checkpoint.cache_index))
        first = checkpoint.index+1
    end
    _compiled_paths_prepare_range!(steps, sequence, workspace, offset, first, length(sequence))
    return PathSequenceExecution(start,length(steps))
end

function _compiled_paths_prepare_execution(plan, workspace)
    steps = PathExecutionStep[]
    shared = PathSequenceExecution[]
    unshared = PathSequenceExecution[]
    offset = 0
    for (index,path) in enumerate(plan.paths)
        sharing = plan.shared_prefixes[index]
        for (sequence,reuse) in zip((path.prefix,path.closed,path.only),
                (sharing.prefix,sharing.closed,sharing.only))
            start = length(steps)+1
            _compiled_paths_prepare_range!(steps, sequence, workspace, offset, 1, length(sequence))
            push!(unshared,PathSequenceExecution(start,length(steps)))
            push!(shared, _compiled_paths_prepare_sequence!(steps, sequence, workspace,
                offset, reuse))
            offset += length(sequence)
        end
    end
    return PathExecutionPlan(_compiled_paths_seal(steps),
        _compiled_paths_seal(shared),_compiled_paths_seal(unshared))
end
