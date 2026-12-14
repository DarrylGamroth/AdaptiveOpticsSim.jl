# Experiment on complete camera graphs. Only a plane-to-plane pair can
# leave the intermediate spectrum transposed without changing the optical axes.
include("camera_replay.jl")

struct TrialFFT{P,F}
    original::P
    axes::F
end

function Proper._propagation_fft!(
        p::Proper.PreparedPropagation{T,A,Q,R,F,BP}) where {T,A,Q,R,F<:TrialFFT,BP}
    if p.direction != 2
        original = Proper.PreparedPropagation(p.before, p.transfer, p.after, p.field,
            p.forward.original, p.backward, p.direction, p.scale)
        return Proper._propagation_fft!(original)
    end
    fft = p.forward.axes
    style = B.execution_style(p.field)
    B._transform_transposed!(fft.spectrum, p.field, fft.forward, style,
        B.launch_kernel_async!, B.enqueue_fft_plan!)
    # The frequency table already carries PROPER's first 1/n. The join
    # still applies the second 1/n after the unscaled backward transform.
    Proper._propagation_transfer_kernel!(style.backend, (16, 16))(
        fft.spectrum, transpose(p.transfer); ndrange=size(fft.spectrum))
    B._transform_transposed!(p.field, fft.spectrum, fft.backward, style,
        B.launch_kernel_async!, B.enqueue_fft_plan!)
    return nothing
end

replace_fft(segment, fft) = segment
function replace_fft(segment::Ext.TrainPropagationSegment, fft)
    operations = map(segment.propagation) do p
        return Proper.PreparedPropagation(p.before, p.transfer, p.after, p.field,
            TrialFFT(p.forward, fft), p.backward, p.direction, p.scale)
    end
    return Ext.TrainPropagationSegment(operations, segment.multipliers, segment.tail, segment.screen)
end

struct TransposedPairs end

function prepare_candidate(::TransposedPairs, owner, target)
    execution = owner.workspace.execution
    fft = B._prepare_inplace_fft(B._plan_transposed_fft(execution.field))
    segments = map(s -> replace_fft(s, fft), execution.segments)
    pairs = sum(count(p -> p.direction == 2, s.propagation) for s in segments
        if s isa Ext.TrainPropagationSegment)
    @assert pairs > 0
    println("transform_pairs ", size(execution.field, 1), " ", pairs,
        " extra_plane_bytes=", sizeof(fft.spectrum))
    candidate = Ext.PreparedTrainExecution(segments, execution.geometry, execution.field,
        execution.empty, execution.phase)
    return () -> Ext._step_train_execution!(owner, candidate)
end

function transposed_relay(system, target, execution)
    optics(node) = AG._node_type(node) <: Ext.OpticalTrainNode{Float32}
    definition = substitute(system.definition, TransposedPairs(), optics)
    return prepare_algorithm_graph(definition; target, execution)
end

cameras(abspath(only(ARGS)), transposed_relay)
