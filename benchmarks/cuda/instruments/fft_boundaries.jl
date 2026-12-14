# Compare the same prepared optical work with and without intermediate writes.
# Run with the CUDA instrument project and arguments cuda SIMULATIONS.
include("optical_exposures.jl")

function separate_screens(owner, target)
    joined = Ext._scalar_train(owner).workspace.execution
    function split(segment)
        segment isa Ext.TrainPropagationSegment || return (segment,)
        isnothing(segment.screen) && return (segment,)
        previous = Ext.TrainPropagationSegment(segment.propagation, segment.multipliers,
            segment.tail, nothing)
        return (previous, segment.screen)
    end
    segments = (Iterators.flatten(map(split, joined.segments))...,)
    @assert length(segments) > length(joined.segments)
    separate = Ext.PreparedTrainExecution(segments, joined.geometry, joined.field,
        joined.empty, joined.phase)
    return (; joined, separate)
end

function separate_normalizations(owner, joined)
    steps = Ext.PathExecutionStep[]
    prefixes = map(zip(owner.plan.paths, joined.prefixes)) do (path, prefix)
        schedule, from_entrance = prefix
        first = length(steps) + 1
        for position in schedule.first:schedule.last
            step = joined.steps[position]
            if step.kind == Ext.ExecutePropagationGroup &&
                    path.prefix[step.index].kind == Ext.PathNormalize
                @assert step.cache == 0
                push!(steps, Ext.PathExecutionStep(Ext.ExecuteNormalize, step.index, 0, 0))
                step = Ext.PathExecutionStep(step.kind, step.index + 1, step.stop, 0)
            end
            push!(steps, step)
        end
        return (Ext.PathSequenceExecution(first, length(steps)), from_entrance)
    end
    @assert length(steps) > length(joined.steps)
    separate = Ext.SCCFieldMerge(Ext._compiled_paths_seal(steps),
        Ext._compiled_paths_seal(prefixes), joined.resampling, joined.image_resample,
        joined.defocus, joined.composed)
    return (; joined, separate)
end

function fft_boundaries(root)
    controls = (; llowfs=separate_screens, scc=separate_normalizations)
    optical_execution(root; controls...)
    @testset "Separate and joined FFT passes" begin
        optical_exposures(root; controls...,
            labels=("joined", "separate_screen", "separate_normalization", "separate"))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    fft_boundaries(joinpath(abspath(Clocked.SIMULATIONS), "spiders"))
end
