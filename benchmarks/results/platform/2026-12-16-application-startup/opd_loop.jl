# Compare loop dispatch in isolation on the ordinary host OPD path.
using AdaptiveOpticsSim, Proper, LinearAlgebra, Statistics
using AdaptiveOpticsSim.AlgorithmGraphs

const OpticsExt = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimProperExt)

function fixture()
    # The long runtime OPD regression uses four different screens and nine relays.
    roles = (:first, :second, :third, :fourth)
    screens = map(roles, 1:4) do role, k
        data = [1f-7 * sin(Float32(k * i - j)) for i in 1:16, j in 1:16]
        graph_input(role, :optics => role, data)
    end
    surfaces = map(roles) do role
        (; op="add_opd", name=string(role), input=string(role), size=(16, 16),
            axes=(1, 2), sampling_m=(0.001, 0.001), center_pixel=(9.0, 9.0),
            schema="test.opd-metres/1", outside_opd_m=0.0)
    end
    relay = ((op="lens", focal_length_m=0.8), (op="propagate", distance_m=0.02),
        (op="circular_aperture", radius_m=0.006), (op="multiply", amplitude=0.999))
    steps = (surfaces[1:2]..., (s for _ in 1:9 for s in relay)..., surfaces[3:4]...)
    params = (; resolution=16, pupil_resolution=16, diameter_m=0.016, wavelength_um=1.55, steps)
    node = proper_optical_train_node_factory(; T=Float32)(:optics, params, (;))
    inputs = (graph_input(:opd, :optics => :pupil_opd, zeros(Float32, 16, 16)),
        graph_input(:amplitude, :optics => :pupil_amplitude, ones(Float32, 16, 16)), screens...)
    graph = algorithm_graph((node,); name=:runtime_opd, inputs,
        outputs=(graph_output(:intensity, :optics => :output),))
    prepared = prepare_algorithm_graph(graph; target=AdaptiveOpticsSim.Backends.HostComputeDevice())
    return AlgorithmGraphs.prepared_graph_node(prepared, :optics)
end

function indexed!(workspace, steps, masks, check, inputs, interpolation)
    for i in eachindex(steps)
        OpticsExt._check_propagation(check)
        OpticsExt._step_opd_optic!(workspace, inputs[i], steps[i], masks[i], interpolation[i])
    end
    return nothing
end

function zipped!(workspace, steps, masks, check, inputs, interpolation)
    foreach(inputs, steps, masks, interpolation) do input, step, mask, plan
        OpticsExt._check_propagation(check)
        OpticsExt._step_opd_optic!(workspace, input, step, mask, plan)
    end
    return nothing
end

function tuple_unrolled!(workspace, steps, masks, check, inputs, interpolation)
    ntuple(Val(length(steps))) do i
        OpticsExt._check_propagation(check)
        OpticsExt._step_opd_optic!(workspace, inputs[i], steps[i], masks[i], interpolation[i])
    end
    return nothing
end

function propagate!(f::F, owner) where {F}
    OpticsExt._begin_optical_train!(owner)
    workspace = owner.train.workspace
    f(workspace, owner.train.plan.steps, workspace.masks,
        OpticsExt._train_checkpoint(owner), owner.inputs, owner.interpolation)
    return workspace.wavefront.field
end

function trial(f::F, owner) where {F}
    field = copy(propagate!(f, owner))
    @assert isfinite(norm(field)) && !iszero(norm(field))
    propagate!(f, owner)
    bytes = @allocated propagate!(f, owner)
    times = [@elapsed propagate!(f, owner) for _ in 1:256]
    println(nameof(f), ",", bytes, ",", median(times) * 1e6)
    return field
end

BLAS.set_num_threads(1)
AdaptiveOpticsSim.Backends.set_fft_provider_threads!(1)
owner = fixture()
reference = trial(OpticsExt._step_mixed_train!, owner)
@assert trial(indexed!, owner) == reference
@assert trial(zipped!, owner) == reference
@assert trial(tuple_unrolled!, owner) == reference
