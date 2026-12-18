# CPU-only feasibility experiment. Keep the package API fixed at the pupil.
using AdaptiveOpticsSim, Proper, FITSIO, YAML, LinearAlgebra, Test
import AdaptiveOpticsSim.AlgorithmGraphs as AG
const P = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimProperExt)
BLAS.set_num_threads(1)

function camera(root, path, T)
    document = YAML.load_file(joinpath(root, path))
    optics = first(document["nodes"])
    if T == Float64
        optics["type"] = "proper_optical_train_f64"
        if length(document["nodes"]) == 2
            last(document["nodes"])["type"] = "pixel_integration_f64"
        end
    end
    specs = YAML.load_file(joinpath(root, "optics/generated/bindings.yaml"))
    function load(name)
        spec = specs[name]
        @assert spec["axes"] == [1, 2]
        FITS(joinpath(root, spec["path"])) do file
            return T.(read(file[1]))
        end
    end
    masks = (; (Symbol(k) => load(k) for k in values(optics["bindings"]))...)
    bindings = (; masks..., pupil_opd=zeros(T, 102, 102),
        pupil_amplitude=load("pupil_amplitude"), dm_opd=zeros(T, 128, 128))
    definition = AG.load_algorithm_graph(document; bindings)
    return AG.prepare_algorithm_graph(definition; target=AdaptiveOpticsSim.Backends.HostComputeDevice())
end

function absolute(graph, dm)
    copyto!(AG.graph_input(graph, :dm_opd), dm)
    AG.step_graph!(graph)
    return copy(AG.graph_output(graph, :intensity))
end

# Separate field traversals around zero DM OPD. Interpolate the actual OPD
# before evaluating the nonlinear phasor. All other surfaces are unchanged.
function detector_field(owner, delta)
    train = owner.train
    w = train.workspace
    wf = w.wavefront
    P._begin_optical_train!(owner)
    @assert count(step -> step.op === :add_opd, train.plan.steps) == 1
    for (i, step) in enumerate(train.plan.steps)
        if step.op === :add_opd
            if !isnothing(delta)
                @assert step.outside_opd_m == 0
                P._interpolate_grid!(w.padded_opd, delta, owner.interpolation[i])
                w.padded_opd .*= 0.5f0
                gain = Float32.(2 .* sinpi.(2 .* Float64.(w.padded_opd) ./ wf.wavelength_m))
                Proper.prop_multiply(wf, gain)
                Proper.prop_add_phase(wf, w.padded_opd)
            end
        else
            P._train_optic!(wf, step, w.masks[i], w.context)
        end
    end
    return Proper.prop_end!(similar(wf.field), wf; noabs=true)
end

function differential(graph, delta)
    train = first(values(graph.nodes))
    reference = detector_field(train.owner, nothing)
    b = detector_field(train.owner, delta)
    change = @. abs2(b) - 2 * imag(conj(reference) * b)
    length(graph.nodes) == 1 && return change
    p = last(values(graph.nodes)).owner
    out = similar(p.output)
    AG._integrate_signed_pixels!(out, change, p.plan)
    return out
end

function compare(io, root, path)
    single = camera(root, path, Float32)
    double = camera(root, path, Float64)
    blank = zeros(Float32, 128, 128)
    base = absolute(single, blank)
    reference = absolute(double, blank)
    @test iszero(differential(single, blank))
    for scale in (1e-10, -1e-10, 1e-8)
        dm = Float32[scale * sinpi((i - 65) / 17) * cospi((j - 65) / 19)
            for i in 1:128, j in 1:128]
        truth = absolute(double, dm) - reference
        direct = absolute(single, dm) - base
        signed = differential(single, dm)
        error(x) = norm(x - truth) / norm(truth)
        println(io, join((path, scale, error(direct), error(signed)), ','))
        flush(io)
        @test error(signed) < 0.005
    end
end

open(ARGS[2], "w") do io
    println(io, "train,amplitude_m,ordinary_error,differential_error")
    for path in ("simulation/scc.yaml", "optics/generated/proper/scc.yaml")
        compare(io, ARGS[1], path)
        GC.gc()
    end
end
