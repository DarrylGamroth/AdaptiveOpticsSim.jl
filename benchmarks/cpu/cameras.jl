include("budget.jl")
using AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs, Proper, YAML, Serialization
import AdaptiveOpticsSim.Backends as B
include("../results/platform/2026-12-20-injection/camera.jl")
const root = ENV["SIMULATIONS"]
const trains = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimProperExt)

function pupil()
    x = ((1:240) .- 121) ./ 120
    amplitude = Float64.(hypot.(x, x') .<= 1)
    opd = 1e-8 .* (sinpi.(x) .+ 0.5cospi.(x'))
    return amplitude, opd
end

function optics(amplitude)
    camera(name; kw...) = prepare_plane(root, amplitude, name; kw...)
    return (camera("llowfs"), camera("scc"), camera("scc_unfringed"),
        camera("scc_unfringed"; science=true))
end

function project!(cams, opd, width)
    lanes!(length(cams), width) do _, j
        cam = cams[j]
        AlgorithmGraphs.copyto_graph_input!(cam.graph, :pupil_opd, opd)
        step_graph!(cam.graph)
    end
end

function snapshot(cam)
    node = AlgorithmGraphs.prepared_graph_node(cam.graph, :optics)
    field = trains._scalar_train(node).workspace.wavefront.field
    return copy(field), copy(graph_output(cam.graph, :intensity))
end

function validate(cams, refs)
    for (cam, (field, image)) in zip(cams, refs)
        a, b = snapshot(cam)
        @test norm(a - field) / norm(field) < 1e-9
        @test norm(b - image) / norm(image) < 1e-9
        @test isapprox(sum(b), sum(image); rtol=1e-10)
    end
end

function plan_train!(node)
    w = trains._scalar_train(node).workspace
    ws = Proper.fft_workspace(w.context)
    plans = Proper.ensure_fft_plans!(ws, size(w.wavefront.field)...,
        Proper.fft_planning_style(w.context))
    padded = Proper._padded_propagation_ffts!(ws, plans...)
    println(stderr, "FFT ", size(w.wavefront.field), " threads=", FFTW.get_num_threads(),
        " padded=", !isnothing(padded), " ", first(split(FFTW.sprint_plan(first(plans)), '\n')))
    return ws.forward_plan
end

function offline(io, path, fft)
    amp, opd = pupil()
    setup = @elapsed cams = FFTW.set_num_threads(fft) do
        graphs = optics(amp)
        for cam in graphs
            plan_train!(AlgorithmGraphs.prepared_graph_node(cam.graph, :optics))
        end
        graphs
    end
    @assert FFTW.get_num_threads() == 1
    @assert all(cams[i].graph !== cams[j].graph for i in 1:4 for j in 1:i-1)
    if cores == 1 && fft == 1
        # Use the original sweep path (which transposes its pupil on ingress).
        refs = map((opd, -opd)) do input
            map(cams) do cam
                image_at(cam, permutedims(input))
                snapshot(cam)
            end
        end
        serialize(path, refs)
    end
    refs = deserialize(path)
    @assert first(refs)[1][2] != last(refs)[1][2]
    width = fft == 1 ? min(budget, 4) : 1
    for (i, input) in enumerate((opd, -opd, opd))
        i == 3 && foreach(c -> reset_graph!(c.graph), cams)
        project!(cams, input, width)
        validate(cams, refs[isodd(i) ? 1 : 2])
    end
    measure(io, "frozen", width, fft, 4, setup, Base.summarysize(cams); trials=6) do
        project!(cams, opd, width)
    end
    validate(cams, refs[1])
end
